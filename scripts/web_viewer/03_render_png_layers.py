#!/usr/bin/env python3
"""Render catalogue GeoTIFFs as country/coastline-masked PNG overlays.

Raster values are colour-mapped on their original 50-km grid and enlarged only
with nearest-neighbour replication. A high-resolution, anti-aliased alpha mask
is rasterised from the validated Natural Earth 1:10m country polygons. This
improves coastlines in the web map without interpolating, recalculating, or
modifying any analytical value or calibrated source output.

The script writes ``docs/data_png`` and ``docs/catalog_png.json`` only. It never
modifies the source GeoTIFFs, the analytical country GeoJSON, or front-end files.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Sequence

import numpy as np
import rasterio
from affine import Affine
from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from PIL import Image
from rasterio.features import rasterize
from shapely.geometry import shape

from config import (
    COUNTRY_BOUNDARIES,
    DOCS,
    EXPECTED_COUNTRY_FEATURES,
    SCHEMA_VERSION,
)

AGREEMENT_CMAP = LinearSegmentedColormap.from_list(
    "ensemble_agreement",
    ["#FFFFFF", "#DEEBF7", "#9ECAE1", "#6BAED6", "#3182BD", "#08519C", "#08306B"],
)
TEAL_CMAP = LinearSegmentedColormap.from_list(
    "teal", ["#FFFFFF", "#D8F3EE", "#7FCDBB", "#2C7FB8", "#005824"]
)
TARGET4_CMAP = LinearSegmentedColormap.from_list(
    "target4", ["#FFFFFF", "#D7E9F4", "#78B7D8", "#0072B2", "#003B5C"]
)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--docs", type=Path, default=DOCS)
    parser.add_argument(
        "--countries",
        type=Path,
        default=COUNTRY_BOUNDARIES,
        help="Validated Natural Earth 1:10m Admin-0 GeoJSON in EPSG:8857.",
    )
    parser.add_argument(
        "--render-scale",
        type=int,
        default=4,
        help=(
            "Nearest-neighbour enlargement factor for the PNG only. A factor of 4 "
            "gives the alpha mask four display pixels across each 50-km cell."
        ),
    )
    parser.add_argument(
        "--mask-antialias",
        type=int,
        default=4,
        help="Additional sub-pixel factor used only to anti-alias mask edges.",
    )
    parser.add_argument(
        "--expected-country-features",
        type=int,
        default=EXPECTED_COUNTRY_FEATURES,
    )
    parser.add_argument(
        "--no-country-mask",
        action="store_true",
        help="Diagnostic option: render PNGs without the presentation alpha mask.",
    )
    return parser.parse_args(argv)


def white_start(name: str) -> LinearSegmentedColormap:
    base = colormaps.get_cmap(name)
    colours = base(np.linspace(0.08, 1.0, 256))
    transition = 28
    target = colours[transition].copy()
    for index in range(transition):
        fraction = index / transition
        colours[index, :3] = (1.0 - fraction) + fraction * target[:3]
    return LinearSegmentedColormap.from_list(f"white_{name}", colours)


def colour_ramp(colour: str, name: str) -> LinearSegmentedColormap:
    rgb = to_rgb(colour)
    midpoint = tuple(0.68 + 0.32 * channel for channel in rgb)
    return LinearSegmentedColormap.from_list(name, ["#FFFFFF", midpoint, colour])


def choose_cmap(layer: dict, catalogue: dict) -> tuple[LinearSegmentedColormap, str]:
    metric = str(layer.get("metric", ""))
    palette = str(layer.get("palette", "plasma")).lower()
    action = layer.get("action")
    action_colour = catalogue.get("colors", {}).get(str(action))

    if metric == "ensemble_selection" and action_colour:
        return colour_ramp(action_colour, f"action_{action}"), f"action_{action}"
    if palette == "action_t4_signal" and action_colour:
        return colour_ramp(action_colour, f"action_t4_{action}"), f"action_{action}"
    if metric == "modal_agreement" or palette == "agreement":
        return AGREEMENT_CMAP, "agreement"
    if palette == "teal":
        return TEAL_CMAP, "teal"
    if palette == "t4":
        return TARGET4_CMAP, "t4"

    aliases = {
        "blues": "Blues",
        "viridis": "viridis",
        "plasma": "plasma",
        "magma": "magma",
        "ylgn": "YlGn",
    }
    base = aliases.get(palette, "plasma")
    return white_start(base), palette


def hex_rgba(value: str) -> tuple[int, int, int, int]:
    value = value.lstrip("#")
    if len(value) != 6:
        raise ValueError(f"Expected #RRGGBB colour, found {value!r}")
    return int(value[0:2], 16), int(value[2:4], 16), int(value[4:6], 16), 255


def load_country_shapes(path: Path, expected_features: int) -> list[dict]:
    if not path.is_file():
        raise FileNotFoundError(path)
    collection = json.loads(path.read_text(encoding="utf-8"))
    if collection.get("type") != "FeatureCollection":
        raise ValueError(f"{path}: expected a GeoJSON FeatureCollection")
    if "8857" not in json.dumps(collection.get("crs", {})).upper():
        raise ValueError(f"{path}: country boundaries must declare EPSG:8857")
    features = collection.get("features", [])
    if len(features) != expected_features:
        raise ValueError(
            f"{path}: expected {expected_features} features, found {len(features)}"
        )
    shapes: list[dict] = []
    for index, feature in enumerate(features):
        geometry_mapping = feature.get("geometry")
        geometry = shape(geometry_mapping)
        if geometry.is_empty or not geometry.is_valid:
            raise ValueError(
                f"{path}: feature {index} is empty or invalid; use the validated file"
            )
        shapes.append(geometry_mapping)
    return shapes


def mask_cache_key(
    transform: Affine, width: int, height: int, render_scale: int, antialias: int
) -> tuple:
    return (
        tuple(float(value) for value in transform[:6]),
        int(width),
        int(height),
        int(render_scale),
        int(antialias),
    )


def build_country_alpha(
    geometries: Sequence[dict],
    transform: Affine,
    width: int,
    height: int,
    render_scale: int,
    antialias: int,
) -> np.ndarray:
    factor = render_scale * antialias
    high_height = height * factor
    high_width = width * factor
    pixel_count = high_height * high_width
    if pixel_count > 250_000_000:
        raise MemoryError(
            "Presentation mask exceeds 250 million sub-pixels; lower "
            "--render-scale or --mask-antialias."
        )
    high_transform = transform * Affine.scale(1.0 / factor, 1.0 / factor)
    high = rasterize(
        [(geometry, 255) for geometry in geometries],
        out_shape=(high_height, high_width),
        transform=high_transform,
        fill=0,
        dtype="uint8",
        all_touched=False,
    )
    if antialias == 1:
        return high
    # Average only the presentation mask. Analytical values are never averaged.
    alpha = high.reshape(
        height * render_scale,
        antialias,
        width * render_scale,
        antialias,
    ).mean(axis=(1, 3))
    return np.rint(alpha).astype(np.uint8)


def render_layer(
    layer: dict,
    catalogue: dict,
    docs: Path,
    output_dir: Path,
    render_scale: int,
    country_geometries: Sequence[dict] | None,
    antialias: int,
    mask_cache: dict[tuple, np.ndarray],
) -> dict:
    source_path = docs / layer["file"]
    if not source_path.is_file():
        raise FileNotFoundError(source_path)
    with rasterio.open(source_path) as source:
        if not source.crs or source.crs.to_epsg() != 8857:
            raise ValueError(f"{source_path}: expected EPSG:8857, found {source.crs}")
        band = source.read(1, masked=True)
        data = np.asarray(band.astype("float32").filled(np.nan), dtype=np.float32)
        valid = np.isfinite(data) & ~np.ma.getmaskarray(band)
        bounds = source.bounds
        transform = source.transform
        width, height = source.width, source.height

    rgba = np.zeros((*data.shape, 4), dtype=np.uint8)
    rendered = dict(layer)
    if layer["kind"] == "categorical":
        for code, colour in catalogue["colors"].items():
            code_mask = valid & np.isclose(data, float(code), rtol=0.0, atol=1.0e-6)
            rgba[code_mask] = hex_rgba(colour)
        rendered["zeroTransparent"] = False
    else:
        minimum = float(layer.get("min", 0.0))
        maximum = float(layer.get("max", 100.0))
        visible = valid & (data > 0)
        scaled = np.zeros_like(data, dtype=np.float32)
        if maximum > minimum and np.any(visible):
            scaled[visible] = np.clip(
                (data[visible] - minimum) / (maximum - minimum), 0.0, 1.0
            )
        colour_map, palette_name = choose_cmap(layer, catalogue)
        colours = colour_map(scaled, bytes=True).astype(np.uint8)
        rgba[visible, :3] = colours[visible, :3]
        rgba[visible, 3] = 255
        rendered["palette"] = palette_name
        rendered["zeroTransparent"] = True

    if render_scale > 1:
        rgba = np.repeat(np.repeat(rgba, render_scale, axis=0), render_scale, axis=1)

    if country_geometries is not None:
        key = mask_cache_key(transform, width, height, render_scale, antialias)
        alpha = mask_cache.get(key)
        if alpha is None:
            print(
                f"BUILD COUNTRY MASK {width}x{height} · render {render_scale}x · "
                f"antialias {antialias}x"
            )
            alpha = build_country_alpha(
                country_geometries,
                transform,
                width,
                height,
                render_scale,
                antialias,
            )
            mask_cache[key] = alpha
        rgba[..., 3] = np.rint(
            rgba[..., 3].astype(np.float32) * alpha.astype(np.float32) / 255.0
        ).astype(np.uint8)

    output_name = f"{source_path.stem}.png"
    output_path = output_dir / output_name
    Image.fromarray(rgba).save(output_path, optimize=True, compress_level=9)
    rendered.update(
        {
            "file": f"data_png/{output_name}",
            "imageExtent": [
                float(bounds.left),
                float(bounds.bottom),
                float(bounds.right),
                float(bounds.top),
            ],
            "imageWidth": int(width * render_scale),
            "imageHeight": int(height * render_scale),
            "renderScale": render_scale,
            "nearestNeighbourValues": True,
            "countryCoastlineMask": country_geometries is not None,
            "maskAntialias": antialias if country_geometries is not None else None,
            "valueOpacityEncoding": False,
        }
    )
    print(f"WROTE {output_name}")
    return rendered


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)
    if not 1 <= args.render_scale <= 8:
        raise ValueError("--render-scale must be between 1 and 8")
    if not 1 <= args.mask_antialias <= 8:
        raise ValueError("--mask-antialias must be between 1 and 8")

    docs = args.docs.expanduser().resolve()
    catalogue_path = docs / "catalog.json"
    if not catalogue_path.is_file():
        raise FileNotFoundError(catalogue_path)
    catalogue = json.loads(catalogue_path.read_text(encoding="utf-8"))
    if catalogue.get("schemaVersion") != SCHEMA_VERSION:
        raise ValueError(
            f"{catalogue_path}: schemaVersion={catalogue.get('schemaVersion')!r}; "
            f"expected {SCHEMA_VERSION!r}"
        )
    if catalogue.get("framework") != "eight_conservation_actions_plus_cross_cutting_target4":
        raise ValueError(f"{catalogue_path}: wrong analytical framework")

    countries_path = args.countries.expanduser().resolve()
    country_geometries = None
    if not args.no_country_mask:
        country_geometries = load_country_shapes(
            countries_path, args.expected_country_features
        )

    output_dir = docs / "data_png"
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True)
    mask_cache: dict[tuple, np.ndarray] = {}
    catalogue["layers"] = [
        render_layer(
            layer,
            catalogue,
            docs,
            output_dir,
            args.render_scale,
            country_geometries,
            args.mask_antialias,
            mask_cache,
        )
        for layer in catalogue["layers"]
    ]
    catalogue["continuousEncoding"] = (
        "Colour only; exact zero transparent; all positive finite values opaque "
        "before the presentation coastline mask is applied."
    )
    catalogue["presentationMask"] = {
        "enabled": country_geometries is not None,
        "source": countries_path.name if country_geometries is not None else None,
        "sourceScale": "Natural Earth 1:10m Admin-0 Countries",
        "renderScale": args.render_scale,
        "maskAntialias": args.mask_antialias if country_geometries is not None else None,
        "valueResampling": "nearest-neighbour replication only",
        "analyticalValuesChanged": False,
    }
    (docs / "catalog_png.json").write_text(
        json.dumps(catalogue, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    for filename in ("index.html", "app.js", "styles.css"):
        if not (docs / filename).is_file():
            raise FileNotFoundError(
                f"{docs / filename} is missing. Front-end files must remain in docs/."
            )
    print(f"WROTE {len(catalogue['layers'])} PNG layers")
    print(f"PNG CATALOGUE {docs / 'catalog_png.json'}")
    print(f"VIEWER {docs}")
    print("PRESERVED analytical GeoTIFFs, country input, and front-end files")


if __name__ == "__main__":
    main()
