#!/usr/bin/env python3
"""Render catalogue GeoTIFFs as transparent PNG overlays for the web viewer.

Continuous layers encode values with colour only: exact zero is transparent and
all positive finite values are opaque. This avoids conflating value and opacity.
Selection and agreement remain ensemble summaries, not probabilities.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Sequence

import numpy as np
import rasterio
from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from PIL import Image

from config import DOCS, SCHEMA_VERSION, WORKFLOW_ROOT

AGREEMENT_CMAP = LinearSegmentedColormap.from_list(
    "ensemble_agreement",
    ["#FFFFFF", "#DEEBF7", "#9ECAE1", "#6BAED6", "#3182BD", "#08519C", "#08306B"],
)
TEAL_CMAP = LinearSegmentedColormap.from_list(
    "teal", ["#FFFFFF", "#D8F3EE", "#7FCDBB", "#2C7FB8", "#005824"]
)
T4_CMAP = LinearSegmentedColormap.from_list(
    "target4", ["#FFFFFF", "#D7E9F4", "#78B7D8", "#0072B2", "#003B5C"]
)


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--docs", type=Path, default=DOCS)
    return parser.parse_args(argv)


def white_start(name: str) -> LinearSegmentedColormap:
    base = colormaps.get_cmap(name)
    colours = base(np.linspace(0.08, 1.0, 256))
    transition = 28
    target = colours[transition].copy()
    for index in range(transition):
        fraction = index / transition
        colours[index, :3] = (1.0 - fraction) * np.ones(3) + fraction * target[:3]
    return LinearSegmentedColormap.from_list(f"white_{name}", colours)


def action_cmap(action: int, catalogue: dict) -> LinearSegmentedColormap:
    colour = catalogue["colors"][str(action)]
    rgb = to_rgb(colour)
    midpoint = tuple(0.68 + 0.32 * channel for channel in rgb)
    return LinearSegmentedColormap.from_list(
        f"action_{action}", ["#FFFFFF", midpoint, colour]
    )


def choose_cmap(layer: dict, catalogue: dict):
    metric = layer.get("metric")
    action = layer.get("action")
    if metric == "ensemble_selection" and str(action) in catalogue.get("colors", {}):
        action = int(action)
        return action_cmap(action, catalogue), f"action_{action}"
    if metric in {"modal_agreement", "connectivity_agreement"}:
        return AGREEMENT_CMAP, "agreement"
    palette = str(layer.get("palette", "plasma")).lower()
    if palette == "agreement":
        return AGREEMENT_CMAP, "agreement"
    if palette == "teal":
        return TEAL_CMAP, "teal"
    if palette == "t4":
        return T4_CMAP, "t4"
    aliases = {"blues": "Blues", "viridis": "viridis", "plasma": "plasma", "magma": "magma", "ylgn": "YlGn"}
    base = aliases.get(palette, "plasma")
    return white_start(base), palette


def hex_rgba(value: str) -> tuple[int, int, int, int]:
    value = value.lstrip("#")
    return int(value[0:2], 16), int(value[2:4], 16), int(value[4:6], 16), 255


def render_layer(layer: dict, catalogue: dict, docs: Path, output_dir: Path) -> dict:
    source_path = docs / layer["file"]
    if not source_path.is_file():
        raise FileNotFoundError(source_path)
    with rasterio.open(source_path) as source:
        band = source.read(1, masked=True)
        data = np.asarray(band.astype("float32").filled(np.nan), dtype=np.float32)
        valid = np.isfinite(data) & ~np.ma.getmaskarray(band)
        bounds = source.bounds

    rgba = np.zeros((*data.shape, 4), dtype=np.uint8)
    rendered = dict(layer)
    if layer["kind"] == "categorical":
        for code, colour in catalogue["colors"].items():
            mask = valid & np.isclose(data, float(code), rtol=0.0, atol=1.0e-6)
            rgba[mask] = hex_rgba(colour)
    else:
        minimum = float(layer.get("min", 0.0))
        maximum = float(layer.get("max", 100.0))
        visible = valid & (data > 0)
        scaled = np.zeros_like(data, dtype=np.float32)
        if maximum > minimum and np.any(visible):
            scaled[visible] = np.clip(
                (data[visible] - minimum) / (maximum - minimum), 0.0, 1.0
            )
        colour_map, palette = choose_cmap(layer, catalogue)
        colours = colour_map(scaled, bytes=True).astype(np.uint8)
        rgba[visible, :3] = colours[visible, :3]
        rgba[visible, 3] = 255
        rendered["palette"] = palette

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
            "zeroTransparent": layer["kind"] == "continuous",
            "valueOpacityEncoding": False,
        }
    )
    print(f"WROTE {output_name}")
    return rendered


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)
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

    output_dir = docs / "data_png"
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(parents=True)
    catalogue["layers"] = [
        render_layer(layer, catalogue, docs, output_dir)
        for layer in catalogue["layers"]
    ]
    catalogue["continuousEncoding"] = (
        "Colour only; exact zero transparent; all positive finite values opaque."
    )
    (docs / "catalog_png.json").write_text(
        json.dumps(catalogue, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    for filename in ("index.html", "app.js", "styles.css"):
        source = WORKFLOW_ROOT / filename
        if not source.is_file():
            raise FileNotFoundError(source)
        shutil.copy2(source, docs / filename)

    print(f"WROTE {len(catalogue['layers'])} PNG layers")
    print(f"VIEWER {docs}")


if __name__ == "__main__":
    main()
