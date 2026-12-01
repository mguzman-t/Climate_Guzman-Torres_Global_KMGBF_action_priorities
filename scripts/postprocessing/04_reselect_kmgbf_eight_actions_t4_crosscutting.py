#!/usr/bin/env python3
"""Reselect eight KM-GBF management actions with continuous Target 4 co-prioritisation.

This postprocessor reads the completed nine-action Target-4-v2 fixed,
positive-only, pooled-calibrated member archives. It reuses the frozen
per-action calibrations and never recalculates biodiversity, land use, HMOD,
connectivity, or empirical calibration references.

For each requested SSP x connectivity-radius group it validates the source,
selects member-wise winners among management codes 1, 21, 8, 10, 31, 32, 33,
and 34, recalculates ensemble outputs, and retains calibrated Target 4 (code 4)
as a continuous cross-cutting layer. Continuous co-prioritisation consists of:

1. mean calibrated T4 within each selected management action; and
2. the percentage of total calibrated T4 conservation-priority signal assigned
   to each management action.

The allocation denominator is total calibrated T4 signal over eligible
member-cells. Signal in cells coded 0 (no positive action) or 97 (unresolved
positive tie) remains unassigned, so the eight action shares can sum to less
than 100 percent. No binary T4 classification is produced.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import rasterio

MANAGEMENT_CODES = (1, 21, 8, 10, 31, 32, 33, 34)
TARGET4_CODE = 4
SOURCE_POLICY_CODES = (1, 21, 4, 8, 10, 31, 32, 33, 34)
NO_POSITIVE_CODE = 0
TIE_CODE = 97
NODATA_UINT8 = np.uint8(255)
ALL_PRIMARY_CODES = (NO_POSITIVE_CODE, *MANAGEMENT_CODES, TIE_CODE)

ACTION_LABELS = {
    0: "No positive management action",
    1: "T1 spatial planning",
    21: "T2 restoration",
    4: "T4 threatened-species conservation (cross-cutting)",
    8: "T8 climate adaptation",
    10: "T10 production landscapes",
    31: "T3.1 maintain diffuse landscapes",
    32: "T3.2 safeguard concentrated connectivity",
    33: "T3.3 support PA/OECM under climate vulnerability",
    34: "T3.4 safeguard PA/OECM under land-use pressure",
    97: "Unresolved positive tie",
}

DEFAULT_SSPS = ("ssp126", "ssp370", "ssp585")
DEFAULT_RADII = (6, 14, 20)
DEFAULT_SOURCE_ROOT = Path(
    "/capacity/occr_davin/mguzman/P1/Connectivity/approach2/"
    "kmgbf_memberwise_filtered_t4_v2_calibrated_180"
)
DEFAULT_OUTPUT_ROOT = Path(
    "/capacity/occr_davin/mguzman/P1/Connectivity/approach2/"
    "kmgbf_memberwise_filtered_t4_v2_calibrated_180_"
    "8_actions_crosscutting"
)
SOURCE_ARCHIVE_NAME = "kmgbf_member_scores_fixed_pooled_calibrated.npz"
OUTPUT_ARCHIVE_NAME = (
    "kmgbf_member_scores_8_actions_crosscutting.npz"
)
ROOT_MANIFEST_NAME = "eight_action_crosscutting_manifest.json"
POSTPROCESSING_VERSION = "eight_actions_crosscutting"
EXPECTED_MEMBER_COUNT = 180
EXPECTED_CALIBRATION_VERSION = 4
EXPECTED_SCORER_VERSION = "filtered_t4_proportional_decline_v2"
EXPECTED_CALIBRATION_METHOD = (
    "exact positive-only pooled target-specific empirical mid-rank ECDF"
)
DEFAULT_TIE_TOLERANCE = 1.0e-6
PERCENT_TOLERANCE = 1.0e-3
NODATA_FLOAT32 = np.float32(-9999.0)
TARGET4_DIAGNOSTICS = (
    "target4_current_importance_ensemble_mean_0_100.tif",
    "target4_decline_magnitude_ensemble_mean_0_100.tif",
    "target4_decline_breadth_ensemble_mean_0_100.tif",
    "target4_raw_score_ensemble_mean_0_100.tif",
)
MEMBER_DESCRIPTOR_KEYS = (
    "member_id", "connectivity_taxon", "sdm", "gcm", "lum", "curve", "ssp", "radius"
)
PASSTHROUGH_MEMBER_KEYS = (
    "connectivity_class",
    "target2_recovery_alignment",
    "target2_restoration_gap",
    "target2_recovery_score",
)
REQUIRED_SOURCE_KEYS = {
    "calibration_version",
    "calibration_method",
    "primary_class",
    "available",
    "connectivity_class",
    "winning_margin_calibrated_percentile_points",
    *{f"calibrated_score_code_{code}" for code in SOURCE_POLICY_CODES},
}


@dataclass(frozen=True)
class Group:
    ssp: str
    radius: int
    directory: Path
    archive: Path

    @property
    def name(self) -> str:
        return f"{self.ssp}_rad{self.radius}"


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def scalar_text(value: np.ndarray) -> str:
    array = np.asarray(value)
    if array.size != 1:
        raise ValueError(f"Expected scalar text, found shape {array.shape}")
    return str(array.reshape(()).item())


def scalar_int(value: np.ndarray) -> int:
    array = np.asarray(value)
    if array.size != 1:
        raise ValueError(f"Expected scalar integer, found shape {array.shape}")
    return int(array.reshape(()).item())


def sha256(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, payload: Mapping) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    temporary.replace(path)


def groups_for(root: Path, ssps: Sequence[str], radii: Sequence[int]) -> list[Group]:
    groups: list[Group] = []
    missing: list[Path] = []
    for ssp in ssps:
        for radius in radii:
            directory = root / f"{ssp}_rad{radius}"
            archive = directory / SOURCE_ARCHIVE_NAME
            if archive.is_file():
                groups.append(Group(ssp, radius, directory, archive))
            else:
                missing.append(archive)
    if missing:
        listing = "\n".join(f" - {path}" for path in missing)
        raise FileNotFoundError(
            f"Missing requested calibrated archives:\n{listing}")
    return groups


def validate_calibration_tree(source_root: Path) -> dict:
    calibration_dir = source_root / "calibration"
    manifest_path = calibration_dir / "calibration_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("calibration_version") != EXPECTED_CALIBRATION_VERSION:
        raise ValueError(f"{manifest_path}: unexpected calibration_version")
    if manifest.get("method") != EXPECTED_CALIBRATION_METHOD:
        raise ValueError(f"{manifest_path}: unexpected calibration method")
    if manifest.get("expected_scorer_version") != EXPECTED_SCORER_VERSION:
        raise ValueError(
            f"{manifest_path}: unexpected expected_scorer_version")
    if tuple(manifest.get("policy_codes", ())) != SOURCE_POLICY_CODES:
        raise ValueError(
            f"{manifest_path}: policy_codes must be {SOURCE_POLICY_CODES}")
    if manifest.get("frozen_across_ssps_and_radii") is not True:
        raise ValueError(f"{manifest_path}: calibration is not frozen")
    if manifest.get("calibration_rebuilt_for_target4_proportional_decline_v2") is not True:
        raise ValueError(
            f"{manifest_path}: Target 4 v2 rebuild flag is not true")
    targets = manifest.get("targets")
    if not isinstance(targets, dict):
        raise ValueError(f"{manifest_path}: targets must be an object")

    reference_files: dict[str, dict] = {}
    for code in SOURCE_POLICY_CODES:
        record = targets.get(str(code))
        if not isinstance(record, dict):
            raise KeyError(f"{manifest_path}: missing target {code}")
        reference_name = record.get("reference_file")
        if not reference_name:
            raise KeyError(
                f"{manifest_path}: target {code} has no reference_file")
        reference_path = calibration_dir / str(reference_name)
        if not reference_path.is_file():
            raise FileNotFoundError(reference_path)
        reference = np.load(reference_path, mmap_mode="r", allow_pickle=False)
        if reference.ndim != 1 or reference.size == 0:
            raise ValueError(
                f"{reference_path}: expected a non-empty 1-D array")
        if not np.all(np.isfinite(reference)) or np.any(reference <= 0):
            raise ValueError(
                f"{reference_path}: reference must be finite and positive")
        if np.any(reference[1:] < reference[:-1]):
            raise ValueError(f"{reference_path}: reference is not sorted")
        expected_count = int(record.get("positive_reference_count", -1))
        if reference.size != expected_count:
            raise ValueError(
                f"{reference_path}: size {reference.size} != manifest count {expected_count}"
            )
        reference_files[str(code)] = {
            "file": str(reference_name),
            "sha256": sha256(reference_path),
            "positive_reference_count": int(reference.size),
        }
    return {
        "manifest_path": manifest_path,
        "manifest_sha256": sha256(manifest_path),
        "reference_files": reference_files,
    }


def find_template_raster(group: Group) -> Path:
    preferred = group.directory / "kmgbf_modal_priority.tif"
    if preferred.is_file():
        return preferred
    candidates = sorted(group.directory.glob("*.tif"))
    if not candidates:
        raise FileNotFoundError(f"{group.directory}: no template GeoTIFF")
    return candidates[0]


def template_profile(path: Path, expected_shape: tuple[int, int]) -> dict:
    with rasterio.open(path) as source:
        if (source.height, source.width) != expected_shape:
            raise ValueError(
                f"{path}: raster shape {(source.height, source.width)} != {expected_shape}"
            )
        return source.profile.copy()


def write_uint8(path: Path, values: np.ndarray, profile: Mapping, description: str) -> None:
    target_profile = dict(profile)
    target_profile.pop("blockxsize", None)
    target_profile.pop("blockysize", None)
    target_profile.update(
        driver="GTiff", count=1, dtype="uint8", nodata=int(NODATA_UINT8),
        compress="deflate", predictor=2, tiled=True, blockxsize=256,
        blockysize=256, BIGTIFF="IF_SAFER",
    )
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}.tif")
    with rasterio.open(temporary, "w", **target_profile) as destination:
        destination.write(np.asarray(values, dtype=np.uint8), 1)
        destination.set_band_description(1, description)
    temporary.replace(path)


def write_float(path: Path, values: np.ndarray, profile: Mapping, description: str) -> None:
    output = np.asarray(values, dtype=np.float32)
    encoded = np.where(np.isfinite(output), output,
                       NODATA_FLOAT32).astype(np.float32)
    target_profile = dict(profile)
    target_profile.pop("blockxsize", None)
    target_profile.pop("blockysize", None)
    target_profile.update(
        driver="GTiff", count=1, dtype="float32", nodata=float(NODATA_FLOAT32),
        compress="deflate", predictor=3, tiled=True, blockxsize=256,
        blockysize=256, BIGTIFF="IF_SAFER",
    )
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}.tif")
    with rasterio.open(temporary, "w", **target_profile) as destination:
        destination.write(encoded, 1)
        destination.set_band_description(1, description)
    temporary.replace(path)


def member_mean(stack: np.ndarray) -> np.ndarray:
    finite = np.isfinite(stack)
    count = np.sum(finite, axis=0, dtype=np.uint16)
    return np.divide(
        np.nansum(stack, axis=0, dtype=np.float64), count,
        out=np.full(stack.shape[1:], np.nan, dtype=np.float64), where=count > 0,
    )


def percent(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    numerator = np.asarray(numerator, dtype=np.float64)
    denominator = np.asarray(denominator, dtype=np.float64)
    shape = np.broadcast(numerator, denominator).shape
    return np.divide(
        100.0 * numerator, denominator,
        out=np.full(shape, np.nan, dtype=np.float64), where=denominator > 0,
    )


def update_top_two(
    best: np.ndarray, second: np.ndarray, best_code: np.ndarray,
    candidate: np.ndarray, code: int,
) -> None:
    finite = np.isfinite(candidate)
    better = finite & (candidate > best)
    second[better] = best[better]
    best[better] = candidate[better]
    best_code[better] = np.uint8(code)
    between = finite & ~better & (candidate > second)
    second[between] = candidate[between]


def compute_modal(
    winner: np.ndarray, available: np.ndarray,
    calibrated_means: Mapping[int, np.ndarray], tie_tolerance: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    spatial_shape = winner.shape[1:]
    available_count = np.sum(available, axis=0, dtype=np.uint16)
    selection_counts = np.stack([
        np.sum((winner == code) & available, axis=0, dtype=np.uint16)
        for code in ALL_PRIMARY_CODES
    ])
    max_count = np.max(selection_counts, axis=0)
    tied = selection_counts == max_count[None, :, :]
    number_tied = np.sum(tied, axis=0)
    mean_stack = np.stack([
        np.nan_to_num(calibrated_means[code], nan=-np.inf)
        if code in calibrated_means
        else np.full(spatial_shape, -np.inf, dtype=np.float64)
        for code in ALL_PRIMARY_CODES
    ])
    tie_scores = np.where(tied, mean_stack, -np.inf)
    best_tie_score = np.max(tie_scores, axis=0)
    best_tie_index = np.argmax(tie_scores, axis=0)
    score_tie_count = np.sum(
        tied & np.isfinite(tie_scores) & np.isclose(
            tie_scores, best_tie_score[None, :, :], rtol=0.0, atol=tie_tolerance
        ), axis=0,
    )
    modal_index = np.argmax(selection_counts, axis=0)
    count_tie = number_tied > 1
    resolvable = count_tie & np.isfinite(
        best_tie_score) & (score_tie_count == 1)
    modal_index[resolvable] = best_tie_index[resolvable]
    modal = np.take(np.asarray(ALL_PRIMARY_CODES, dtype=np.uint8), modal_index)
    modal[count_tie & ~resolvable] = np.uint8(TIE_CODE)
    modal[available_count == 0] = NODATA_UINT8
    return selection_counts, modal, percent(max_count, available_count), available_count


def validate_archive(
    group: Group, expected_members: int, tie_tolerance: float,
) -> tuple[tuple[int, int, int], dict]:
    with np.load(group.archive, allow_pickle=False) as source:
        missing = sorted(REQUIRED_SOURCE_KEYS.difference(source.files))
        if missing:
            raise KeyError(f"{group.archive}: missing arrays {missing}")
        version = scalar_int(source["calibration_version"])
        method = scalar_text(source["calibration_method"])
        if version != EXPECTED_CALIBRATION_VERSION:
            raise ValueError(f"{group.archive}: calibration_version={version}")
        if method != EXPECTED_CALIBRATION_METHOD:
            raise ValueError(f"{group.archive}: unexpected calibration_method")
        available_raw = np.asarray(source["available"])
        if available_raw.ndim != 3:
            raise ValueError(f"{group.archive}: available is not 3-D")
        shape = tuple(int(value) for value in available_raw.shape)
        if expected_members and shape[0] != expected_members:
            raise ValueError(
                f"{group.archive}: expected {expected_members} members, found {shape[0]}"
            )
        if not set(np.unique(available_raw).astype(int).tolist()).issubset({0, 1}):
            raise ValueError(f"{group.archive}: available is not binary")
        available = available_raw.astype(bool)
        for key in (
            "primary_class", "connectivity_class",
            "winning_margin_calibrated_percentile_points",
        ):
            if tuple(source[key].shape) != shape:
                raise ValueError(f"{group.archive}: {key} shape mismatch")
        source_primary = np.asarray(source["primary_class"], dtype=np.uint8)
        allowed_source = {0, *SOURCE_POLICY_CODES, TIE_CODE}
        observed = set(
            np.unique(source_primary[available]).astype(int).tolist())
        if not observed.issubset(allowed_source):
            raise ValueError(f"{group.archive}: unexpected primary classes")
        if np.any(source_primary[~available] != NODATA_UINT8):
            raise ValueError(
                f"{group.archive}: unavailable primary cells are not 255")

        any_eight = np.zeros(shape, dtype=bool)
        any_nine = np.zeros(shape, dtype=bool)
        score_audit: dict[str, dict] = {}
        for code in SOURCE_POLICY_CODES:
            key = f"calibrated_score_code_{code}"
            values = np.asarray(source[key], dtype=np.float32)
            if tuple(values.shape) != shape:
                raise ValueError(f"{group.archive}: {key} shape mismatch")
            finite = np.isfinite(values)
            any_nine |= finite
            if code in MANAGEMENT_CODES:
                any_eight |= finite
            if np.any(finite & ~available):
                raise ValueError(
                    f"{group.archive}: {key} finite outside available")
            finite_values = values[finite]
            if finite_values.size:
                minimum = float(np.min(finite_values))
                maximum = float(np.max(finite_values))
                if minimum < -PERCENT_TOLERANCE or maximum > 100 + PERCENT_TOLERANCE:
                    raise ValueError(
                        f"{group.archive}: {key} range [{minimum}, {maximum}]")
            score_audit[str(code)] = {
                "finite_count": int(np.count_nonzero(finite)),
                "zero_count": int(np.count_nonzero(finite & (values <= tie_tolerance))),
                "positive_count": int(np.count_nonzero(finite & (values > tie_tolerance))),
            }
        if np.any(available & ~any_nine):
            raise ValueError(
                f"{group.archive}: available cells lack nine-action scores")
        if np.any(available & ~any_eight):
            raise ValueError(
                f"{group.archive}: available cells lack management scores")
        for key in MEMBER_DESCRIPTOR_KEYS:
            if key in source and np.asarray(source[key]).shape[0] != shape[0]:
                raise ValueError(
                    f"{group.archive}: descriptor {key} length mismatch")
        metadata = {
            "calibration_version": version,
            "calibration_method": method,
            "source_archive_sha256": sha256(group.archive),
            "score_audit": score_audit,
        }
    template_profile(find_template_raster(group), shape[1:])
    return shape, metadata


def load_inventory(
    group: Group, source: Mapping[str, np.ndarray], n: int
) -> list[dict[str, str]]:
    path = group.directory / "member_inventory.csv"
    rows: list[dict[str, str]] = []
    if path.is_file():
        with path.open(newline="", encoding="utf-8") as handle:
            rows = [dict(row) for row in csv.DictReader(handle)]
        if len(rows) != n:
            raise ValueError(f"{path}: expected {n} rows, found {len(rows)}")
    else:
        for index in range(n):
            row = {"member_index": str(index)}
            for key in MEMBER_DESCRIPTOR_KEYS:
                if key in source:
                    row[key] = str(np.asarray(source[key])[index])
            rows.append(row)
    for index, row in enumerate(rows):
        row.setdefault("member_index", str(index))
        row.setdefault("member_id", f"member_{index:03d}")
    return rows


def safe_member_filename(
    row: Mapping[str, str], index: int, ssp: str, radius: int
) -> str:
    old = Path(row.get("priority_map", "")).name
    if old.endswith(".tif"):
        return old
    member_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", row.get("member_id", ""))
    return f"kmgbf_priority_{ssp}_{member_id or f'member_{index:03d}'}_rad{radius}.tif"


def stream_npz(path: Path, arrays: Iterable[tuple[str, np.ndarray]]) -> None:
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with zipfile.ZipFile(
            temporary, mode="w", compression=zipfile.ZIP_DEFLATED,
            compresslevel=6, allowZip64=True,
        ) as archive:
            for key, values in arrays:
                with archive.open(f"{key}.npy", "w", force_zip64=True) as handle:
                    np.lib.format.write_array(
                        handle, np.asanyarray(values), allow_pickle=False
                    )
        temporary.replace(path)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def link_or_copy(source: str, destination: str) -> str:
    try:
        os.link(source, destination)
        return destination
    except OSError:
        return shutil.copy2(source, destination)


def copy_target4_diagnostics(source_dir: Path, target_dir: Path) -> list[str]:
    copied: list[str] = []
    optional = [
        *TARGET4_DIAGNOSTICS,
        "policy_mean_raw_common_score_code4.tif",
        "policy_mean_hotspot_percentile_code4.tif",
    ]
    for name in optional:
        source = source_dir / name
        if source.is_file():
            shutil.copy2(source, target_dir / name)
            copied.append(name)
    return copied


def finite_stat(values: Sequence[float], function) -> float | None:
    array = np.asarray(values, dtype=np.float64)
    array = array[np.isfinite(array)]
    return None if array.size == 0 else float(function(array))


def summarise_member_rows(rows: Sequence[dict]) -> list[dict]:
    metrics = (
        "pct_available_area_assigned_to_action",
        "mean_t4_score_within_action",
        "t4_weighted_action_allocation_percent",
        "action_t4_signal",
    )
    buckets: dict[tuple, list[dict]] = {}
    for row in rows:
        key = (
            row["ssp"], row["radius_pixels"], row["action_code"], row["action_label"]
        )
        buckets.setdefault(key, []).append(row)
    output: list[dict] = []
    for key, bucket in sorted(buckets.items()):
        ssp, radius, code, label = key
        record = {
            "ssp": ssp, "radius_pixels": radius, "action_code": code,
            "action_label": label, "member_count": len(bucket),
        }
        for metric in metrics:
            values = [row[metric] for row in bucket if row[metric] is not None]
            record[f"{metric}_n"] = len(values)
            record[f"{metric}_mean"] = finite_stat(values, np.mean)
            record[f"{metric}_p05"] = finite_stat(
                values, lambda x: np.quantile(x, 0.05))
            record[f"{metric}_p25"] = finite_stat(
                values, lambda x: np.quantile(x, 0.25))
            record[f"{metric}_median"] = finite_stat(values, np.median)
            record[f"{metric}_p75"] = finite_stat(
                values, lambda x: np.quantile(x, 0.75))
            record[f"{metric}_p95"] = finite_stat(
                values, lambda x: np.quantile(x, 0.95))
            record[f"{metric}_min"] = finite_stat(values, np.min)
            record[f"{metric}_max"] = finite_stat(values, np.max)
        output.append(record)
    return output


def write_csv(path: Path, rows: Sequence[Mapping]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty CSV {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def process_group(
    group: Group,
    output_root: Path,
    expected_members: int,
    tie_tolerance: float,
    write_member_maps: bool,
    copy_diagnostics: bool,
    copy_all_scores: bool,
    overwrite_group: bool,
) -> None:
    print(f"VALIDATE {group.name}", flush=True)
    shape, source_audit = validate_archive(
        group, expected_members, tie_tolerance)
    n_members, height, width = shape
    spatial_shape = (height, width)
    final_dir = output_root / group.name
    temporary_dir = output_root / f".{group.name}.tmp.{os.getpid()}"
    if final_dir.exists():
        if not overwrite_group:
            raise FileExistsError(
                f"{final_dir} exists; use --overwrite-group only after review"
            )
        shutil.rmtree(final_dir)
    if temporary_dir.exists():
        shutil.rmtree(temporary_dir)
    temporary_dir.mkdir(parents=True)

    try:
        with np.load(group.archive, allow_pickle=False) as source:
            available_source = np.asarray(source["available"], dtype=bool)
            profile = template_profile(
                find_template_raster(group), spatial_shape)
            inventory = load_inventory(group, source, n_members)
            best = np.full(shape, -np.inf, dtype=np.float32)
            second = np.full(shape, -np.inf, dtype=np.float32)
            best_code = np.zeros(shape, dtype=np.uint8)
            any_eight = np.zeros(shape, dtype=bool)
            calibrated_means: dict[int, np.ndarray] = {}

            for code in MANAGEMENT_CODES:
                print(f"{group.name}: read calibrated action {code}", flush=True)
                values = np.asarray(
                    source[f"calibrated_score_code_{code}"], dtype=np.float32
                )
                calibrated_means[code] = member_mean(values)
                any_eight |= np.isfinite(values)
                update_top_two(best, second, best_code, values, code)

            member_available = available_source & any_eight
            winner_count = np.zeros(shape, dtype=np.uint8)
            for code in MANAGEMENT_CODES:
                values = np.asarray(
                    source[f"calibrated_score_code_{code}"], dtype=np.float32
                )
                winner_count += (
                    np.isfinite(values)
                    & np.isclose(values, best, rtol=0.0, atol=tie_tolerance)
                ).astype(np.uint8)

            winner = np.full(shape, NODATA_UINT8, dtype=np.uint8)
            positive = member_available & (best > tie_tolerance)
            winner[member_available & ~positive] = np.uint8(NO_POSITIVE_CODE)
            unique = positive & (winner_count == 1)
            winner[unique] = best_code[unique]
            winner[positive & (winner_count > 1)] = np.uint8(TIE_CODE)

            winning_margin = np.full(shape, np.nan, dtype=np.float32)
            margin_valid = member_available & np.isfinite(
                best) & np.isfinite(second)
            winning_margin[margin_valid] = best[margin_valid] - \
                second[margin_valid]
            if np.any(winning_margin[margin_valid] < -tie_tolerance):
                raise AssertionError("Negative eight-action winning margin")

            selection_counts, modal, agreement, available_count = compute_modal(
                winner, member_available, calibrated_means, tie_tolerance
            )
            mean_margin = member_mean(winning_margin)
            target4 = np.asarray(
                source[f"calibrated_score_code_{TARGET4_CODE}"], dtype=np.float32
            )
            target4_valid = member_available & np.isfinite(target4)
            target4_clean = np.where(
                target4_valid, target4, 0.0).astype(np.float32)
            target4_mean = member_mean(
                np.where(target4_valid, target4, np.nan))
            target4_valid_count = np.sum(
                target4_valid, axis=0, dtype=np.uint16)
            total_t4_signal_cell = np.sum(
                target4_clean, axis=0, dtype=np.float64)
            total_t4_signal_per_member = np.sum(
                target4_clean, axis=(1, 2), dtype=np.float64
            )
            available_cell_count_per_member = np.sum(
                member_available, axis=(1, 2), dtype=np.int64
            )
            t4_valid_cell_count_per_member = np.sum(
                target4_valid, axis=(1, 2), dtype=np.int64
            )

            write_uint8(
                temporary_dir / "kmgbf_modal_priority.tif", modal, profile,
                f"Modal management action across {n_members} members; Target 4 excluded",
            )
            write_float(
                temporary_dir / "kmgbf_modal_priority_agreement_percent.tif",
                agreement, profile,
                "Percentage of available members supporting the modal eight-action class",
            )
            write_float(
                temporary_dir / "available_member_count.tif", available_count, profile,
                "Number of members with at least one finite management-action score",
            )
            write_float(
                temporary_dir / "kmgbf_mean_winning_margin_eight_actions_calibrated.tif",
                mean_margin, profile,
                "Mean difference between first and second eight-action calibrated scores",
            )
            for code in MANAGEMENT_CODES:
                write_float(
                    temporary_dir /
                    f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif",
                    calibrated_means[code], profile,
                    f"Mean frozen calibrated score for management action {code}",
                )
            for index, code in enumerate(ALL_PRIMARY_CODES):
                write_float(
                    temporary_dir / f"policy_selection_percent_code{code}.tif",
                    percent(selection_counts[index], available_count), profile,
                    f"Percentage of available members selecting eight-action code {code}",
                )
            write_float(
                temporary_dir / "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif",
                target4_mean, profile,
                "Mean frozen calibrated Target 4 score; cross-cutting, not competing",
            )
            write_float(
                temporary_dir / "policy_mean_fixed_pooled_calibrated_score_code4.tif",
                target4_mean, profile,
                "Mean frozen calibrated Target 4 score; cross-cutting, not competing",
            )
            write_float(
                temporary_dir / "target4_crosscutting_valid_member_count.tif",
                target4_valid_count, profile,
                "Members with finite calibrated Target 4 and management eligibility",
            )

            n_actions = len(MANAGEMENT_CODES)
            action_cell_count = np.zeros(
                (n_members, n_actions), dtype=np.int64)
            action_t4_valid_count = np.zeros_like(action_cell_count)
            action_t4_signal = np.zeros(
                (n_members, n_actions), dtype=np.float64)
            mean_t4_within_action = np.full(
                (n_members, n_actions), np.nan, dtype=np.float64
            )
            allocation_percent = np.full_like(mean_t4_within_action, np.nan)
            pooled_rows: list[dict] = []
            member_rows: list[dict] = []
            pooled_total_t4_signal = float(np.sum(total_t4_signal_per_member))
            pooled_available_count = int(
                np.sum(available_cell_count_per_member))

            for action_index, code in enumerate(MANAGEMENT_CODES):
                selected = member_available & (winner == code)
                selected_t4 = selected & target4_valid
                selected_t4_count_cell = np.sum(
                    selected_t4, axis=0, dtype=np.uint16
                )
                action_signal_cell = np.sum(
                    np.where(selected_t4, target4, 0.0), axis=0, dtype=np.float64
                )
                mean_t4_cell = np.divide(
                    action_signal_cell, selected_t4_count_cell,
                    out=np.full(spatial_shape, np.nan, dtype=np.float64),
                    where=selected_t4_count_cell > 0,
                )
                write_float(
                    temporary_dir /
                    f"coprioritisation_mean_t4_score_when_action_code{code}.tif",
                    mean_t4_cell, profile,
                    f"Mean calibrated Target 4 score when action {code} is selected",
                )
                write_float(
                    temporary_dir /
                    f"coprioritisation_t4_signal_allocation_percent_code{code}.tif",
                    percent(action_signal_cell, total_t4_signal_cell), profile,
                    f"Share of total calibrated Target 4 signal allocated to action {code}",
                )

                action_cell_count[:, action_index] = np.sum(
                    selected, axis=(1, 2), dtype=np.int64
                )
                action_t4_valid_count[:, action_index] = np.sum(
                    selected_t4, axis=(1, 2), dtype=np.int64
                )
                action_t4_signal[:, action_index] = np.sum(
                    np.where(selected_t4, target4, 0.0),
                    axis=(1, 2), dtype=np.float64,
                )
                np.divide(
                    action_t4_signal[:, action_index],
                    action_t4_valid_count[:, action_index],
                    out=mean_t4_within_action[:, action_index],
                    where=action_t4_valid_count[:, action_index] > 0,
                )
                allocation_percent[:, action_index] = percent(
                    action_t4_signal[:,
                                     action_index], total_t4_signal_per_member
                )

                pooled_action_count = int(
                    np.sum(action_cell_count[:, action_index]))
                pooled_action_t4_count = int(
                    np.sum(action_t4_valid_count[:, action_index])
                )
                pooled_action_signal = float(
                    np.sum(action_t4_signal[:, action_index]))
                pooled_rows.append({
                    "ssp": group.ssp,
                    "radius_pixels": group.radius,
                    "radius_km": group.radius * 50,
                    "action_code": code,
                    "action_label": ACTION_LABELS[code],
                    "pooled_available_cell_count": pooled_available_count,
                    "pooled_action_cell_count": pooled_action_count,
                    "pooled_action_t4_valid_cell_count": pooled_action_t4_count,
                    "pooled_total_t4_signal": pooled_total_t4_signal,
                    "pooled_action_t4_signal": pooled_action_signal,
                    "pct_available_area_assigned_to_action": (
                        100.0 * pooled_action_count / pooled_available_count
                        if pooled_available_count else None
                    ),
                    "mean_t4_score_within_action": (
                        pooled_action_signal / pooled_action_t4_count
                        if pooled_action_t4_count else None
                    ),
                    "t4_weighted_action_allocation_percent": (
                        100.0 * pooled_action_signal / pooled_total_t4_signal
                        if pooled_total_t4_signal > 0 else None
                    ),
                })

                for member_index in range(n_members):
                    available_n = int(
                        available_cell_count_per_member[member_index])
                    action_n = int(
                        action_cell_count[member_index, action_index])
                    mean_value = mean_t4_within_action[member_index,
                                                       action_index]
                    allocation_value = allocation_percent[member_index,
                                                          action_index]
                    member_rows.append({
                        "ssp": group.ssp,
                        "radius_pixels": group.radius,
                        "radius_km": group.radius * 50,
                        "member_index": member_index,
                        "member_id": inventory[member_index]["member_id"],
                        "action_code": code,
                        "action_label": ACTION_LABELS[code],
                        "available_cell_count": available_n,
                        "t4_valid_cell_count": int(t4_valid_cell_count_per_member[member_index]),
                        "action_cell_count": action_n,
                        "action_t4_valid_cell_count": int(
                            action_t4_valid_count[member_index, action_index]
                        ),
                        "total_t4_signal": float(total_t4_signal_per_member[member_index]),
                        "action_t4_signal": float(action_t4_signal[member_index, action_index]),
                        "pct_available_area_assigned_to_action": (
                            100.0 * action_n / available_n if available_n else None
                        ),
                        "mean_t4_score_within_action": (
                            float(mean_value) if np.isfinite(
                                mean_value) else None
                        ),
                        "t4_weighted_action_allocation_percent": (
                            float(allocation_value)
                            if np.isfinite(allocation_value) else None
                        ),
                    })

            allocated_signal_per_member = np.sum(
                action_t4_signal, axis=1, dtype=np.float64
            )
            allocated_percent_per_member = percent(
                allocated_signal_per_member, total_t4_signal_per_member
            )
            pooled_allocated_signal = float(
                np.sum(allocated_signal_per_member))
            pooled_allocated_percent = (
                100.0 * pooled_allocated_signal / pooled_total_t4_signal
                if pooled_total_t4_signal > 0 else None
            )
            pooled_unassigned_percent = (
                100.0 - pooled_allocated_percent
                if pooled_allocated_percent is not None else None
            )

            write_csv(
                temporary_dir / "continuous_t4_action_coprioritisation.csv", pooled_rows
            )
            write_csv(
                temporary_dir / "memberwise_continuous_t4_action_coprioritisation.csv",
                member_rows,
            )
            write_csv(
                temporary_dir / "memberwise_continuous_t4_action_coprioritisation_summary.csv",
                summarise_member_rows(member_rows),
            )

            updated_inventory: list[dict[str, str]] = []
            member_dir = temporary_dir / "member_priority_maps"
            if write_member_maps:
                member_dir.mkdir()
            for index, row in enumerate(inventory):
                updated = dict(row)
                updated["source_priority_map"] = row.get("priority_map", "")
                if write_member_maps:
                    name = safe_member_filename(
                        row, index, group.ssp, group.radius)
                    write_uint8(
                        member_dir / name, winner[index], profile,
                        "Member management-action winner; Target 4 excluded",
                    )
                    updated["priority_map"] = str(
                        final_dir / "member_priority_maps" / name
                    )
                else:
                    updated["priority_map"] = "not written (--skip-member-maps)"
                updated_inventory.append(updated)
            write_csv(temporary_dir / "member_inventory.csv",
                      updated_inventory)

            archive_items: list[tuple[str, np.ndarray]] = [
                ("postprocessing_version", np.asarray(POSTPROCESSING_VERSION)),
                ("source_archive", np.asarray(str(group.archive.resolve()))),
                ("calibration_version", np.asarray(
                    EXPECTED_CALIBRATION_VERSION, dtype=np.int16)),
                ("calibration_method", np.asarray(EXPECTED_CALIBRATION_METHOD)),
                ("management_action_codes", np.asarray(
                    MANAGEMENT_CODES, dtype=np.int16)),
                ("target4_crosscutting_code", np.asarray(
                    TARGET4_CODE, dtype=np.int16)),
                ("primary_class", winner),
                ("available", member_available.astype(np.uint8)),
                ("winning_margin_eight_actions_calibrated", winning_margin),
                ("target4_calibrated_score", target4),
                ("target4_total_signal_per_member", total_t4_signal_per_member),
                ("target4_signal_by_action_per_member", action_t4_signal),
                ("mean_t4_within_action_per_member", mean_t4_within_action),
                ("t4_weighted_action_allocation_percent_per_member", allocation_percent),
                ("target4_allocated_signal_per_member", allocated_signal_per_member),
                ("target4_allocated_signal_percent_per_member",
                 allocated_percent_per_member),
            ]
            archive_names = {name for name, _ in archive_items}
            for key in (*PASSTHROUGH_MEMBER_KEYS, *MEMBER_DESCRIPTOR_KEYS):
                if key in source and key not in archive_names:
                    archive_items.append((key, np.asarray(source[key])))
                    archive_names.add(key)

            def archive_arrays() -> Iterable[tuple[str, np.ndarray]]:
                yield from archive_items
                if copy_all_scores:
                    for policy_code in SOURCE_POLICY_CODES:
                        yield (
                            f"calibrated_score_code_{policy_code}",
                            np.asarray(
                                source[f"calibrated_score_code_{policy_code}"],
                                dtype=np.float32,
                            ),
                        )

            stream_npz(temporary_dir / OUTPUT_ARCHIVE_NAME, archive_arrays())
            copied = (
                copy_target4_diagnostics(group.directory, temporary_dir)
                if copy_diagnostics else []
            )
            metadata = {
                "created_utc": utc_now(),
                "postprocessing_version": POSTPROCESSING_VERSION,
                "ssp": group.ssp,
                "radius_pixels": group.radius,
                "radius_km": group.radius * 50,
                "member_count": n_members,
                "source_group": str(group.directory.resolve()),
                "source_archive": str(group.archive.resolve()),
                "source_archive_sha256": source_audit["source_archive_sha256"],
                "source_calibration_version": source_audit["calibration_version"],
                "source_calibration_method": source_audit["calibration_method"],
                "source_score_audit": source_audit["score_audit"],
                "calibration_reused_without_rebuilding": True,
                "calibration_reference_scope": (
                    "Original frozen positive-only pooled action-specific ECDFs; "
                    "management references unchanged; T4 retained only as a "
                    "continuous cross-cutting calibrated layer."
                ),
                "competing_management_action_count": len(MANAGEMENT_CODES),
                "management_action_codes": list(MANAGEMENT_CODES),
                "target4_crosscutting_code": TARGET4_CODE,
                "target4_competes": False,
                "all_primary_codes": list(ALL_PRIMARY_CODES),
                "no_positive_action_code": NO_POSITIVE_CODE,
                "unresolved_positive_tie_code": TIE_CODE,
                "nodata_code": int(NODATA_UINT8),
                "tie_tolerance": tie_tolerance,
                "winner_rule": (
                    "Maximum frozen calibrated score among eight management actions; "
                    "no positive score is code 0 and unresolved positive ties are code 97."
                ),
                "modal_tie_rule": (
                    "Highest selection count; count ties are resolved by the highest "
                    "mean calibrated score among tied real actions; otherwise code 97."
                ),
                "coprioritisation_mode": "continuous_only",
                "coprioritisation_outputs": {
                    "mean_t4_within_action": (
                        "Mean calibrated T4 over eligible member-cells where the "
                        "management action is the unique selected winner."
                    ),
                    "t4_weighted_action_allocation_percent": (
                        "100 times calibrated T4 signal where the action is selected, "
                        "divided by total calibrated T4 signal over eligible member-cells."
                    ),
                    "cell_maps": (
                        "Per-cell mean T4 within each action and per-cell allocation "
                        "of total member T4 signal to each action."
                    ),
                    "pooled_csv": "Equal-area 50-km member-cell totals pooled by action.",
                    "memberwise_csv": "Continuous summaries for every member and action.",
                    "memberwise_summary_csv": "Across-member descriptive statistics.",
                },
                "allocation_denominator": (
                    "Sum of finite calibrated T4 scores over member-cells eligible "
                    "for the eight-action analysis."
                ),
                "allocation_unassigned_rule": (
                    "T4 signal in member-cells with code 0 or code 97 remains unassigned; "
                    "the eight action shares can sum to less than 100 percent."
                ),
                "continuous_signal_summary": {
                    "pooled_total_t4_signal": pooled_total_t4_signal,
                    "pooled_t4_signal_allocated_to_eight_actions": pooled_allocated_signal,
                    "pooled_t4_signal_allocation_percent_eight_actions": pooled_allocated_percent,
                    "pooled_t4_signal_unassigned_percent": pooled_unassigned_percent,
                },
                "equal_area_cell_accounting": True,
                "copied_target4_diagnostics": copied,
                "member_maps_written": write_member_maps,
                "all_calibrated_scores_copied_to_output_archive": copy_all_scores,
                "output_member_archive": OUTPUT_ARCHIVE_NAME,
                "action_labels": {str(k): v for k, v in ACTION_LABELS.items()},
            }
            atomic_json(temporary_dir / "metadata.json", metadata)

        temporary_dir.replace(final_dir)
        print(f"COMPLETED {group.name} -> {final_dir}", flush=True)
    except Exception:
        print(
            f"FAILED {group.name}; incomplete output retained at {temporary_dir}",
            file=sys.stderr, flush=True,
        )
        raise


def prepare_output_root(
    source_root: Path,
    output_root: Path,
    calibration_audit: Mapping,
    overwrite: bool,
) -> None:
    source_resolved = source_root.resolve()
    output_resolved = output_root.resolve()
    if source_resolved == output_resolved:
        raise ValueError("Source and output roots must differ")
    if source_resolved in output_resolved.parents:
        raise ValueError("Output root must not be inside the source root")
    if output_root.exists():
        if not overwrite:
            raise FileExistsError(
                f"{output_root} exists; use --resume or --overwrite-output-root"
            )
        shutil.rmtree(output_root)
    output_root.mkdir(parents=True)
    shutil.copytree(
        source_root / "calibration",
        output_root / "calibration",
        copy_function=link_or_copy,
    )
    (output_root / "logs").mkdir()
    manifest = {
        "created_utc": utc_now(),
        "postprocessing_version": POSTPROCESSING_VERSION,
        "source_root": str(source_resolved),
        "output_root": str(output_resolved),
        "source_calibration_manifest": str(
            calibration_audit["manifest_path"].resolve()
        ),
        "source_calibration_manifest_sha256": calibration_audit["manifest_sha256"],
        "copied_calibration_manifest_sha256": sha256(
            output_root / "calibration" / "calibration_manifest.json"
        ),
        "calibration_reference_sha256": calibration_audit["reference_files"],
        "calibration_reused_without_rebuilding": True,
        "calibration_materialisation": (
            "Exact source calibration files hard-linked where supported; "
            "otherwise copied byte-for-byte."
        ),
        "source_policy_codes": list(SOURCE_POLICY_CODES),
        "competing_management_action_codes": list(MANAGEMENT_CODES),
        "target4_crosscutting_code": TARGET4_CODE,
        "target4_competes": False,
        "coprioritisation_mode": "continuous_only",
        "expected_member_count": EXPECTED_MEMBER_COUNT,
        "expected_scorer_version": EXPECTED_SCORER_VERSION,
        "expected_calibration_version": EXPECTED_CALIBRATION_VERSION,
        "expected_calibration_method": EXPECTED_CALIBRATION_METHOD,
        "source_outputs_modified": False,
    }
    atomic_json(output_root / ROOT_MANIFEST_NAME, manifest)


def validate_prepared_root(source_root: Path, output_root: Path) -> dict:
    path = output_root / ROOT_MANIFEST_NAME
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} is missing; run --prepare-only before parallel workers"
        )
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if manifest.get("postprocessing_version") != POSTPROCESSING_VERSION:
        raise ValueError(f"{path}: postprocessing version mismatch")
    if Path(manifest.get("source_root", "")).resolve() != source_root.resolve():
        raise ValueError(f"{path}: source root mismatch")
    if manifest.get("coprioritisation_mode") != "continuous_only":
        raise ValueError(f"{path}: unexpected co-prioritisation mode")
    copied_manifest = output_root / "calibration" / "calibration_manifest.json"
    if not copied_manifest.is_file():
        raise FileNotFoundError(copied_manifest)
    if sha256(copied_manifest) != manifest.get("copied_calibration_manifest_sha256"):
        raise ValueError(f"{copied_manifest}: checksum mismatch")
    return manifest


def audit_output(
    output_root: Path,
    ssps: Sequence[str],
    radii: Sequence[int],
    expected_members: int,
) -> None:
    root_path = output_root / ROOT_MANIFEST_NAME
    if not root_path.is_file():
        raise FileNotFoundError(root_path)
    root_manifest = json.loads(root_path.read_text(encoding="utf-8"))
    validate_prepared_root(Path(root_manifest["source_root"]), output_root)
    failures: list[str] = []
    matrix_shape = (expected_members, len(MANAGEMENT_CODES))
    required_arrays = {
        "primary_class",
        "available",
        "target4_calibrated_score",
        "target4_total_signal_per_member",
        "target4_signal_by_action_per_member",
        "mean_t4_within_action_per_member",
        "t4_weighted_action_allocation_percent_per_member",
        "target4_allocated_signal_per_member",
        "target4_allocated_signal_percent_per_member",
    }
    for ssp in ssps:
        for radius in radii:
            directory = output_root / f"{ssp}_rad{radius}"
            required = [
                directory / "metadata.json",
                directory / OUTPUT_ARCHIVE_NAME,
                directory / "kmgbf_modal_priority.tif",
                directory / "kmgbf_modal_priority_agreement_percent.tif",
                directory / "continuous_t4_action_coprioritisation.csv",
                directory / "memberwise_continuous_t4_action_coprioritisation.csv",
                directory / "memberwise_continuous_t4_action_coprioritisation_summary.csv",
            ]
            for code in MANAGEMENT_CODES:
                required.extend([
                    directory /
                    f"coprioritisation_mean_t4_score_when_action_code{code}.tif",
                    directory /
                    f"coprioritisation_t4_signal_allocation_percent_code{code}.tif",
                ])
            for path in required:
                if not path.is_file() or path.stat().st_size == 0:
                    failures.append(f"Missing or empty {path}")

            archive = directory / OUTPUT_ARCHIVE_NAME
            if not archive.is_file():
                continue
            try:
                with np.load(archive, allow_pickle=False) as data:
                    missing = required_arrays.difference(data.files)
                    if missing:
                        failures.append(
                            f"{archive}: missing arrays {sorted(missing)}")
                    shape = data["primary_class"].shape
                    if len(shape) != 3 or shape[0] != expected_members:
                        failures.append(
                            f"{archive}: unexpected primary_class shape {shape}")
                    allowed = set(ALL_PRIMARY_CODES) | {int(NODATA_UINT8)}
                    observed = set(
                        np.unique(data["primary_class"]).astype(int))
                    if not observed.issubset(allowed):
                        failures.append(
                            f"{archive}: unexpected classes {observed - allowed}")
                    for name in (
                        "target4_signal_by_action_per_member",
                        "mean_t4_within_action_per_member",
                        "t4_weighted_action_allocation_percent_per_member",
                    ):
                        if name in data and data[name].shape != matrix_shape:
                            failures.append(
                                f"{archive}: {name} shape {data[name].shape} != {matrix_shape}"
                            )
                    if "t4_weighted_action_allocation_percent_per_member" in data:
                        values = np.asarray(
                            data["t4_weighted_action_allocation_percent_per_member"],
                            dtype=np.float64,
                        )
                        finite = values[np.isfinite(values)]
                        if finite.size and (
                            np.min(finite) < -PERCENT_TOLERANCE
                            or np.max(finite) > 100 + PERCENT_TOLERANCE
                        ):
                            failures.append(
                                f"{archive}: allocation outside 0-100")
            except Exception as error:
                failures.append(f"Cannot validate {archive}: {error}")
    if failures:
        raise RuntimeError("OUTPUT AUDIT FAILED\n" + "\n".join(failures))
    print("OUTPUT AUDIT PASSED", flush=True)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path,
                        default=DEFAULT_SOURCE_ROOT)
    parser.add_argument("--output-root", type=Path,
                        default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument(
        "--ssp", nargs="+", choices=DEFAULT_SSPS, default=list(DEFAULT_SSPS)
    )
    parser.add_argument(
        "--radius", nargs="+", type=int,
        choices=DEFAULT_RADII, default=list(DEFAULT_RADII),
    )
    parser.add_argument("--expected-members", type=int,
                        default=EXPECTED_MEMBER_COUNT)
    parser.add_argument("--tie-tolerance", type=float,
                        default=DEFAULT_TIE_TOLERANCE)
    parser.add_argument(
        "--workers", type=int, default=1,
        help="Number of SSP/radius groups to process concurrently (default: 1).",
    )
    parser.add_argument("--validate-only", action="store_true")
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--audit-output", action="store_true")
    parser.add_argument(
        "--resume", action="store_true", help="Use an already prepared output root."
    )
    parser.add_argument("--overwrite-output-root", action="store_true")
    parser.add_argument("--overwrite-group", action="store_true")
    parser.add_argument("--skip-member-maps", action="store_true")
    parser.add_argument("--no-copy-source-diagnostics", action="store_true")
    parser.add_argument(
        "--lean-archive", action="store_true",
        help=(
            "Do not duplicate all nine calibrated score stacks in the new archive; "
            "the source archive path and hash remain recorded."
        ),
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.tie_tolerance <= 0:
        raise ValueError("--tie-tolerance must be positive")
    if args.expected_members < 0:
        raise ValueError("--expected-members must be non-negative")
    if args.workers < 1:
        raise ValueError("--workers must be at least 1")
    if sum((args.validate_only, args.prepare_only, args.audit_output)) > 1:
        raise ValueError(
            "Choose at most one of --validate-only, --prepare-only, --audit-output"
        )
    if args.resume and args.overwrite_output_root:
        raise ValueError(
            "--resume and --overwrite-output-root are mutually exclusive")

    if args.audit_output:
        audit_output(args.output_root, args.ssp,
                     args.radius, args.expected_members)
        return

    calibration_audit = validate_calibration_tree(args.source_root)
    groups = groups_for(args.source_root, args.ssp, args.radius)
    for group in groups:
        validate_archive(group, args.expected_members, args.tie_tolerance)
        print(f"VALIDATED {group.name}", flush=True)
    if args.validate_only:
        print("SOURCE VALIDATION PASSED", flush=True)
        return

    if args.resume:
        validate_prepared_root(args.source_root, args.output_root)
    else:
        prepare_output_root(
            args.source_root, args.output_root, calibration_audit,
            args.overwrite_output_root,
        )
    if args.prepare_only:
        print(f"PREPARED {args.output_root}", flush=True)
        return

    process_kwargs = {
        "output_root": args.output_root,
        "expected_members": args.expected_members,
        "tie_tolerance": args.tie_tolerance,
        "write_member_maps": not args.skip_member_maps,
        "copy_diagnostics": not args.no_copy_source_diagnostics,
        "copy_all_scores": not args.lean_archive,
        "overwrite_group": args.overwrite_group,
    }
    if args.workers == 1 or len(groups) == 1:
        for group in groups:
            process_group(group=group, **process_kwargs)
    else:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(groups))) as executor:
            futures = {
                executor.submit(process_group, group=group, **process_kwargs): group
                for group in groups
            }
            try:
                for future in as_completed(futures):
                    group = futures[future]
                    future.result()
                    print(f"PARALLEL WORKER FINISHED {group.name}", flush=True)
            except Exception:
                for future in futures:
                    future.cancel()
                raise
    print(
        "ALL REQUESTED EIGHT-ACTION + CONTINUOUS TARGET 4 GROUPS COMPLETED",
        flush=True,
    )


if __name__ == "__main__":
    main()
