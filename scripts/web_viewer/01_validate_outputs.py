#!/usr/bin/env python3
"""Validate eight-action outputs with continuous Target 4 co-prioritisation.

The validator is tied to the threshold-free postprocessor contract. Target 4
must never occur in conservation winners. Co-prioritisation is validated only as
continuous mean Target 4 within each selected action and continuous allocation
of Target 4 signal among the eight selected conservation actions.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import rasterio

from config import (
    ALL_PRIMARY_CODES,
    ANALYSIS_ROOT,
    CONTINUOUS_COPRIORITISATION_CSV,
    CROSSCUTTING_MANIFEST_NAME,
    EXPECTED_CALIBRATION_METHOD,
    EXPECTED_CALIBRATION_VERSION,
    EXPECTED_MEMBER_COUNT,
    EXPECTED_SCORER_VERSION,
    CONSERVATION_ACTION_CODES,
    MEMBERWISE_COPRIORITISATION_CSV,
    MEMBERWISE_COPRIORITISATION_SUMMARY_CSV,
    NODATA_UINT8,
    OUTPUT_ARCHIVE_NAME,
    POSTPROCESSING_VERSION,
    RADII,
    SOURCE_POLICY_CODES,
    SSPS,
    TARGET4_CODE,
    TARGET4_DIAGNOSTICS,
)

PERCENT_TOLERANCE = 1.0e-3
COMPARE_TOLERANCE = 5.0e-2
SUM_TOLERANCE = 5.0e-2
SORT_CHUNK = 1_000_000


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--analysis-root", type=Path, default=ANALYSIS_ROOT)
    parser.add_argument("--ssp", nargs="+", choices=SSPS, default=list(SSPS))
    parser.add_argument("--radius", nargs="+", type=int,
                        choices=RADII, default=list(RADII))
    parser.add_argument("--expected-members", type=int,
                        default=EXPECTED_MEMBER_COUNT)
    parser.add_argument(
        "--skip-calibration-arrays",
        action="store_true",
        help="Check calibration metadata but skip scanning large sorted references.",
    )
    parser.add_argument(
        "--check-member-maps",
        action="store_true",
        help="Compare every optional member GeoTIFF with primary_class in the archive.",
    )
    return parser.parse_args(argv)


def fail(failures: list[str], message: str) -> None:
    failures.append(message)


def read_json(path: Path) -> dict:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{path}: expected a JSON object")
    return value


def scalar_text(value: np.ndarray) -> str:
    array = np.asarray(value)
    if array.size != 1:
        raise ValueError(f"Expected scalar text, found {array.shape}")
    return str(array.reshape(()).item())


def scalar_int(value: np.ndarray) -> int:
    array = np.asarray(value)
    if array.size != 1:
        raise ValueError(f"Expected scalar integer, found {array.shape}")
    return int(array.reshape(()).item())


def raster_signature(path: Path) -> tuple:
    with rasterio.open(path) as source:
        return source.crs, source.transform, source.width, source.height


def read_raster(path: Path) -> np.ndarray:
    with rasterio.open(path) as source:
        if source.count != 1:
            raise ValueError(
                f"{path}: expected one band, found {source.count}")
        band = source.read(1, masked=True)
    return np.asarray(band.astype("float64").filled(np.nan), dtype=np.float64)


def compare_arrays(
    observed: np.ndarray,
    expected: np.ndarray,
    label: str,
    failures: list[str],
    tolerance: float = COMPARE_TOLERANCE,
) -> None:
    if observed.shape != expected.shape:
        fail(failures, f"{label}: shape {observed.shape} != {expected.shape}")
        return
    finite_observed = np.isfinite(observed)
    finite_expected = np.isfinite(expected)
    different_mask = finite_observed != finite_expected
    both = finite_observed & finite_expected
    different_value = both & ~np.isclose(
        observed, expected, rtol=0.0, atol=tolerance
    )
    different = different_mask | different_value
    if np.any(different):
        count = int(np.count_nonzero(different))
        maximum = (
            float(
                np.max(np.abs(observed[different_value] - expected[different_value])))
            if np.any(different_value)
            else float("nan")
        )
        fail(
            failures, f"{label}: {count} differing cells; max finite error={maximum:.8g}")


def check_range(
    path: Path,
    minimum: float,
    maximum: float,
    failures: list[str],
    *,
    allow_empty: bool = False,
) -> None:
    try:
        values = read_raster(path)
    except Exception as error:
        fail(failures, f"Cannot read {path}: {error}")
        return
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        if not allow_empty:
            fail(failures, f"{path}: no finite values")
        return
    low, high = float(np.min(finite)), float(np.max(finite))
    if low < minimum - PERCENT_TOLERANCE or high > maximum + PERCENT_TOLERANCE:
        fail(
            failures, f"{path}: range [{low:.8g}, {high:.8g}] outside [{minimum}, {maximum}]")


def percentage(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    shape = np.broadcast(np.asarray(numerator), np.asarray(denominator)).shape
    return np.divide(
        100.0 * numerator,
        denominator,
        out=np.full(shape, np.nan, dtype=np.float64),
        where=np.asarray(denominator) > 0,
    )


def member_mean(values: np.ndarray) -> np.ndarray:
    finite = np.isfinite(values)
    count = np.sum(finite, axis=0)
    return np.divide(
        np.nansum(values, axis=0, dtype=np.float64),
        count,
        out=np.full(values.shape[1:], np.nan, dtype=np.float64),
        where=count > 0,
    )


def expected_group_files() -> list[str]:
    files = [
        "metadata.json",
        "member_inventory.csv",
        OUTPUT_ARCHIVE_NAME,
        "kmgbf_modal_priority.tif",
        "kmgbf_modal_priority_agreement_percent.tif",
        "available_member_count.tif",
        "kmgbf_mean_winning_margin_eight_actions_calibrated.tif",
        "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif",
        "target4_crosscutting_valid_member_count.tif",
        CONTINUOUS_COPRIORITISATION_CSV,
        MEMBERWISE_COPRIORITISATION_CSV,
        MEMBERWISE_COPRIORITISATION_SUMMARY_CSV,
    ]
    files.extend(definition["file"]
                 for definition in TARGET4_DIAGNOSTICS.values())
    files.extend(
        f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif"
        for code in CONSERVATION_ACTION_CODES
    )
    files.extend(
        f"policy_selection_percent_code{code}.tif" for code in ALL_PRIMARY_CODES)
    for code in CONSERVATION_ACTION_CODES:
        files.extend(
            [
                f"coprioritisation_mean_t4_score_when_action_code{code}.tif",
                f"coprioritisation_t4_signal_allocation_percent_code{code}.tif",
            ]
        )
    return files


def validate_root_manifest(
    root: Path, expected_members: int, failures: list[str]
) -> dict | None:
    path = root / CROSSCUTTING_MANIFEST_NAME
    print("CHECK CROSS-CUTTING MANIFEST")
    if not path.is_file():
        fail(failures, f"Missing {path}")
        return None
    try:
        manifest = read_json(path)
    except Exception as error:
        fail(failures, f"Cannot read {path}: {error}")
        return None
    expected = {
        "postprocessing_version": POSTPROCESSING_VERSION,
        "competing_conservation_action_codes": list(CONSERVATION_ACTION_CODES),
        "target4_crosscutting_code": TARGET4_CODE,
        "target4_competes": False,
        "coprioritisation_mode": "continuous_only",
        "expected_member_count": expected_members,
        "expected_scorer_version": EXPECTED_SCORER_VERSION,
        "expected_calibration_version": EXPECTED_CALIBRATION_VERSION,
        "expected_calibration_method": EXPECTED_CALIBRATION_METHOD,
        "source_outputs_modified": False,
    }
    for field, wanted in expected.items():
        if manifest.get(field) != wanted:
            fail(
                failures, f"{path}: {field}={manifest.get(field)!r}; expected {wanted!r}")
    forbidden = {"target4_high_threshold",
                 "target4_high_thresholds", "t4_high_threshold"}
    present = sorted(forbidden.intersection(manifest))
    if present:
        fail(failures, f"{path}: threshold fields must be absent: {present}")
    return manifest


def validate_calibration(root: Path, scan_arrays: bool, failures: list[str]) -> None:
    path = root / "calibration" / "calibration_manifest.json"
    print("CHECK FROZEN CALIBRATION")
    if not path.is_file():
        fail(failures, f"Missing {path}")
        return
    try:
        manifest = read_json(path)
    except Exception as error:
        fail(failures, f"Cannot read {path}: {error}")
        return
    checks = {
        "calibration_version": EXPECTED_CALIBRATION_VERSION,
        "method": EXPECTED_CALIBRATION_METHOD,
        "expected_scorer_version": EXPECTED_SCORER_VERSION,
        "policy_codes": list(SOURCE_POLICY_CODES),
    }
    for field, wanted in checks.items():
        if manifest.get(field) != wanted:
            fail(
                failures, f"{path}: {field}={manifest.get(field)!r}; expected {wanted!r}")
    targets = manifest.get("targets")
    if not isinstance(targets, dict):
        fail(failures, f"{path}: targets must be an object")
        return
    for code in SOURCE_POLICY_CODES:
        record = targets.get(str(code))
        if not isinstance(record, dict):
            fail(failures, f"{path}: missing target {code}")
            continue
        eligible = int(record.get("eligible_observation_count", -1))
        zeros = int(record.get("eligible_zero_count", -1))
        positive = int(record.get("positive_reference_count", -1))
        if eligible <= 0 or zeros < 0 or positive <= 0 or eligible != zeros + positive:
            fail(failures, f"{path}: inconsistent counts for target {code}")
        reference = root / "calibration" / \
            str(record.get("reference_file", ""))
        if not reference.is_file():
            fail(failures, f"Missing {reference}")
            continue
        if not scan_arrays:
            continue
        try:
            values = np.load(reference, mmap_mode="r", allow_pickle=False)
        except Exception as error:
            fail(failures, f"Cannot read {reference}: {error}")
            continue
        if values.ndim != 1 or values.size != positive:
            fail(
                failures, f"{reference}: shape/count does not match the manifest")
            continue
        previous = -np.inf
        for start in range(0, values.size, SORT_CHUNK):
            block = np.asarray(values[start: start + SORT_CHUNK])
            if not np.all(np.isfinite(block)) or np.any(block <= 0):
                fail(
                    failures, f"{reference}: non-finite or non-positive values")
                break
            if block.size and (float(block[0]) < previous or np.any(block[1:] < block[:-1])):
                fail(
                    failures, f"{reference}: reference is not sorted ascending")
                break
            if block.size:
                previous = float(block[-1])


def validate_metadata(
    path: Path, ssp: str, radius: int, expected_members: int, failures: list[str]
) -> dict | None:
    try:
        metadata = read_json(path)
    except Exception as error:
        fail(failures, f"Cannot read {path}: {error}")
        return None
    expected = {
        "postprocessing_version": POSTPROCESSING_VERSION,
        "ssp": ssp,
        "radius_pixels": radius,
        "member_count": expected_members,
        "source_calibration_version": EXPECTED_CALIBRATION_VERSION,
        "source_calibration_method": EXPECTED_CALIBRATION_METHOD,
        "competing_conservation_action_count": len(CONSERVATION_ACTION_CODES),
        "conservation_action_codes": list(CONSERVATION_ACTION_CODES),
        "target4_crosscutting_code": TARGET4_CODE,
        "target4_competes": False,
        "all_primary_codes": list(ALL_PRIMARY_CODES),
        "no_positive_action_code": 0,
        "unresolved_positive_tie_code": 97,
        "coprioritisation_mode": "continuous_only",
        "output_member_archive": OUTPUT_ARCHIVE_NAME,
    }
    for field, wanted in expected.items():
        if metadata.get(field) != wanted:
            fail(
                failures, f"{path}: {field}={metadata.get(field)!r}; expected {wanted!r}")
    if not isinstance(metadata.get("continuous_signal_summary"), dict):
        fail(failures, f"{path}: continuous_signal_summary is missing")
    return metadata


def validate_csv_contract(folder: Path, expected_members: int, failures: list[str]) -> None:
    specifications = {
        CONTINUOUS_COPRIORITISATION_CSV: (
            len(CONSERVATION_ACTION_CODES),
            {"action_code", "mean_t4_score_within_action",
                "t4_weighted_action_allocation_percent"},
        ),
        MEMBERWISE_COPRIORITISATION_CSV: (
            expected_members * len(CONSERVATION_ACTION_CODES),
            {"member_index", "action_code", "mean_t4_score_within_action",
                "t4_weighted_action_allocation_percent"},
        ),
        MEMBERWISE_COPRIORITISATION_SUMMARY_CSV: (
            len(CONSERVATION_ACTION_CODES),
            {"action_code", "mean_t4_score_within_action_mean",
                "t4_weighted_action_allocation_percent_mean"},
        ),
    }
    for filename, (expected_rows, required_columns) in specifications.items():
        path = folder / filename
        try:
            with path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle)
                rows = list(reader)
                columns = set(reader.fieldnames or [])
        except Exception as error:
            fail(failures, f"Cannot read {path}: {error}")
            continue
        if len(rows) != expected_rows:
            fail(
                failures, f"{path}: expected {expected_rows} rows, found {len(rows)}")
        missing = required_columns.difference(columns)
        if missing:
            fail(failures, f"{path}: missing columns {sorted(missing)}")


def validate_inventory(path: Path, expected_members: int, failures: list[str]) -> list[dict]:
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
    except Exception as error:
        fail(failures, f"Cannot read {path}: {error}")
        return []
    if len(rows) != expected_members:
        fail(
            failures, f"{path}: expected {expected_members} rows, found {len(rows)}")
    required = {"member_index", "member_id", "priority_map"}
    if rows and not required.issubset(rows[0]):
        fail(
            failures, f"{path}: missing columns {sorted(required.difference(rows[0]))}")
    return rows


def reconstruct_modal(
    primary: np.ndarray,
    available: np.ndarray,
    action_means: Mapping[int, np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    counts = np.stack(
        [np.sum((primary == code) & available, axis=0, dtype=np.uint16)
         for code in ALL_PRIMARY_CODES]
    )
    available_count = np.sum(available, axis=0, dtype=np.uint16)
    maximum = np.max(counts, axis=0)
    tied = counts == maximum[None, :, :]
    tie_count = np.sum(tied, axis=0)
    score_stack = np.stack(
        [
            np.nan_to_num(action_means[code], nan=-np.inf)
            if code in action_means
            else np.full(primary.shape[1:], -np.inf)
            for code in ALL_PRIMARY_CODES
        ]
    )
    tie_scores = np.where(tied, score_stack, -np.inf)
    best = np.max(tie_scores, axis=0)
    best_index = np.argmax(tie_scores, axis=0)
    score_ties = np.sum(
        tied
        & np.isfinite(tie_scores)
        & np.isclose(tie_scores, best[None, :, :], rtol=0.0, atol=1.0e-6),
        axis=0,
    )
    modal_index = np.argmax(counts, axis=0)
    count_tie = tie_count > 1
    resolvable = count_tie & np.isfinite(best) & (score_ties == 1)
    modal_index[resolvable] = best_index[resolvable]
    modal = np.take(np.asarray(ALL_PRIMARY_CODES, dtype=np.uint8), modal_index)
    modal[count_tie & ~resolvable] = np.uint8(97)
    modal[available_count == 0] = np.uint8(NODATA_UINT8)
    return modal, percentage(maximum, available_count), available_count, counts


def validate_member_maps(
    folder: Path,
    rows: Sequence[Mapping[str, str]],
    primary: np.ndarray,
    signature: tuple,
    failures: list[str],
) -> None:
    member_dir = folder / "member_priority_maps"
    if not member_dir.is_dir():
        fail(failures, f"Missing {member_dir}")
        return
    if len(rows) != primary.shape[0]:
        return
    for index, row in enumerate(rows):
        path = member_dir / Path(row.get("priority_map", "")).name
        if not path.is_file():
            fail(failures, f"Missing {path}")
            continue
        if raster_signature(path) != signature:
            fail(failures, f"Grid mismatch: {path}")
            continue
        written = read_raster(path)
        observed = np.where(np.isfinite(written), written,
                            NODATA_UINT8).astype(np.uint8)
        if not np.array_equal(observed, primary[index].astype(np.uint8)):
            fail(failures, f"{path}: differs from archive member {index}")


def validate_archive_and_products(
    folder: Path,
    expected_members: int,
    member_rows: Sequence[Mapping[str, str]],
    check_member_maps: bool,
    failures: list[str],
) -> None:
    archive_path = folder / OUTPUT_ARCHIVE_NAME
    modal_path = folder / "kmgbf_modal_priority.tif"
    signature = raster_signature(modal_path)
    height, width = signature[3], signature[2]
    expected_shape = (expected_members, height, width)
    matrix_shape = (expected_members, len(CONSERVATION_ACTION_CODES))
    action_means = {
        code: read_raster(
            folder / f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif")
        for code in CONSERVATION_ACTION_CODES
    }
    with np.load(archive_path, allow_pickle=False) as archive:
        required = {
            "postprocessing_version",
            "calibration_version",
            "calibration_method",
            "conservation_action_codes",
            "target4_crosscutting_code",
            "primary_class",
            "available",
            "winning_margin_eight_actions_calibrated",
            "target4_calibrated_score",
            "target4_total_signal_per_member",
            "target4_signal_by_action_per_member",
            "mean_t4_within_action_per_member",
            "t4_weighted_action_allocation_percent_per_member",
            "target4_allocated_signal_per_member",
            "target4_allocated_signal_percent_per_member",
        }
        missing = sorted(required.difference(archive.files))
        if missing:
            fail(failures, f"{archive_path}: missing arrays {missing}")
            return
        if scalar_text(archive["postprocessing_version"]) != POSTPROCESSING_VERSION:
            fail(failures, f"{archive_path}: wrong postprocessing version")
        if scalar_int(archive["calibration_version"]) != EXPECTED_CALIBRATION_VERSION:
            fail(failures, f"{archive_path}: wrong calibration version")
        if scalar_text(archive["calibration_method"]) != EXPECTED_CALIBRATION_METHOD:
            fail(failures, f"{archive_path}: wrong calibration method")
        if tuple(np.asarray(archive["conservation_action_codes"]).astype(int)) != CONSERVATION_ACTION_CODES:
            fail(failures, f"{archive_path}: wrong conservation action codes")
        if scalar_int(archive["target4_crosscutting_code"]) != TARGET4_CODE:
            fail(failures, f"{archive_path}: wrong Target 4 code")

        primary = np.asarray(archive["primary_class"], dtype=np.uint8)
        available = np.asarray(archive["available"], dtype=bool)
        margin = np.asarray(
            archive["winning_margin_eight_actions_calibrated"], dtype=np.float32)
        target4 = np.asarray(
            archive["target4_calibrated_score"], dtype=np.float32)
        for name, values in (("primary_class", primary), ("available", available), ("margin", margin), ("target4", target4)):
            if values.shape != expected_shape:
                fail(
                    failures, f"{archive_path}: {name} shape {values.shape}; expected {expected_shape}")
        if primary.shape != expected_shape:
            return
        for name in (
            "target4_signal_by_action_per_member",
            "mean_t4_within_action_per_member",
            "t4_weighted_action_allocation_percent_per_member",
        ):
            if np.asarray(archive[name]).shape != matrix_shape:
                fail(failures, f"{archive_path}: {name} shape mismatch")

        observed_codes = set(
            np.unique(primary[available]).astype(int).tolist())
        unexpected = observed_codes.difference(ALL_PRIMARY_CODES)
        if unexpected or TARGET4_CODE in observed_codes:
            fail(
                failures, f"{archive_path}: invalid eight-action winners {sorted(unexpected)}")
        if np.any(primary[~available] != NODATA_UINT8):
            fail(
                failures, f"{archive_path}: unavailable cells are not all nodata")
        finite_t4 = target4[np.isfinite(target4)]
        if finite_t4.size and (
            np.min(finite_t4) < -PERCENT_TOLERANCE
            or np.max(finite_t4) > 100 + PERCENT_TOLERANCE
        ):
            fail(failures, f"{archive_path}: Target 4 values outside 0–100")
        finite_margin = margin[np.isfinite(margin)]
        if finite_margin.size and np.min(finite_margin) < -PERCENT_TOLERANCE:
            fail(failures, f"{archive_path}: negative winning margins")

        modal, agreement, available_count, counts = reconstruct_modal(
            primary, available, action_means)
        written_modal = read_raster(modal_path)
        written_modal_u8 = np.where(np.isfinite(
            written_modal), written_modal, NODATA_UINT8).astype(np.uint8)
        if not np.array_equal(written_modal_u8, modal):
            fail(
                failures, f"{modal_path}: differs from archive reconstruction")
        compare_arrays(read_raster(folder / "kmgbf_modal_priority_agreement_percent.tif"),
                       agreement, "modal agreement", failures)
        compare_arrays(
            read_raster(folder / "available_member_count.tif"),
            available_count.astype(float),
            "available member count",
            failures,
            tolerance=1.0e-6,
        )
        compare_arrays(
            read_raster(
                folder / "kmgbf_mean_winning_margin_eight_actions_calibrated.tif"),
            member_mean(margin),
            "mean eight-action winning margin",
            failures,
            tolerance=1.0e-4,
        )

        selection_written = []
        for index, code in enumerate(ALL_PRIMARY_CODES):
            expected = percentage(counts[index], available_count)
            observed = read_raster(
                folder / f"policy_selection_percent_code{code}.tif")
            compare_arrays(observed, expected,
                           f"selection code {code}", failures)
            selection_written.append(observed)
        sums = np.nansum(np.stack(selection_written), axis=0)
        valid = available_count > 0
        if np.any(valid & ~np.isclose(sums, 100.0, rtol=0.0, atol=SUM_TOLERANCE)):
            fail(
                failures, f"{folder}: selection percentages do not sum to 100")

        for code in CONSERVATION_ACTION_CODES:
            key = f"calibrated_score_code_{code}"
            if key in archive.files:
                compare_arrays(
                    action_means[code],
                    member_mean(np.asarray(archive[key], dtype=np.float32)),
                    f"mean calibrated score code {code}",
                    failures,
                    tolerance=1.0e-4,
                )

        target4_valid = available & np.isfinite(target4)
        target4_clean = np.where(target4_valid, target4, 0.0)
        target4_mean = member_mean(np.where(target4_valid, target4, np.nan))
        target4_valid_count = np.sum(target4_valid, axis=0, dtype=np.uint16)
        total_signal_cell = np.sum(target4_clean, axis=0, dtype=np.float64)
        compare_arrays(
            read_raster(
                folder / "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif"),
            target4_mean,
            "cross-cutting Target 4 mean",
            failures,
            tolerance=1.0e-4,
        )
        compare_arrays(
            read_raster(
                folder / "target4_crosscutting_valid_member_count.tif"),
            target4_valid_count.astype(float),
            "Target 4 valid member count",
            failures,
            tolerance=1.0e-6,
        )

        signal_by_action = np.zeros(matrix_shape, dtype=np.float64)
        mean_by_action = np.full(matrix_shape, np.nan, dtype=np.float64)
        total_signal_member = np.sum(
            target4_clean, axis=(1, 2), dtype=np.float64)
        for action_index, code in enumerate(CONSERVATION_ACTION_CODES):
            selected = available & (primary == code)
            selected_t4 = selected & target4_valid
            count_cell = np.sum(selected_t4, axis=0, dtype=np.uint16)
            signal_cell = np.sum(
                np.where(selected_t4, target4, 0.0), axis=0, dtype=np.float64)
            expected_mean = np.divide(
                signal_cell,
                count_cell,
                out=np.full((height, width), np.nan),
                where=count_cell > 0,
            )
            expected_allocation = percentage(signal_cell, total_signal_cell)
            compare_arrays(
                read_raster(
                    folder / f"coprioritisation_mean_t4_score_when_action_code{code}.tif"),
                expected_mean,
                f"mean Target 4 within action {code}",
                failures,
                tolerance=1.0e-4,
            )
            compare_arrays(
                read_raster(
                    folder / f"coprioritisation_t4_signal_allocation_percent_code{code}.tif"),
                expected_allocation,
                f"Target 4 signal allocation to action {code}",
                failures,
            )
            signal_by_action[:, action_index] = np.sum(
                np.where(selected_t4, target4, 0.0), axis=(1, 2), dtype=np.float64
            )
            count_member = np.sum(selected_t4, axis=(1, 2), dtype=np.int64)
            np.divide(
                signal_by_action[:, action_index],
                count_member,
                out=mean_by_action[:, action_index],
                where=count_member > 0,
            )

        expected_member_allocation = percentage(
            signal_by_action, total_signal_member[:, None])
        compare_arrays(
            np.asarray(
                archive["target4_signal_by_action_per_member"], dtype=np.float64),
            signal_by_action,
            "archive Target 4 signal by action",
            failures,
            tolerance=1.0e-6,
        )
        compare_arrays(
            np.asarray(
                archive["mean_t4_within_action_per_member"], dtype=np.float64),
            mean_by_action,
            "archive mean Target 4 within action",
            failures,
            tolerance=1.0e-6,
        )
        compare_arrays(
            np.asarray(
                archive["t4_weighted_action_allocation_percent_per_member"], dtype=np.float64),
            expected_member_allocation,
            "archive Target 4 weighted allocation",
            failures,
            tolerance=1.0e-6,
        )
        allocated = np.sum(signal_by_action, axis=1)
        expected_allocated_percent = percentage(allocated, total_signal_member)
        compare_arrays(
            np.asarray(
                archive["target4_allocated_signal_per_member"], dtype=np.float64),
            allocated,
            "archive allocated Target 4 signal",
            failures,
            tolerance=1.0e-6,
        )
        compare_arrays(
            np.asarray(
                archive["target4_allocated_signal_percent_per_member"], dtype=np.float64),
            expected_allocated_percent,
            "archive allocated Target 4 signal percent",
            failures,
            tolerance=1.0e-6,
        )
        finite_allocation = expected_member_allocation[np.isfinite(
            expected_member_allocation)]
        if finite_allocation.size and (
            np.min(finite_allocation) < -PERCENT_TOLERANCE
            or np.max(finite_allocation) > 100 + PERCENT_TOLERANCE
        ):
            fail(
                failures, f"{archive_path}: continuous allocations outside 0–100")
        if np.any(np.nansum(expected_member_allocation, axis=1) > 100 + SUM_TOLERANCE):
            fail(
                failures, f"{archive_path}: action allocations exceed total Target 4 signal")

        if check_member_maps:
            validate_member_maps(folder, member_rows,
                                 primary, signature, failures)


def validate_group(
    root: Path,
    ssp: str,
    radius: int,
    expected_members: int,
    check_member_maps: bool,
    failures: list[str],
) -> None:
    folder = root / f"{ssp}_rad{radius}"
    print(f"\nCHECK {folder.name}")
    if not folder.is_dir():
        fail(failures, f"Missing {folder}")
        return
    required = expected_group_files()
    missing = [
        folder / name for name in required if not (folder / name).is_file()]
    for path in missing:
        fail(failures, f"Missing {path}")
    if missing:
        return
    validate_metadata(folder / "metadata.json", ssp,
                      radius, expected_members, failures)
    validate_csv_contract(folder, expected_members, failures)
    member_rows = validate_inventory(
        folder / "member_inventory.csv", expected_members, failures)

    reference = raster_signature(folder / "kmgbf_modal_priority.tif")
    for name in required:
        path = folder / name
        if path.suffix.lower() == ".tif" and raster_signature(path) != reference:
            fail(failures, f"Grid mismatch: {path}")
    percent_names = [
        "kmgbf_modal_priority_agreement_percent.tif",
        "target4_crosscutting_mean_fixed_pooled_calibrated_score.tif",
        *[f"policy_selection_percent_code{code}.tif" for code in ALL_PRIMARY_CODES],
        *[f"policy_mean_fixed_pooled_calibrated_score_code{code}.tif" for code in CONSERVATION_ACTION_CODES],
        *[definition["file"] for definition in TARGET4_DIAGNOSTICS.values()],
    ]
    for code in CONSERVATION_ACTION_CODES:
        percent_names.extend(
            [
                f"coprioritisation_mean_t4_score_when_action_code{code}.tif",
                f"coprioritisation_t4_signal_allocation_percent_code{code}.tif",
            ]
        )
    for name in percent_names:
        check_range(folder / name, 0.0, 100.0, failures, allow_empty=True)
    check_range(folder / "available_member_count.tif",
                0.0, expected_members, failures)
    check_range(folder / "target4_crosscutting_valid_member_count.tif",
                0.0, expected_members, failures)
    check_range(
        folder / "kmgbf_mean_winning_margin_eight_actions_calibrated.tif",
        0.0,
        100.0,
        failures,
        allow_empty=True,
    )
    validate_archive_and_products(
        folder, expected_members, member_rows, check_member_maps, failures
    )


def main(argv: Sequence[str] | None = None) -> None:
    args = parse_args(argv)
    if args.expected_members < 1:
        raise ValueError("--expected-members must be positive")
    root = args.analysis_root.expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(root)
    failures: list[str] = []
    print("=" * 78)
    print("KM-GBF EIGHT-ACTION + CONTINUOUS TARGET 4 VALIDATION")
    print("=" * 78)
    print(f"Root: {root}")
    print("Co-prioritisation: continuous only (no Target 4 threshold)")
    validate_root_manifest(root, args.expected_members, failures)
    validate_calibration(root, not args.skip_calibration_arrays, failures)
    for ssp in args.ssp:
        for radius in args.radius:
            validate_group(
                root,
                ssp,
                radius,
                args.expected_members,
                args.check_member_maps,
                failures,
            )
    print("\n" + "=" * 78)
    if failures:
        print(f"FAILED: {len(failures)} validation problem(s)")
        for index, message in enumerate(failures, 1):
            print(f"{index:03d}. {message}")
        raise SystemExit(1)
    print("ALL CHECKS PASSED")
    print("=" * 78)


if __name__ == "__main__":
    main()
