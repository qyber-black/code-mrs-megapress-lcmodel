#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.dicom_raw import export_spectra, load_sample_spectra
from mrs_megapress_lcmodel.inventory import scanner_dat_inventory
from mrs_megapress_lcmodel.raw_compare import best_scalar, complex_correlation, norm, relative_residual
from mrs_megapress_lcmodel.scanner_dat import (
    RAW_TRANSFORMS,
    coil_weights_from_svd,
    coil_weights_from_water,
    combine_coils,
    read_twix_data,
    transform_fid,
)


def _complex_list(fid: np.ndarray) -> list[complex]:
    return [complex(value) for value in np.asarray(fid).ravel()]


def _metrics(target: np.ndarray, candidate: np.ndarray) -> dict[str, float | int]:
    target_values = _complex_list(target)
    candidate_values = _complex_list(candidate)
    scale = best_scalar(target_values, candidate_values)
    return {
        "matched_points": min(len(target_values), len(candidate_values)),
        "target_norm": norm(target_values),
        "candidate_norm": norm(candidate_values),
        "complex_correlation": complex_correlation(target_values, candidate_values),
        "relative_residual_after_scale": relative_residual(target_values, candidate_values, scale),
        "least_squares_scale_real": scale.real,
        "least_squares_scale_imag": scale.imag,
    }


def _weight_options(
    edit_data: np.ndarray,
    water_data: np.ndarray | None,
    off_mask: np.ndarray | None,
    on_mask: np.ndarray | None,
) -> dict[str, np.ndarray]:
    options: dict[str, np.ndarray] = {"svd-all": coil_weights_from_svd(edit_data)}
    if off_mask is not None and np.any(off_mask):
        options["svd-off"] = coil_weights_from_svd(edit_data[:, :, off_mask])
    if on_mask is not None and np.any(on_mask):
        options["svd-on"] = coil_weights_from_svd(edit_data[:, :, on_mask])
    if water_data is not None and water_data.shape[1] == edit_data.shape[1]:
        try:
            options["water"] = coil_weights_from_water(water_data)
        except RuntimeError:
            pass
    return options


def _candidate_rows_for_counter(
    *,
    row: dict[str, str],
    counter_name: str,
    counter_values: np.ndarray,
    combined: np.ndarray,
    targets: dict[str, np.ndarray],
    coil_mode: str,
    raw_transform: str,
    edit_dat: Path,
    water_reference: Path | None,
) -> list[dict[str, str | int | float]]:
    unique_values = sorted(set(counter_values.tolist()))
    if len(unique_values) != 2:
        return []
    first, second = unique_values
    first_mask = counter_values == first
    second_mask = counter_values == second
    if not np.any(first_mask) or not np.any(second_mask):
        return []

    first_mean = combined[:, first_mask].mean(axis=1)
    second_mean = combined[:, second_mask].mean(axis=1)
    candidates = {
        "off": {
            f"{counter_name}_{first}": first_mean,
            f"{counter_name}_{second}": second_mean,
        },
        "diff": {
            f"{counter_name}_{second}_minus_{first}": second_mean - first_mean,
            f"{counter_name}_{first}_minus_{second}": first_mean - second_mean,
        },
    }

    detail_rows: list[dict[str, str | int | float]] = []
    for variant, variant_candidates in candidates.items():
        target = targets.get(variant)
        if target is None:
            continue
        for candidate_name, candidate in variant_candidates.items():
            transformed = transform_fid(candidate, raw_transform)
            detail_rows.append({
                "series": row["series"],
                "index": int(row["index"]) + 1,
                "sample": row["sample"],
                "sequence_variant": row["sequence_variant"],
                "variant": variant,
                "counter": counter_name,
                "state_values": "/".join(str(value) for value in unique_values),
                "candidate": candidate_name,
                "coil_mode": coil_mode,
                "raw_transform": raw_transform,
                "edit_dat": str(edit_dat),
                "water_reference_dat": str(water_reference or ""),
                **_metrics(target, transformed),
            })
    return detail_rows


def diagnose_twix_dicom_candidates(
    benchmark_root: Path,
    output_dir: Path,
    *,
    series_filter: set[str] | None = None,
    raw_transform: str = "conjugate",
    dicom_profile: str = "none",
) -> Path:
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown RAW transform: {raw_transform}")

    output_dir.mkdir(parents=True, exist_ok=True)
    rows = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if series_filter:
        rows = [row for row in rows if row["series"] in series_filter]

    detail_rows: list[dict[str, str | int | float]] = []
    for row in rows:
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        sample_path = benchmark_root / row["series"] / row["sequence_variant"] / row["sample"]
        if not sample_path.is_dir():
            continue
        try:
            dicom_spectra = load_sample_spectra(sample_path)
            targets, _, _ = export_spectra(dicom_spectra, dicom_profile)
            edit_data, edit_meta = read_twix_data(edit_dat)
        except RuntimeError as exc:
            print(f"WARNING: skipping {row['series']}/{row['sample']}: {exc}", flush=True)
            continue

        counters = edit_meta.pop("_counters")
        water_data = None
        if water_reference and water_reference.is_file():
            water_data, _ = read_twix_data(water_reference, require_acquisition_metadata=False)

        ide = counters.get("Ide")
        off_mask = ide == 1 if ide is not None else None
        on_mask = ide == 0 if ide is not None else None
        for coil_mode, weights in _weight_options(edit_data, water_data, off_mask, on_mask).items():
            combined = combine_coils(edit_data, weights)
            for counter_name, counter_values in counters.items():
                if len(counter_values) != edit_data.shape[2]:
                    continue
                detail_rows.extend(_candidate_rows_for_counter(
                    row=row,
                    counter_name=counter_name,
                    counter_values=counter_values,
                    combined=combined,
                    targets=targets,
                    coil_mode=coil_mode,
                    raw_transform=raw_transform,
                    edit_dat=edit_dat,
                    water_reference=water_reference,
                ))

    detail_path = output_dir / "twix_dicom_candidate_detail.csv"
    fieldnames = [
        "series", "index", "sample", "sequence_variant", "variant", "counter", "state_values",
        "candidate", "coil_mode", "raw_transform", "edit_dat", "water_reference_dat", "matched_points",
        "target_norm", "candidate_norm", "complex_correlation", "relative_residual_after_scale",
        "least_squares_scale_real", "least_squares_scale_imag",
    ]
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(detail_rows)

    grouped: dict[tuple[str, str, str, str, str], list[dict[str, str | int | float]]] = defaultdict(list)
    for detail in detail_rows:
        grouped[(
            str(detail["series"]),
            str(detail["variant"]),
            str(detail["counter"]),
            str(detail["candidate"]),
            str(detail["coil_mode"]),
        )].append(detail)

    summary_rows: list[dict[str, str | int | float]] = []
    for (series, variant, counter, candidate, coil_mode), group in sorted(grouped.items()):
        correlations = [float(item["complex_correlation"]) for item in group]
        residuals = [float(item["relative_residual_after_scale"]) for item in group]
        summary_rows.append({
            "series": series,
            "variant": variant,
            "counter": counter,
            "candidate": candidate,
            "coil_mode": coil_mode,
            "matched": len(group),
            "mean_complex_correlation": sum(correlations) / len(correlations) if correlations else math.nan,
            "mean_relative_residual_after_scale": sum(residuals) / len(residuals) if residuals else math.nan,
        })
    summary_rows.sort(key=lambda item: (
        str(item["series"]),
        str(item["variant"]),
        float(item["mean_relative_residual_after_scale"]),
        -float(item["mean_complex_correlation"]),
    ))

    summary_path = output_dir / "twix_dicom_candidate_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "series", "variant", "counter", "candidate", "coil_mode", "matched",
            "mean_complex_correlation", "mean_relative_residual_after_scale",
        ])
        writer.writeheader()
        writer.writerows(summary_rows)
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description="Rank Twix .dat state/counter candidates against DICOM spectra.")
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[], help="Limit to series ids, e.g. E6 E14")
    parser.add_argument("--raw-transform", choices=RAW_TRANSFORMS, default="conjugate")
    parser.add_argument("--dicom-profile", choices=["none", "b0-correct", "on-to-off-align"], default="none")
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    output = diagnose_twix_dicom_candidates(
        paths.benchmark_root,
        args.output,
        series_filter=series_filter,
        raw_transform=args.raw_transform,
        dicom_profile=args.dicom_profile,
    )
    print(output / "twix_dicom_candidate_summary.csv")


if __name__ == "__main__":
    main()
