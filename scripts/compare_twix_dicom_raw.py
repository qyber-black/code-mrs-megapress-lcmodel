#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.controls import write_raw
from mrs_megapress_lcmodel.dicom_raw import export_spectra, load_sample_spectra
from mrs_megapress_lcmodel.inventory import scanner_dat_inventory
from mrs_megapress_lcmodel.preprocess import apply_frequency_phase
from mrs_megapress_lcmodel.raw_compare import (
    best_scalar,
    complex_correlation,
    norm,
    parse_lcmodel_raw,
    relative_residual,
)
from mrs_megapress_lcmodel.scanner_dat import SCANNER_RECONSTRUCTION_PROFILES, convert_edit_dat


REPRESENTATION_TRANSFORMS = ("identity", "conjugate", "negate", "negate-conjugate")
FREQUENCY_SHIFT_GRID_HZ = (-40.0, -30.0, -20.0, -15.0, -10.0, -5.0, -2.0, 0.0, 2.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0)
POINT_SHIFT_GRID = (-8, -4, -2, -1, 0, 1, 2, 4, 8)


def _compare_fids(left: list[complex], right: list[complex]) -> dict[str, float | int]:
    scale = best_scalar(left, right)
    return {
        "matched_points": min(len(left), len(right)),
        "left_points": len(left),
        "right_points": len(right),
        "complex_correlation": complex_correlation(left, right),
        "relative_residual_after_scale": relative_residual(left, right, scale),
        "left_norm": norm(left),
        "right_norm": norm(right),
    }


def _representation_transform(fid: np.ndarray, transform: str) -> np.ndarray:
    if transform == "identity":
        return fid
    if transform == "conjugate":
        return np.conjugate(fid)
    if transform == "negate":
        return -fid
    if transform == "negate-conjugate":
        return -np.conjugate(fid)
    raise ValueError(f"Unknown representation transform: {transform}")


def _shift_points(fid: np.ndarray, shift_points: int) -> np.ndarray:
    if shift_points == 0:
        return fid
    shifted = np.zeros_like(fid)
    if shift_points > 0:
        shifted[shift_points:] = fid[:-shift_points]
    else:
        shifted[:shift_points] = fid[-shift_points:]
    return shifted


def _metric_values(left: np.ndarray, right: np.ndarray) -> tuple[float, float, complex]:
    left_values = [complex(value) for value in left]
    right_values = [complex(value) for value in right]
    scale = best_scalar(left_values, right_values)
    return relative_residual(left_values, right_values, scale), complex_correlation(left_values, right_values), scale


def best_representation_fit(candidate: np.ndarray, reference: np.ndarray, dwell: float) -> dict[str, float | str | int]:
    n = min(len(candidate), len(reference))
    if n == 0:
        return {
            "best_representation_residual": math.nan,
            "best_representation_correlation": math.nan,
            "best_representation_transform": "",
            "best_representation_frequency_shift_hz": math.nan,
            "best_representation_point_shift": 0,
            "best_representation_scale_real": math.nan,
            "best_representation_scale_imag": math.nan,
        }

    candidate = candidate[:n]
    reference = reference[:n]
    best: dict[str, float | str | int] | None = None
    for transform in REPRESENTATION_TRANSFORMS:
        transformed = _representation_transform(candidate, transform)
        for shift_points in POINT_SHIFT_GRID:
            shifted = _shift_points(transformed, shift_points)
            for frequency_shift_hz in FREQUENCY_SHIFT_GRID_HZ:
                if frequency_shift_hz and dwell > 0:
                    fitted = apply_frequency_phase(shifted, dwell, frequency_shift_hz, 0.0)
                else:
                    fitted = shifted
                residual, correlation, scale = _metric_values(reference, fitted)
                if best is None or residual < float(best["best_representation_residual"]):
                    best = {
                        "best_representation_residual": residual,
                        "best_representation_correlation": correlation,
                        "best_representation_transform": transform,
                        "best_representation_frequency_shift_hz": frequency_shift_hz,
                        "best_representation_point_shift": shift_points,
                        "best_representation_scale_real": scale.real,
                        "best_representation_scale_imag": scale.imag,
                    }
    assert best is not None
    return best


def compare_twix_dicom_raw(
    benchmark_root: Path,
    output_dir: Path,
    series_filter: set[str] | None = None,
    preprocess_profiles: tuple[str, ...] = ("none", "dat-b0-correct", "dat-off-only-align", "dat-water-svd-hybrid", "dat-combi-ws"),
    reconstruction_profiles: tuple[str, ...] = ("siemens-basic",),
    limit: int = 0,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str | float | int]] = []
    inventory = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if series_filter:
        inventory = [row for row in inventory if row["series"] in series_filter]
    if limit > 0:
        inventory = inventory[:limit]

    for row in inventory:
        series = row["series"]
        sample = row["sample"]
        sequence_variant = row["sequence_variant"]
        index = int(row["index"])
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        sample_path = benchmark_root / series / sequence_variant / sample
        if not sample_path.is_dir():
            continue
        try:
            dicom_spectra = load_sample_spectra(sample_path)
            dicom_exported, _, _ = export_spectra(dicom_spectra, "none")
        except RuntimeError as exc:
            print(f"WARNING: skipping DICOM export for {series}/{sample}: {exc}", flush=True)
            continue

        for reconstruction_profile in reconstruction_profiles:
            for profile in preprocess_profiles:
                spectra, meta = convert_edit_dat(
                    edit_dat,
                    water_reference if water_reference and water_reference.is_file() else None,
                    preprocess=profile,
                    reconstruction_profile=reconstruction_profile,
                    sequence_variant=sequence_variant,
                )
                for variant in ("off", "diff"):
                    twix_fid = spectra[variant]
                    dicom_fid = dicom_exported[variant]
                    twix_path = output_dir / "cache" / f"{series}_{index:04d}_{sample}_{reconstruction_profile}_{profile}_{variant}_twix.raw"
                    dicom_path = output_dir / "cache" / f"{series}_{index:04d}_{sample}_{reconstruction_profile}_{profile}_{variant}_dicom.raw"
                    twix_path.parent.mkdir(parents=True, exist_ok=True)
                    write_raw(twix_path, twix_fid, f"{series}:{sample}:{variant}:twix")
                    write_raw(dicom_path, dicom_fid, f"{series}:{sample}:{variant}:dicom")
                    metrics = _compare_fids(parse_lcmodel_raw(twix_path), parse_lcmodel_raw(dicom_path))
                    representation_metrics = best_representation_fit(
                        np.asarray(twix_fid, dtype=np.complex128),
                        np.asarray(dicom_fid, dtype=np.complex128),
                        float(meta.get("deltat", 0.0) or 0.0),
                    )
                    rows.append({
                        "series": series,
                        "index": index + 1,
                        "sample": sample,
                        "sequence_variant": sequence_variant,
                        "reconstruction_profile": reconstruction_profile,
                        "preprocess_profile": profile,
                        "variant": variant,
                        "edit_dat": str(edit_dat),
                        "water_reference_dat": str(water_reference or ""),
                        "water_reference_status": row.get("water_reference_status", ""),
                        "coil_weight_source": meta.get("coil_weight_source", ""),
                        "coil_combine_fallback": int(bool(meta.get("coil_combine_fallback"))),
                        "reconstruction_phasecor_available": int(bool(meta.get("reconstruction_phasecor_available"))),
                        "reconstruction_noise_available": int(bool(meta.get("reconstruction_noise_available"))),
                        "reconstruction_pointwise_coil_combine": int(bool(meta.get("reconstruction_pointwise_coil_combine"))),
                        "scan_pair_counter": meta.get("scan_pair_counter", ""),
                        "scan_complete_pairs": meta.get("scan_complete_pairs", ""),
                        "scan_pairing_fallback": int(bool(meta.get("scan_pairing_fallback", False))),
                        "scan_transient_alignment": int(bool(meta.get("scan_transient_alignment", False))),
                        "scan_pair_preserved": int(bool(meta.get("scan_pair_preserved", False))),
                        "scan_rejected_pairs": meta.get("scan_rejected_pairs", ""),
                        "scan_off_shift_median_hz": meta.get("scan_off_shift_median_hz", ""),
                        "scan_on_shift_median_hz": meta.get("scan_on_shift_median_hz", ""),
                        "scan_off_residual_median": meta.get("scan_off_residual_median", ""),
                        "scan_on_residual_median": meta.get("scan_on_residual_median", ""),
                        **representation_metrics,
                        **metrics,
                    })

    detail_path = output_dir / "twix_dicom_raw_comparison.csv"
    if rows:
        fieldnames = list(rows[0].keys())
        with detail_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare scanner .dat RAW exports with DICOM/IMA exports.")
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[], help="Limit to series ids, e.g. E6 E14")
    parser.add_argument("--limit", type=int, default=0, help="Limit the number of scanner spectra after series filtering.")
    parser.add_argument("--preprocess-profile", action="append", default=[], choices=["none", "dat-b0-correct", "dat-off-only-align", "dat-water-svd-hybrid", "dat-combi-ws"])
    parser.add_argument("--reconstruction-profile", action="append", default=[], choices=SCANNER_RECONSTRUCTION_PROFILES)
    args = parser.parse_args()
    paths = resolve_paths(benchmark_root=args.benchmark_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    output = compare_twix_dicom_raw(
        paths.benchmark_root,
        args.output,
        series_filter=series_filter,
        preprocess_profiles=tuple(args.preprocess_profile) if args.preprocess_profile else ("none", "dat-b0-correct", "dat-off-only-align", "dat-water-svd-hybrid", "dat-combi-ws"),
        reconstruction_profiles=tuple(args.reconstruction_profile) if args.reconstruction_profile else SCANNER_RECONSTRUCTION_PROFILES,
        limit=args.limit,
    )
    print(output / "twix_dicom_raw_comparison.csv")


if __name__ == "__main__":
    main()
