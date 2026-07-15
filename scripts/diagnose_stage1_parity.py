#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.dicom_raw import load_sample_spectra
from mrs_megapress_lcmodel.inventory import load_benchmark_series_config, scanner_dat_inventory
from mrs_megapress_lcmodel.raw_compare import comparison_grid_metrics
from mrs_megapress_lcmodel.scanner_dat import convert_edit_dat


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare stage-1 scanner .dat reconstruction with DICOM exports.")
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    rows = [row for row in scanner_dat_inventory(paths.benchmark_root) if row["status"] == "ok"]
    if series_filter:
        rows = [row for row in rows if row["series"] in series_filter]
    if args.limit > 0:
        rows = rows[: args.limit]

    series_config = load_benchmark_series_config(paths.benchmark_root).ready
    args.output.mkdir(parents=True, exist_ok=True)
    detail_rows: list[dict[str, str | float | int]] = []

    for row in rows:
        series_info = series_config[row["series"]]
        sample_path = paths.benchmark_root / row["series"] / row["sequence_variant"] / row["sample"]
        try:
            dicom = load_sample_spectra(sample_path)
        except RuntimeError as exc:
            detail_rows.append({
                "series": row["series"],
                "sample": row["sample"],
                "variant": "",
                "status": "missing_dicom",
                "error": str(exc),
            })
            continue
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        try:
            spectra, meta = convert_edit_dat(
                edit_dat,
                water_reference,
                preprocess="none",
                sequence_variant=row["sequence_variant"],
                stage1=series_info.stage1,
                sequence_family=series_info.sequence_family,
            )
        except Exception as exc:
            detail_rows.append({
                "series": row["series"],
                "sample": row["sample"],
                "variant": "",
                "status": "reconstruction_failed",
                "error": str(exc),
            })
            continue

        for variant in ("off", "diff"):
            dicom_key = "edit_off" if variant == "off" else "difference"
            if variant == "diff" and "difference" not in dicom and "edit_on" in dicom:
                dicom_fid = dicom["edit_on"].fid - dicom["edit_off"].fid
                dicom_meta = {
                    "deltat": 1.0 / dicom["edit_off"].sample_rate,
                    "hzpppm": dicom["edit_off"].omega,
                }
            elif variant == "off":
                dicom_fid = dicom["edit_off"].fid
                dicom_meta = {
                    "deltat": 1.0 / dicom["edit_off"].sample_rate,
                    "hzpppm": dicom["edit_off"].omega,
                }
            elif dicom_key in dicom:
                dicom_fid = dicom[dicom_key].fid
                spec = dicom[dicom_key]
                dicom_meta = {"deltat": 1.0 / spec.sample_rate, "hzpppm": spec.omega}
            else:
                continue
            metrics = comparison_grid_metrics(
                spectra[variant],
                dicom_fid,
                {"deltat": float(meta["deltat"]), "hzpppm": float(meta["hzpppm"])},
                dicom_meta,
            )
            detail_rows.append({
                "series": row["series"],
                "sample": row["sample"],
                "variant": variant,
                "stage1_profile": series_info.stage1.profile,
                "sequence_family": series_info.sequence_family,
                "status": "ok",
                "comparison_complex_correlation": metrics["comparison_complex_correlation"],
                "comparison_relative_residual_after_scale": metrics["comparison_relative_residual_after_scale"],
                "comparison_least_squares_scale_real": metrics.get("comparison_least_squares_scale_real", ""),
                "comparison_least_squares_scale_imag": metrics.get("comparison_least_squares_scale_imag", ""),
            })

    detail_path = args.output / "stage1_parity_detail.csv"
    fieldnames = sorted({key for row in detail_rows for key in row})
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(detail_rows)

    summary_path = args.output / "stage1_parity_summary.csv"
    summary_rows: list[dict[str, str | float | int]] = []
    ok_rows = [row for row in detail_rows if row.get("status") == "ok"]
    for (series, variant), group in sorted(
        {(str(row["series"]), str(row["variant"])): [] for row in ok_rows}.items()
    ):
        matched = [row for row in ok_rows if row["series"] == series and row["variant"] == variant]
        if not matched:
            continue
        summary_rows.append({
            "series": series,
            "variant": variant,
            "matched": len(matched),
            "mean_complex_correlation": float(np.mean([float(row["comparison_complex_correlation"]) for row in matched])),
            "mean_relative_residual_after_scale": float(np.mean([float(row["comparison_relative_residual_after_scale"]) for row in matched])),
            "stage1_profile": str(matched[0]["stage1_profile"]),
            "sequence_family": str(matched[0]["sequence_family"]),
        })
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=sorted({key for row in summary_rows for key in row}))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"wrote {detail_path}")
    print(f"wrote {summary_path}")


if __name__ == "__main__":
    main()
