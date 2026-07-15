#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.dicom_raw import load_sample_spectra
from mrs_megapress_lcmodel.inventory import load_benchmark_series_config, scanner_dat_inventory
from mrs_megapress_lcmodel.raw_compare import archive_raw_index, comparison_grid_metrics, parse_lcmodel_raw
from mrs_megapress_lcmodel.scanner_dat import convert_edit_dat

README_TEXT = """# Tri-source stage-1 parity

This report compares three LCModel input sources at stage 1 (`preprocess=none`):

1. **scanner .dat** - Twix reconstruction from `convert_edit_dat` using per-series `info.json` stage1
2. **DICOM export** - scanner-export spectra from the benchmark DICOM/IMA/CSV folders
3. **archived RAW** - preserved historical LCModel `.RAW` files under `raw/`

## Interpreting archive gaps

Archived RAW files may include a **lineshape adjustment** step that is not replicated in this
Python pipeline. A persistent `dicom_vs_archive` or `dat_vs_archive` gap on OFF - especially when
`dat_vs_dicom` is good - often reflects that historical post-processing rather than a Twix bug.

Archive fidelity gates (corr > 0.95, residual < 0.15) are **diagnostic only** for this project.
Quantification MAE vs `concentrations.json` is the primary selection criterion.
"""


def _dicom_variant(dicom: dict, variant: str) -> tuple[np.ndarray, dict[str, float]] | None:
    if variant == "off":
        spec = dicom.get("edit_off")
        if spec is None:
            return None
        return spec.fid, {"deltat": 1.0 / spec.sample_rate, "hzpppm": spec.omega}
    if variant == "diff":
        if "difference" in dicom:
            spec = dicom["difference"]
            return spec.fid, {"deltat": 1.0 / spec.sample_rate, "hzpppm": spec.omega}
        if "edit_on" in dicom and "edit_off" in dicom:
            off = dicom["edit_off"]
            return dicom["edit_on"].fid - off.fid, {"deltat": 1.0 / off.sample_rate, "hzpppm": off.omega}
    return None


def _append_pair(
    detail_rows: list[dict[str, str | float | int]],
    *,
    series: str,
    sample: str,
    variant: str,
    comparison: str,
    left_label: str,
    right_label: str,
    left_fid: np.ndarray,
    right_fid: np.ndarray,
    left_meta: dict[str, float],
    right_meta: dict[str, float],
    extra: dict[str, str | float | int],
) -> None:
    metrics = comparison_grid_metrics(
        left_fid,
        right_fid,
        left_meta,
        right_meta,
    )
    detail_rows.append({
        "series": series,
        "sample": sample,
        "variant": variant,
        "comparison": comparison,
        "left_source": left_label,
        "right_source": right_label,
        "status": "ok",
        "comparison_complex_correlation": metrics["comparison_complex_correlation"],
        "comparison_relative_residual_after_scale": metrics["comparison_relative_residual_after_scale"],
        **extra,
    })


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare stage-1 scanner .dat reconstruction with DICOM exports and archived RAW.",
    )
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--archive-root", type=Path, default=None)
    parser.add_argument("--raw-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root, archive_raw_root=args.raw_root)
    archive_root = args.archive_root or paths.results_root
    raw_root = paths.archive_raw_root or paths.results_root / "raw"
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    inventory_rows = [row for row in scanner_dat_inventory(paths.benchmark_root) if row["status"] == "ok"]
    if series_filter:
        inventory_rows = [row for row in inventory_rows if row["series"] in series_filter]
    if args.limit > 0:
        inventory_rows = inventory_rows[: args.limit]

    series_config = load_benchmark_series_config(paths.benchmark_root).ready
    archive_index = archive_raw_index(archive_root, raw_root)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "README.md").write_text(README_TEXT)
    detail_rows: list[dict[str, str | float | int]] = []

    for row in inventory_rows:
        series_info = series_config[row["series"]]
        sample_path = paths.benchmark_root / row["series"] / row["sequence_variant"] / row["sample"]
        try:
            dicom = load_sample_spectra(sample_path)
        except RuntimeError as exc:
            detail_rows.append({
                "series": row["series"],
                "sample": row["sample"],
                "variant": "",
                "comparison": "",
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
                "comparison": "",
                "status": "reconstruction_failed",
                "error": str(exc),
            })
            continue

        dat_meta = {"deltat": float(meta["deltat"]), "hzpppm": float(meta["hzpppm"])}
        archive_series = series_info.resolved_archive_series_id
        archive_index_key = int(row["index"]) + 1
        extra = {
            "stage1_profile": series_info.stage1.profile,
            "sequence_family": series_info.sequence_family,
            "archive_series_id": archive_series,
            "coil_combine_phasecor_mode": str(meta.get("coil_combine_phasecor_mode", "")),
            "stage1_pair_transients": int(bool(meta.get("stage1_pair_transients"))),
        }

        for variant in ("off", "diff"):
            dicom_pair = _dicom_variant(dicom, variant)
            if dicom_pair is None:
                continue
            dicom_fid, dicom_meta = dicom_pair
            dat_fid = spectra[variant]
            _append_pair(
                detail_rows,
                series=row["series"],
                sample=row["sample"],
                variant=variant,
                comparison="dat_vs_dicom",
                left_label="scanner_dat",
                right_label="dicom",
                left_fid=dat_fid,
                right_fid=dicom_fid,
                left_meta=dat_meta,
                right_meta=dicom_meta,
                extra=extra,
            )
            archive_key = (archive_series, archive_index_key, variant)
            if archive_key in archive_index:
                archive_path, archive_meta = archive_index[archive_key]
                archive_fid = np.asarray(parse_lcmodel_raw(archive_path), dtype=np.complex128)
                archive_timing = {
                    "deltat": float(archive_meta.get("deltat", 0.0) or 0.0),
                    "hzpppm": float(archive_meta.get("hzpppm", 0.0) or 0.0),
                }
                _append_pair(
                    detail_rows,
                    series=row["series"],
                    sample=row["sample"],
                    variant=variant,
                    comparison="dat_vs_archive",
                    left_label="scanner_dat",
                    right_label="archived_raw",
                    left_fid=dat_fid,
                    right_fid=archive_fid,
                    left_meta=dat_meta,
                    right_meta=archive_timing,
                    extra={**extra, "archive_raw": str(archive_path)},
                )
                _append_pair(
                    detail_rows,
                    series=row["series"],
                    sample=row["sample"],
                    variant=variant,
                    comparison="dicom_vs_archive",
                    left_label="dicom",
                    right_label="archived_raw",
                    left_fid=dicom_fid,
                    right_fid=archive_fid,
                    left_meta=dicom_meta,
                    right_meta=archive_timing,
                    extra={**extra, "archive_raw": str(archive_path)},
                )

    detail_path = args.output / "tri_source_parity_detail.csv"
    fieldnames = sorted({key for row in detail_rows for key in row})
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(detail_rows)

    summary_path = args.output / "tri_source_parity_summary.csv"
    summary_rows: list[dict[str, str | float | int]] = []
    ok_rows = [row for row in detail_rows if row.get("status") == "ok"]
    keys = sorted({(str(row["series"]), str(row["variant"]), str(row["comparison"])) for row in ok_rows})
    for series, variant, comparison in keys:
        matched = [
            row for row in ok_rows
            if row["series"] == series and row["variant"] == variant and row["comparison"] == comparison
        ]
        if not matched:
            continue
        summary_rows.append({
            "series": series,
            "variant": variant,
            "comparison": comparison,
            "matched": len(matched),
            "mean_complex_correlation": float(np.mean([float(row["comparison_complex_correlation"]) for row in matched])),
            "mean_relative_residual_after_scale": float(np.mean([float(row["comparison_relative_residual_after_scale"]) for row in matched])),
            "stage1_profile": str(matched[0].get("stage1_profile", "")),
            "sequence_family": str(matched[0].get("sequence_family", "")),
            "archive_series_id": str(matched[0].get("archive_series_id", "")),
        })
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=sorted({key for row in summary_rows for key in row}))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"wrote {detail_path}")
    print(f"wrote {summary_path}")
    print(f"wrote {args.output / 'README.md'}")


if __name__ == "__main__":
    main()
