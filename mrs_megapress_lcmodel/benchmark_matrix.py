from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from .archive import archive_inputs_available, prepare_archive_jobs
from .collect import collect_tables
from .compare import mean, median, normalised_abs_errors, per_metabolite_metrics_from_long
from .concentrations import complete_metabolite_dict, ground_truth_for_archive_row, load_ground_truth_index
from .controls import CONTROL_PROFILES
from .dicom_raw import DICOM_PREPROCESS_PROFILES, prepare_dicom_jobs
from .lcmodel import run_jobs
from .pairwise import load_pairwise_summary, pairwise_metric
from .preprocess import DAT_PREPROCESS_PROFILES, PREPROCESS_PROFILES
from .raw_compare import compare_raw_sources
from .scanner_dat import DEFAULT_SCANNER_RAW_SCALE, prepare_scanner_raw_jobs
from .series_info import benchmark_series_for_archive_id
from .util import ALL_METABOLITES, METABOLITES, parse_float, target_metabolite


DEFAULT_CONTROL_PROFILE = "megapress-archive-refined"


@dataclass(frozen=True)
class BenchmarkArm:
    arm_id: str
    input_source: str
    preprocess_profile: str


def benchmark_arms(
    include_archive: bool = False,
    include_dicom: bool = True,
    include_scanner: bool = True,
    dicom_profiles: tuple[str, ...] = ("none",),
    scanner_profiles: tuple[str, ...] = ("none",),
) -> list[BenchmarkArm]:
    arms: list[BenchmarkArm] = []
    if include_archive:
        arms.append(BenchmarkArm("archived-raw", "archived_raw", "archived"))
    if include_dicom:
        for profile in dicom_profiles:
            arms.append(BenchmarkArm(f"dicom-{profile}", "dicom", profile))
    if include_scanner:
        for profile in scanner_profiles:
            arms.append(BenchmarkArm(f"scanner-{profile}", "scanner_dat", profile))
    return arms


def benchmark_quant_grid_arms(
    *,
    scanner_profiles: tuple[str, ...] | None = None,
    dicom_profiles: tuple[str, ...] | None = None,
    include_archive: bool = True,
) -> list[BenchmarkArm]:
    arms: list[BenchmarkArm] = []
    if include_archive:
        arms.append(BenchmarkArm("archived-raw", "archived_raw", "archived"))
    for profile in dicom_profiles or DICOM_PREPROCESS_PROFILES:
        arms.append(BenchmarkArm(f"dicom-{profile}", "dicom", profile))
    for profile in scanner_profiles or DAT_PREPROCESS_PROFILES:
        arms.append(BenchmarkArm(f"scanner-{profile}", "scanner_dat", profile))
    return arms


def benchmark_dat_arms(
    include_reference: bool = True,
    preprocess_subset: tuple[str, ...] | None = None,
    *,
    dicom_reference_only: bool = False,
) -> list[BenchmarkArm]:
    arms: list[BenchmarkArm] = []
    if include_reference:
        if dicom_reference_only:
            arms.append(BenchmarkArm("dicom-none", "dicom", "none"))
        else:
            arms.append(BenchmarkArm("archived-raw", "archived_raw", "archived"))
            for profile in DICOM_PREPROCESS_PROFILES:
                arms.append(BenchmarkArm(f"dicom-{profile}", "dicom", profile))
    elif dicom_reference_only:
        arms.append(BenchmarkArm("dicom-none", "dicom", "none"))
    profiles = preprocess_subset or DAT_PREPROCESS_PROFILES
    for profile in profiles:
        if profile not in DAT_PREPROCESS_PROFILES:
            raise ValueError(f"Unknown dat preprocess profile in subset: {profile}")
        arms.append(BenchmarkArm(f"scanner-{profile}", "scanner_dat", profile))
    return arms


def stage1_profile_histogram(benchmark_root: Path) -> dict[str, int]:
    from .inventory import load_benchmark_series_config

    histogram: dict[str, int] = {}
    for info in load_benchmark_series_config(benchmark_root, validate=False).ready.values():
        histogram[info.stage1.profile] = histogram.get(info.stage1.profile, 0) + 1
    return histogram


def arm_output_dir(run_root: Path, arm: BenchmarkArm) -> Path:
    return run_root / "arms" / arm.arm_id


def arms_from_run_manifest(run_root: Path) -> list[BenchmarkArm] | None:
    manifest_path = run_root / "benchmark_matrix_manifest.json"
    if not manifest_path.is_file():
        return None
    manifest = json.loads(manifest_path.read_text())
    arms: list[BenchmarkArm] = []
    for row in manifest.get("arms", []):
        if row.get("status") == "failed" or not row.get("arm_id"):
            continue
        arms.append(BenchmarkArm(
            arm_id=str(row["arm_id"]),
            input_source=str(row["input_source"]),
            preprocess_profile=str(row["preprocess_profile"]),
        ))
    return arms or None


def prepare_arm(
    arm: BenchmarkArm,
    output: Path,
    *,
    benchmark_root: Path,
    basis_root: Path,
    archive_root: Path,
    archive_raw_root: Path,
    control_profile: str = DEFAULT_CONTROL_PROFILE,
    key: str = "210387309",
    limit_series: int = 0,
    limit_spectra: int = 0,
    series_filter: set[str] | None = None,
) -> int:
    if arm.input_source == "archived_raw":
        archive_limit = 0
        if limit_spectra > 0 or limit_series > 0:
            archive_limit = max(limit_spectra, 1) if limit_spectra > 0 else 0
            if limit_series > 0:
                # Approximate: each series has ~10-12 archive rows in this benchmark.
                archive_limit = limit_series * 12 if archive_limit == 0 else archive_limit
        return prepare_archive_jobs(
            archive_root,
            archive_raw_root,
            basis_root,
            output,
            benchmark_root=benchmark_root,
            limit=archive_limit,
        )
    if arm.input_source == "dicom":
        return prepare_dicom_jobs(
            benchmark_root,
            basis_root,
            output,
            control_profile=control_profile,
            key=key,
            preprocess=arm.preprocess_profile,
            limit_series=limit_series,
            limit_spectra=limit_spectra,
            series_filter=series_filter,
        )
    if arm.input_source == "scanner_dat":
        # Scanner .dat needs a control that leaves the first-order phase free
        # (megapress-fit-phase). Route to it when the caller passes the default
        # archive control, but honour an explicit non-default override.
        scanner_control = (
            "megapress-fit-phase"
            if control_profile == DEFAULT_CONTROL_PROFILE
            else control_profile
        )
        return prepare_scanner_raw_jobs(
            benchmark_root,
            basis_root,
            output,
            control_profile=scanner_control,
            key=key,
            preprocess=arm.preprocess_profile,
            raw_scale=DEFAULT_SCANNER_RAW_SCALE,
            limit=limit_spectra if limit_spectra > 0 else 0,
            series_filter=series_filter,
        )
    raise ValueError(f"Unknown benchmark arm input source: {arm.input_source}")


def run_benchmark_matrix(
    run_root: Path,
    *,
    benchmark_root: Path,
    basis_root: Path,
    archive_root: Path,
    archive_raw_root: Path,
    lcmodel_binary: Path,
    control_profile: str = DEFAULT_CONTROL_PROFILE,
    key: str = "210387309",
    arms: list[BenchmarkArm] | None = None,
    limit_series: int = 0,
    limit_spectra: int = 0,
    series_filter: set[str] | None = None,
    force: bool = False,
) -> Path:
    run_root.mkdir(parents=True, exist_ok=True)
    selected_arms = arms if arms is not None else benchmark_arms()
    manifest = {
        "control_profile": control_profile,
        "benchmark_root": str(benchmark_root),
        "stage1_profile_histogram": stage1_profile_histogram(benchmark_root),
        "arms": [],
    }
    failed_arms: list[str] = []
    for arm in selected_arms:
        arm_dir = arm_output_dir(run_root, arm)
        try:
            written = prepare_arm(
                arm,
                arm_dir,
                benchmark_root=benchmark_root,
                basis_root=basis_root,
                archive_root=archive_root,
                archive_raw_root=archive_raw_root,
                control_profile=control_profile,
                key=key,
                limit_series=limit_series,
                limit_spectra=limit_spectra,
                series_filter=series_filter,
            )
            run_jobs(arm_dir, lcmodel_binary, force=force)
            collect_tables(arm_dir)
            manifest["arms"].append({
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                "output": str(arm_dir),
                "jobs_written": written,
                "long_csv": str(arm_dir / "lcmodel_quantification_long.csv"),
                "status": "ok",
            })
        except Exception as exc:
            print(f"ERROR: benchmark arm {arm.arm_id} failed: {exc}", flush=True)
            failed_arms.append(arm.arm_id)
            manifest["arms"].append({
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                "output": str(arm_dir),
                "status": "failed",
                "error": str(exc),
            })
    manifest_path = run_root / "benchmark_matrix_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    if failed_arms:
        raise SystemExit(f"{len(failed_arms)} benchmark arm(s) failed: {', '.join(failed_arms)}")
    compare_ground_truth_matrix(benchmark_root, run_root, run_root / "ground-truth-comparison")
    if archive_inputs_available(archive_root, archive_raw_root):
        compare_archive_raw_matrix(
            archive_root,
            archive_raw_root,
            run_root,
            run_root / "archive-raw-fidelity",
            selected_arms,
            benchmark_root=benchmark_root,
        )
    else:
        compare_archive_raw_matrix(
            archive_root,
            archive_raw_root,
            run_root,
            run_root / "archive-raw-fidelity",
            [],
            benchmark_root=benchmark_root,
        )
    return manifest_path


def compare_archive_raw_matrix(
    archive_root: Path,
    archive_raw_root: Path,
    run_root: Path,
    output_dir: Path,
    arms: list[BenchmarkArm] | None = None,
    *,
    benchmark_root: Path | None = None,
    series_aliases: dict[str, str] | None = None,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    selected_arms = arms if arms is not None else benchmark_arms()
    archive_available = archive_inputs_available(archive_root, archive_raw_root)
    if series_aliases is None and benchmark_root is not None:
        from .series_info import load_archive_series_aliases

        series_aliases = load_archive_series_aliases(benchmark_root)
    summary_rows: list[dict[str, str | float | int]] = []
    by_series_rows: list[dict[str, str | float | int]] = []
    for arm in selected_arms:
        if arm.input_source == "archived_raw":
            continue
        if not archive_available:
            continue
        arm_dir = arm_output_dir(run_root, arm)
        if not arm_dir.is_dir():
            continue
        arm_out = output_dir / "arms" / arm.arm_id
        compare_raw_sources(
            archive_root,
            archive_raw_root,
            arm_dir,
            arm_out,
            series_aliases=series_aliases,
        )
        summary_path = arm_out / "raw_source_summary.csv"
        if summary_path.is_file():
            with summary_path.open(newline="") as handle:
                for row in csv.DictReader(handle):
                    summary_rows.append({
                        "arm_id": arm.arm_id,
                        "input_source": arm.input_source,
                        "preprocess_profile": arm.preprocess_profile,
                        "variant": row["variant"],
                        "matched": int(row["matched"]),
                        "byte_identical": int(row["byte_identical"]),
                        "mean_norm_ratio_generated_over_archive": parse_float(row["mean_norm_ratio_generated_over_archive"]),
                        "mean_complex_correlation": parse_float(row["mean_complex_correlation"]),
                        "mean_relative_residual_after_scale": parse_float(row["mean_relative_residual_after_scale"]),
                        "mean_comparison_complex_correlation": parse_float(row.get("mean_comparison_complex_correlation", "")),
                        "mean_comparison_relative_residual_after_scale": parse_float(row.get("mean_comparison_relative_residual_after_scale", "")),
                        "raw_source_summary": str(summary_path),
                    })
        by_series_path = arm_out / "raw_source_by_series.csv"
        if by_series_path.is_file():
            with by_series_path.open(newline="") as handle:
                for row in csv.DictReader(handle):
                    by_series_rows.append({
                        "arm_id": arm.arm_id,
                        "input_source": arm.input_source,
                        "preprocess_profile": arm.preprocess_profile,
                        "series": row["series"],
                        "variant": row["variant"],
                        "matched": int(row["matched"]),
                        "byte_identical": int(row["byte_identical"]),
                        "mean_complex_correlation": parse_float(row["mean_complex_correlation"]),
                        "mean_relative_residual_after_scale": parse_float(row["mean_relative_residual_after_scale"]),
                        "mean_comparison_complex_correlation": parse_float(row.get("mean_comparison_complex_correlation", "")),
                        "mean_comparison_relative_residual_after_scale": parse_float(row.get("mean_comparison_relative_residual_after_scale", "")),
                        "gate_corr_pass": int(row["gate_corr_pass"]),
                        "gate_residual_pass": int(row["gate_residual_pass"]),
                        "raw_source_by_series": str(by_series_path),
                    })

    summary_fields = [
        "arm_id",
        "input_source",
        "preprocess_profile",
        "variant",
        "matched",
        "byte_identical",
        "mean_norm_ratio_generated_over_archive",
        "mean_complex_correlation",
        "mean_relative_residual_after_scale",
        "mean_comparison_complex_correlation",
        "mean_comparison_relative_residual_after_scale",
        "raw_source_summary",
    ]
    summary_matrix = output_dir / "archive_raw_fidelity_summary.csv"
    with summary_matrix.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summary_rows)

    by_series_fields = [
        "arm_id",
        "input_source",
        "preprocess_profile",
        "series",
        "variant",
        "matched",
        "byte_identical",
        "mean_complex_correlation",
        "mean_relative_residual_after_scale",
        "mean_comparison_complex_correlation",
        "mean_comparison_relative_residual_after_scale",
        "gate_corr_pass",
        "gate_residual_pass",
        "raw_source_by_series",
    ]
    by_series_matrix = output_dir / "archive_raw_fidelity_by_series.csv"
    with by_series_matrix.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=by_series_fields)
        writer.writeheader()
        writer.writerows(by_series_rows)
    return output_dir


def _attach_ground_truth(
    predictions: list[dict[str, str | float | int]],
    benchmark_root: Path,
) -> None:
    truth_index = load_ground_truth_index(benchmark_root)
    for row in predictions:
        if row.get("ground_truth") not in ("", None):
            continue
        truth = truth_index.get((str(row["series"]), int(row["index"])), {})
        gt = truth.get(str(row["metabolite"]), math.nan)
        row["ground_truth"] = gt if not (isinstance(gt, float) and math.isnan(gt)) else ""


def build_detail_rows(
    benchmark_root: Path,
    run_root: Path,
    arms: list[BenchmarkArm] | None = None,
) -> list[dict[str, str | float | int]]:
    selected_arms = arms or benchmark_arms()
    detail_rows: list[dict[str, str | float | int]] = []
    for arm in selected_arms:
        long_csv = arm_output_dir(run_root, arm) / "lcmodel_quantification_long.csv"
        if not long_csv.is_file():
            continue
        if arm.input_source == "archived_raw":
            predictions = _archive_prediction_rows(long_csv, arm, benchmark_root)
        else:
            predictions = _prediction_rows(long_csv, arm)
            _attach_ground_truth(predictions, benchmark_root)
        detail_rows.extend(predictions)
    return detail_rows


def _spectrum_error_rows(
    detail_rows: list[dict[str, str | float | int]],
) -> list[dict[str, str | float | int | bool]]:
    grouped: dict[tuple[str, str, str, str, str, int, str], list[dict[str, str | float | int]]] = {}
    for row in detail_rows:
        key = (
            str(row["arm_id"]),
            str(row["input_source"]),
            str(row["preprocess_profile"]),
            str(row.get("control_profile", "")),
            str(row["series"]),
            int(row["index"]),
            str(row["variant"]),
        )
        grouped.setdefault(key, []).append(row)

    spectrum_rows: list[dict[str, str | float | int | bool]] = []
    for key, rows in sorted(grouped.items()):
        arm_id, input_source, preprocess_profile, control_profile, series, index, variant = key
        by_metab_pred: dict[str, float] = {}
        by_metab_truth: dict[str, float] = {}
        sample = ""
        archive_row = ""
        for row in rows:
            metab = str(row["metabolite"])
            by_metab_pred[metab] = float(row["lcmodel_concentration"])
            gt = row.get("ground_truth")
            if gt not in ("", None):
                try:
                    gt_value = float(gt)
                except (TypeError, ValueError):
                    continue
                if not math.isnan(gt_value):
                    by_metab_truth[metab] = gt_value
            if not sample:
                sample = str(row.get("id") or row.get("sample") or "")
            if row.get("archive_row"):
                archive_row = str(row["archive_row"])

        wide: dict[str, str | float | int | bool] = {
            "arm_id": arm_id,
            "input_source": input_source,
            "preprocess_profile": preprocess_profile,
            "control_profile": control_profile,
            "series": series,
            "index": index,
            "sample": sample,
            "variant": variant,
            "archive_row": archive_row,
        }
        for metab in ALL_METABOLITES:
            wide[metab] = by_metab_pred.get(metab, "")
            wide[f"{metab}_truth"] = by_metab_truth.get(metab, "")

        nmaes: list[float] = []
        if by_metab_truth and any(by_metab_truth.values()):
            # Per-series metabolite set = the metabolites this series has ground truth for.
            # Titration series -> the core 5 (unchanged); gel phantoms additionally score mI/Tau.
            comparison_metabs = [m for m in ALL_METABOLITES if m in by_metab_truth]
            errors = normalised_abs_errors(by_metab_pred, by_metab_truth, metabolites=comparison_metabs)
            for metab in ALL_METABOLITES:
                if metab in by_metab_truth:
                    value = errors[metab]
                    wide[f"{metab}_nmae"] = value
                    nmaes.append(value)
                else:
                    wide[f"{metab}_nmae"] = ""
            wide["spectrum_overall_nmae"] = mean(nmaes) if nmaes else ""
        else:
            for metab in ALL_METABOLITES:
                wide[f"{metab}_nmae"] = ""
            wide["spectrum_overall_nmae"] = ""
        spectrum_rows.append(wide)
    return spectrum_rows


def _mae_summary_rows(
    run_id: str,
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> list[dict[str, str | float | int]]:
    summary: list[dict[str, str | float | int]] = []
    by_arm_variant: dict[tuple[str, str, str, str, str], list[dict[str, str | float | int | bool]]] = {}
    for row in spectrum_rows:
        key = (
            str(row["arm_id"]),
            str(row["input_source"]),
            str(row["preprocess_profile"]),
            str(row["variant"]),
        )
        by_arm_variant.setdefault(key, []).append(row)

    for (arm_id, input_source, preprocess_profile, variant), rows in sorted(by_arm_variant.items()):
        for metab in ALL_METABOLITES:
            values = [
                float(row[f"{metab}_nmae"])
                for row in rows
                if row.get(f"{metab}_nmae") not in ("", None) and not (
                    isinstance(row.get(f"{metab}_nmae"), float) and math.isnan(float(row[f"{metab}_nmae"]))
                )
            ]
            if not values:
                continue
            summary.append({
                "run_id": run_id,
                "arm_id": arm_id,
                "input_source": input_source,
                "preprocess_profile": preprocess_profile,
                "variant": variant,
                "aggregation": "metabolite",
                "series": "",
                "metabolite": metab,
                "mae": mean(values),
                "matched_spectra": len(values),
            })

        by_series: dict[str, list[float]] = {}
        for row in rows:
            if row.get("spectrum_overall_nmae") in ("", None):
                continue
            by_series.setdefault(str(row["series"]), []).append(float(row["spectrum_overall_nmae"]))
        for series, values in sorted(by_series.items()):
            summary.append({
                "run_id": run_id,
                "arm_id": arm_id,
                "input_source": input_source,
                "preprocess_profile": preprocess_profile,
                "variant": variant,
                "aggregation": "series",
                "series": series,
                "metabolite": "",
                "mae": mean(values),
                "matched_spectra": len(values),
            })
    return summary


def _metabolite_mae_by_series_rows(
    run_id: str,
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> list[dict[str, str | float | int]]:
    grouped: dict[tuple[str, str, str, str, str, str], list[float]] = {}
    counts: dict[tuple[str, str, str, str, str, str], int] = {}
    for row in spectrum_rows:
        series = str(row.get("series", ""))
        if not series:
            continue
        for metab in ALL_METABOLITES:
            value = row.get(f"{metab}_nmae")
            if value in ("", None):
                continue
            try:
                nmae = float(value)
            except (TypeError, ValueError):
                continue
            if math.isnan(nmae):
                continue
            key = (
                str(row["arm_id"]),
                str(row["input_source"]),
                str(row["preprocess_profile"]),
                str(row["variant"]),
                series,
                metab,
            )
            grouped.setdefault(key, []).append(nmae)
            counts[key] = counts.get(key, 0) + 1

    rows: list[dict[str, str | float | int]] = []
    for key, values in sorted(grouped.items()):
        arm_id, input_source, preprocess_profile, variant, series, metab = key
        rows.append({
            "run_id": run_id,
            "arm_id": arm_id,
            "input_source": input_source,
            "preprocess_profile": preprocess_profile,
            "variant": variant,
            "series": series,
            "metabolite": metab,
            "mae": mean(values),
            "matched_spectra": counts[key],
        })
    return rows


def export_benchmark_results(
    benchmark_root: Path,
    run_root: Path,
    output_dir: Path,
    run_id: str,
    arms: list[BenchmarkArm] | None = None,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    variants_dir = output_dir / "variants"
    variants_dir.mkdir(parents=True, exist_ok=True)
    for stale in variants_dir.glob("*.csv"):
        stale.unlink()
    selected_arms = arms or arms_from_run_manifest(run_root) or benchmark_arms()
    detail_rows = build_detail_rows(benchmark_root, run_root, selected_arms)
    spectrum_rows = _spectrum_error_rows(detail_rows)

    identity_fields = [
        "run_id",
        "arm_id",
        "input_source",
        "preprocess_profile",
        "control_profile",
        "series",
        "index",
        "sample",
        "variant",
        "archive_row",
    ]
    value_fields = [field for metab in ALL_METABOLITES for field in (metab, f"{metab}_truth", f"{metab}_nmae")]
    wide_fields = identity_fields + value_fields + ["spectrum_overall_nmae"]

    by_arm: dict[str, list[dict[str, str | float | int | bool]]] = {}
    for row in spectrum_rows:
        by_arm.setdefault(str(row["arm_id"]), []).append(row)

    exported_arms = []
    for arm in selected_arms:
        arm_rows = by_arm.get(arm.arm_id, [])
        if not arm_rows:
            continue
        path = variants_dir / f"{arm.arm_id}.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=wide_fields, extrasaction="ignore")
            writer.writeheader()
            for row in arm_rows:
                writer.writerow({"run_id": run_id, **row})
        exported_arms.append({
            "arm_id": arm.arm_id,
            "input_source": arm.input_source,
            "preprocess_profile": arm.preprocess_profile,
            "spectra_rows": len(arm_rows),
            "csv": str(path),
        })

    summary_rows = _mae_summary_rows(run_id, spectrum_rows)
    summary_path = output_dir / "benchmark_mae_summary.csv"
    summary_fields = [
        "run_id",
        "arm_id",
        "input_source",
        "preprocess_profile",
        "variant",
        "aggregation",
        "series",
        "metabolite",
        "mae",
        "matched_spectra",
    ]
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summary_rows)

    metabolite_by_series_rows = _metabolite_mae_by_series_rows(run_id, spectrum_rows)
    metabolite_by_series_path = output_dir / "metabolite_mae_by_series.csv"
    metabolite_fields = [
        "run_id",
        "arm_id",
        "input_source",
        "preprocess_profile",
        "variant",
        "series",
        "metabolite",
        "mae",
        "matched_spectra",
    ]
    with metabolite_by_series_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=metabolite_fields)
        writer.writeheader()
        writer.writerows(metabolite_by_series_rows)

    per_metabolite_path, per_metabolite_across_path = _export_per_metabolite_metrics(
        run_root, output_dir, selected_arms, run_id
    )
    metab_stats_path, metab_across_path = _export_metabolite_mae_stats(run_id, spectrum_rows, output_dir)
    selected_by_series_path, selected_summary_path = _export_selected_result(output_dir, spectrum_rows)
    common_spectra_path = _export_common_spectra(output_dir, spectrum_rows)
    mae_summary_md_path = _write_mae_summary_markdown(output_dir)
    raw_fidelity_path = _export_raw_fidelity(run_root, output_dir)
    pairwise_summary_path = _export_pairwise_raw(run_root, output_dir)
    ground_truth_paths = _export_ground_truth(run_root, output_dir)
    selection_path = _write_reconstruction_selection_summary(output_dir, summary_rows, raw_fidelity_path, pairwise_summary_path)
    quant_selection_path = _write_quant_selection_by_series(
        output_dir,
        summary_rows,
        raw_fidelity_path,
        benchmark_root,
    )

    run_manifest_path = run_root / "benchmark_matrix_manifest.json"
    run_manifest = json.loads(run_manifest_path.read_text()) if run_manifest_path.is_file() else {}
    manifest = {
        "run_id": run_id,
        "run_root": str(run_root),
        "output_dir": str(output_dir),
        "control_profile": run_manifest.get("control_profile", DEFAULT_CONTROL_PROFILE),
        "benchmark_root": run_manifest.get("benchmark_root", str(benchmark_root)),
        "arms": exported_arms,
        "summary_csv": str(summary_path),
        "metabolite_mae_by_series_csv": str(metabolite_by_series_path),
        "per_metabolite_metrics_csv": str(per_metabolite_path),
        "per_metabolite_across_series_csv": str(per_metabolite_across_path),
        "metabolite_mae_stats_csv": str(metab_stats_path),
        "metabolite_mae_across_series_csv": str(metab_across_path),
        "selected_result_by_series_csv": str(selected_by_series_path),
        "selected_result_summary_csv": str(selected_summary_path),
        "arm_comparison_common_spectra_csv": str(common_spectra_path),
        "mae_summary_md": str(mae_summary_md_path),
        "archive_raw_fidelity_csv": str(raw_fidelity_path) if raw_fidelity_path is not None else "",
        "pairwise_raw_summary_csv": str(pairwise_summary_path) if pairwise_summary_path is not None else "",
        "ground_truth_comparison_summary_csv": ground_truth_paths.get("summary_csv", ""),
        "ground_truth_comparison_summary_md": ground_truth_paths.get("summary_md", ""),
        "ground_truth_comparison_detail_csv": ground_truth_paths.get("detail_csv", ""),
        "reconstruction_selection_csv": str(selection_path),
        "quant_selection_by_series_csv": str(quant_selection_path) if quant_selection_path is not None else "",
    }
    manifest_path = output_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    return output_dir


def _sample_std(values: list[float], m: float) -> float:
    if len(values) < 2:
        return 0.0
    return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1))


def _mae_stat_row(values: list[float]) -> dict[str, float | int]:
    """Mean/std/median + normal-approx 95% CI on the mean of a list of nMAE values."""
    n = len(values)
    m = mean(values) if values else float("nan")
    sd = _sample_std(values, m)
    se = sd / math.sqrt(n) if n > 0 else 0.0
    return {
        "n": n,
        "mae": round(m, 4) if n else "",
        "std": round(sd, 4) if n else "",
        "median": round(median(values), 4) if n else "",
        "ci95_lo": round(m - 1.96 * se, 4) if n else "",
        "ci95_hi": round(m + 1.96 * se, 4) if n else "",
    }


def _export_metabolite_mae_stats(
    run_id: str,
    spectrum_rows: list[dict[str, str | float | int | bool]],
    output_dir: Path,
) -> tuple[Path, Path]:
    """Primary metric: max-normalised concentration MAE per metabolite, WITH spread.

    Reports, from the per-spectrum max-normalised absolute errors, the mean MAE plus
    std-dev, median, and a 95% CI on the mean - per (arm, series, variant, metabolite)
    and aggregated across series two ways: pooled over all spectra, and as the
    mean/std of the per-series MAEs.
    """
    per_series_cells: dict[tuple[str, str, str, str, str, str], list[float]] = defaultdict(list)
    for row in spectrum_rows:
        for metab in ALL_METABOLITES:
            value = row.get(f"{metab}_nmae")
            if value in ("", None):
                continue
            try:
                value = float(value)
            except (TypeError, ValueError):
                continue
            if value != value:  # NaN
                continue
            key = (
                str(row["arm_id"]), str(row["input_source"]), str(row["preprocess_profile"]),
                str(row["series"]), str(row["variant"]), metab,
            )
            per_series_cells[key].append(value)

    per_series_rows: list[dict[str, str | float | int]] = []
    pooled: dict[tuple[str, str, str, str, str], list[float]] = defaultdict(list)
    series_means: dict[tuple[str, str, str, str, str], list[float]] = defaultdict(list)
    for (arm, src, prep, series, variant, metab), values in sorted(per_series_cells.items()):
        stat = _mae_stat_row(values)
        per_series_rows.append({
            "run_id": run_id, "arm_id": arm, "input_source": src, "preprocess_profile": prep,
            "series": series, "variant": variant, "metabolite": metab,
            "n_spectra": stat["n"], "mae": stat["mae"], "std": stat["std"],
            "median": stat["median"], "ci95_lo": stat["ci95_lo"], "ci95_hi": stat["ci95_hi"],
        })
        agg_key = (arm, src, prep, variant, metab)
        pooled[agg_key].extend(values)
        if isinstance(stat["mae"], float):
            series_means[agg_key].append(stat["mae"])

    per_series_path = output_dir / "metabolite_mae_stats.csv"
    with per_series_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "run_id", "arm_id", "input_source", "preprocess_profile", "series", "variant",
            "metabolite", "n_spectra", "mae", "std", "median", "ci95_lo", "ci95_hi",
        ])
        writer.writeheader()
        writer.writerows(per_series_rows)

    across_path = output_dir / "metabolite_mae_across_series.csv"
    with across_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "run_id", "arm_id", "input_source", "preprocess_profile", "variant", "metabolite",
            "n_series", "n_spectra", "pooled_mae", "pooled_std", "pooled_ci95_lo",
            "pooled_ci95_hi", "series_mean_mae", "series_std_mae",
        ])
        writer.writeheader()
        for agg_key in sorted(pooled):
            arm, src, prep, variant, metab = agg_key
            pooled_stat = _mae_stat_row(pooled[agg_key])
            means = series_means[agg_key]
            smean = mean(means) if means else float("nan")
            writer.writerow({
                "run_id": run_id, "arm_id": arm, "input_source": src, "preprocess_profile": prep,
                "variant": variant, "metabolite": metab,
                "n_series": len(means), "n_spectra": pooled_stat["n"],
                "pooled_mae": pooled_stat["mae"], "pooled_std": pooled_stat["std"],
                "pooled_ci95_lo": pooled_stat["ci95_lo"], "pooled_ci95_hi": pooled_stat["ci95_hi"],
                "series_mean_mae": round(smean, 4) if means else "",
                "series_std_mae": round(_sample_std(means, smean), 4) if means else "",
            })
    return per_series_path, across_path


def _write_mae_summary_markdown(output_dir: Path) -> Path:
    """Human-readable headline focused on the primary metric: max-normalised concentration MAE.

    Leads with the selected best-source result, then per-metabolite MAE (mean +/- std, 95% CI)
    across series for the two reference arms. Reads the CSVs written earlier in the export.
    """
    def read(name: str) -> list[dict[str, str]]:
        path = output_dir / name
        if not path.is_file():
            return []
        with path.open() as handle:
            return list(csv.DictReader(handle))

    lines = [
        "# Benchmark concentration MAE (max-normalised)",
        "",
        "Primary metric: max-normalised concentration mean absolute error (nMAE) vs benchmark",
        "`info.json` `concentrations`. Lower is better. Errors reported as mean +/- std with a",
        "normal-approximation 95% CI on the mean.",
        "",
        "NAA is the largest metabolite of most spectra and of their truth, so its error is then",
        "exactly 0 by the normalisation; the other metabolites carry the information.",
        "",
        "## Fixed arms on the same spectra",
        "",
        "Each arm is one reconstruction for all series, on the spectra that all DICOM and scanner",
        "arms have. This is the figure to compare another method with.",
        "",
        "| Arm | Variant | Series | Spectra | Mean over series | Mean over spectra |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for row in read("arm_comparison_common_spectra.csv"):
        lines.append(
            f"| `{row['arm_id']}` | {row['variant']} | {row['n_series']} | {row['n_spectra']} | "
            f"{row['series_mean_mae']} | {row['spectrum_mean_mae']} |"
        )

    lines += [
        "",
        "## Best arm per series (best case)",
        "",
        "The arm of lowest error in each series, among those with all its spectra. It is chosen on",
        "the spectra it is scored on, so the mean is a best case. With leave-one-out, the arm for",
        "each spectrum is chosen on the others of its series.",
        "",
        "| Variant | Series | Best case: mean (median) | Leave-one-out: mean (median) | Chosen sources |",
        "| --- | ---: | ---: | ---: | --- |",
    ]
    for row in read("selected_result_summary.csv"):
        lines.append(
            f"| {row['variant']} | {row['n_series']} | {row['mean_mae']} ({row['median_mae']}) | "
            f"{row['leave_one_out_mean_mae']} ({row['leave_one_out_median_mae']}) | {row['source_win_counts']} |"
        )

    lines += [
        "",
        "## Per-metabolite nMAE across series (reference arms)",
        "",
        "Pooled over all spectra (mean +/- std, 95% CI) and as the mean/std of per-series nMAE.",
        "",
        "| Arm | Variant | Metabolite | Pooled nMAE +/- std | 95% CI | Series mean +/- std | n |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: |",
    ]
    across = read("metabolite_mae_across_series.csv")
    for arm in ("dicom-none", "scanner-none", "archived-raw"):
        for row in across:
            if row["arm_id"] != arm:
                continue
            lines.append(
                f"| `{row['arm_id']}` | {row['variant']} | {row['metabolite']} | "
                f"{row['pooled_mae']} +/- {row['pooled_std']} | "
                f"[{row['pooled_ci95_lo']}, {row['pooled_ci95_hi']}] | "
                f"{row['series_mean_mae']} +/- {row['series_std_mae']} | {row['n_spectra']} |"
            )
    path = output_dir / "mae_summary.md"
    path.write_text("\n".join(lines) + "\n")
    return path


def _error_by_spectrum(
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> dict[tuple[str, str], dict[str, dict[str, float]]]:
    """Error of each spectrum: (series, variant) -> arm -> index -> nMAE."""
    errors: dict[tuple[str, str], dict[str, dict[str, float]]] = defaultdict(lambda: defaultdict(dict))
    for row in spectrum_rows:
        value = row.get("spectrum_overall_nmae")
        if value in ("", None) or math.isnan(float(value)):
            continue
        key = (str(row["series"]), str(row["variant"]))
        errors[key][str(row["arm_id"])][str(row["index"])] = float(value)
    return errors


def select_arms(
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> list[dict[str, str | float | int]]:
    """Per (series, variant), the arm of lowest error and what that choice is worth.

    Only arms with the most spectra of the series are compared, so that an arm cannot win by
    leaving out spectra. ``mae`` is the error of the chosen arm on the spectra it was chosen on,
    a best case. ``leave_one_out_mae`` chooses the arm for each spectrum on the others of the
    series, which is what a user of the selection can expect.
    """
    rows: list[dict[str, str | float | int]] = []
    for (series, variant), arms in sorted(_error_by_spectrum(spectrum_rows).items()):
        most = max(len(values) for values in arms.values())
        spectra = set.union(*(set(values) for values in arms.values() if len(values) == most))
        full = {arm: values for arm, values in sorted(arms.items()) if set(values) == spectra}
        if not full:
            full = {arm: values for arm, values in sorted(arms.items()) if len(values) == most}
            spectra = set.intersection(*(set(values) for values in full.values()))
        best = min(full, key=lambda arm: mean(list(full[arm].values())))
        held_out = [
            full[min(full, key=lambda arm: mean([v for i, v in full[arm].items() if i != left]))][left]
            for left in sorted(spectra)
        ] if most > 1 and spectra else []
        rows.append({
            "series": series,
            "variant": variant,
            "selected_arm": best,
            "mae": mean(list(full[best].values())),
            "leave_one_out_mae": mean(held_out) if held_out else math.nan,
            "matched_spectra": most,
            "arms_compared": len(full),
            "arms_with_fewer_spectra": len(arms) - len(full),
        })
    return rows


def _export_selected_result(
    output_dir: Path,
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> tuple[Path, Path]:
    """The best arm per series, as a best case and with leave-one-out choice."""
    source = {
        str(row["arm_id"]): (str(row["input_source"]), str(row["preprocess_profile"])) for row in spectrum_rows
    }
    selected = select_arms(spectrum_rows)
    by_series_path = output_dir / "selected_result_by_series.csv"
    with by_series_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "series", "variant", "selected_source", "selected_arm", "selected_preprocess", "mae",
            "leave_one_out_mae", "matched_spectra", "arms_compared", "arms_with_fewer_spectra",
        ])
        writer.writeheader()
        for row in selected:
            arm_source, profile = source[str(row["selected_arm"])]
            writer.writerow({
                **row,
                "selected_source": arm_source,
                "selected_preprocess": profile,
                "mae": round(float(row["mae"]), 4),
                "leave_one_out_mae": round(float(row["leave_one_out_mae"]), 4),
            })

    summary_path = output_dir / "selected_result_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "variant", "n_series", "mean_mae", "median_mae",
            "leave_one_out_mean_mae", "leave_one_out_median_mae", "source_win_counts",
        ])
        writer.writeheader()
        for variant in sorted({str(row["variant"]) for row in selected}):
            rows = [row for row in selected if row["variant"] == variant]
            best = [float(row["mae"]) for row in rows]
            held_out = [float(row["leave_one_out_mae"]) for row in rows if not math.isnan(float(row["leave_one_out_mae"]))]
            counts: dict[str, int] = defaultdict(int)
            for row in rows:
                counts[source[str(row["selected_arm"])][0]] += 1
            writer.writerow({
                "variant": variant,
                "n_series": len(rows),
                "mean_mae": round(mean(best), 4),
                "median_mae": round(median(best), 4),
                "leave_one_out_mean_mae": round(mean(held_out), 4) if held_out else "",
                "leave_one_out_median_mae": round(median(held_out), 4) if held_out else "",
                "source_win_counts": ";".join(f"{k}:{v}" for k, v in sorted(counts.items())),
            })
    return by_series_path, summary_path


def _export_common_spectra(
    output_dir: Path,
    spectrum_rows: list[dict[str, str | float | int | bool]],
) -> Path:
    """Every fixed arm on the spectra that all DICOM and scanner arms have.

    ``series_mean_mae`` weighs the series equally, ``spectrum_mean_mae`` the spectra. An archived
    arm is listed on the part of those spectra that it has.
    """
    errors = _error_by_spectrum(spectrum_rows)
    source = {str(row["arm_id"]): str(row["input_source"]) for row in spectrum_rows}
    required = [arm for arm in source if source[arm] in ("dicom", "scanner_dat")] or list(source)
    path = output_dir / "arm_comparison_common_spectra.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "arm_id", "input_source", "variant", "n_series", "n_spectra", "series_mean_mae", "spectrum_mean_mae",
        ])
        writer.writeheader()
        for variant in sorted({key[1] for key in errors}):
            common = {
                series: set.intersection(*(set(arms.get(arm, {})) for arm in required))
                for (series, current), arms in errors.items() if current == variant
            }
            for arm in sorted(source):
                by_series = {
                    series: [errors[(series, variant)][arm][i] for i in sorted(spectra) if i in errors[(series, variant)].get(arm, {})]
                    for series, spectra in common.items()
                }
                by_series = {series: values for series, values in by_series.items() if values}
                if not by_series:
                    continue
                writer.writerow({
                    "arm_id": arm,
                    "input_source": source[arm],
                    "variant": variant,
                    "n_series": len(by_series),
                    "n_spectra": sum(len(values) for values in by_series.values()),
                    "series_mean_mae": round(mean([mean(values) for values in by_series.values()]), 4),
                    "spectrum_mean_mae": round(mean([v for values in by_series.values() for v in values]), 4),
                })
    return path


def _export_per_metabolite_metrics(
    run_root: Path,
    output_dir: Path,
    selected_arms: list[BenchmarkArm],
    run_id: str,
) -> tuple[Path, Path]:
    """Per-metabolite quality for ALL metabolites, per series and aggregated across series.

    Emits, for every arm x series x variant x metabolite: measured fraction, per-series
    Pearson r vs ground truth (where the metabolite varies), and reference-ratio error.
    The across-series file aggregates per arm x variant x metabolite. This is the
    all-metabolite companion to the (per-spectrum) `metabolite_mae_by_series.csv`.
    """
    per_series_rows: list[dict[str, str | float | int]] = []
    for arm in selected_arms:
        long_csv = arm_output_dir(run_root, arm) / "lcmodel_quantification_long.csv"
        if not long_csv.is_file():
            continue
        for row in per_metabolite_metrics_from_long(long_csv):
            per_series_rows.append({
                "run_id": run_id,
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                **row,
            })

    per_series_path = output_dir / "per_metabolite_metrics.csv"
    per_series_fields = [
        "run_id", "arm_id", "input_source", "preprocess_profile", "series", "variant",
        "metabolite", "n_truth", "measured", "measured_fraction", "truth_varies",
        "pearson_r", "reference_ratio_mae",
    ]
    with per_series_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=per_series_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(per_series_rows)

    aggregates: dict[tuple[str, str, str], dict[str, object]] = defaultdict(
        lambda: {"r": [], "mf": [], "rr": [], "n": 0, "row": None}
    )
    for row in per_series_rows:
        key = (str(row["arm_id"]), str(row["variant"]), str(row["metabolite"]))
        agg = aggregates[key]
        agg["row"] = row
        r = row.get("pearson_r")
        if row.get("truth_varies") and isinstance(r, (int, float)) and r == r:
            agg["r"].append(float(r))
        mf = row.get("measured_fraction")
        if isinstance(mf, (int, float)) and mf == mf:
            agg["mf"].append(float(mf))
        rr = row.get("reference_ratio_mae")
        if isinstance(rr, (int, float)) and rr == rr:
            agg["rr"].append(float(rr))
        agg["n"] += int(row.get("n_truth") or 0)

    across_rows: list[dict[str, str | float | int]] = []
    for (arm_id, variant, metab), agg in sorted(aggregates.items()):
        # Skip metabolites this arm never measured and has no truth for (e.g. gel-only
        # mI/Tau on the archive/titration arm): they aggregate to an all-empty row and
        # would otherwise make this file inconsistent with metabolite_mae_across_series,
        # which omits metabolites with no matched truth.
        if not (agg["r"] or agg["mf"] or agg["rr"] or agg["n"]):
            continue
        base = agg["row"]
        across_rows.append({
            "run_id": run_id,
            "arm_id": arm_id,
            "input_source": base["input_source"],
            "preprocess_profile": base["preprocess_profile"],
            "variant": variant,
            "metabolite": metab,
            "n_series_varying": len(agg["r"]),
            "median_pearson_r": median(agg["r"]) if agg["r"] else "",
            "mean_measured_fraction": mean(agg["mf"]) if agg["mf"] else "",
            "mean_reference_ratio_mae": mean(agg["rr"]) if agg["rr"] else "",
            "total_spectra": agg["n"],
        })
    across_path = output_dir / "per_metabolite_across_series.csv"
    across_fields = [
        "run_id", "arm_id", "input_source", "preprocess_profile", "variant", "metabolite",
        "n_series_varying", "median_pearson_r", "mean_measured_fraction",
        "mean_reference_ratio_mae", "total_spectra",
    ]
    with across_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=across_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(across_rows)
    return per_series_path, across_path


def _export_raw_fidelity(run_root: Path, output_dir: Path) -> Path | None:
    source_dir = run_root / "archive-raw-fidelity"
    source_summary = source_dir / "archive_raw_fidelity_summary.csv"
    if not source_summary.is_file():
        return None
    output_summary = output_dir / "archive_raw_fidelity_summary.csv"
    output_summary.write_text(source_summary.read_text())
    source_by_series = source_dir / "archive_raw_fidelity_by_series.csv"
    if source_by_series.is_file():
        (output_dir / "archive_raw_fidelity_by_series.csv").write_text(source_by_series.read_text())
    return output_summary


def _export_pairwise_raw(run_root: Path, output_dir: Path) -> Path | None:
    source_dir = run_root / "pairwise-raw-matrix"
    source_summary = source_dir / "pairwise_raw_summary.csv"
    if not source_summary.is_file():
        return None
    output_summary = output_dir / "pairwise_raw_summary.csv"
    output_summary.write_text(source_summary.read_text())
    source_detail = source_dir / "pairwise_raw_comparison.csv"
    if source_detail.is_file():
        detail_text = source_detail.read_text()
        # Publishers already write portable paths; still strip absolute leftovers.
        root_pref = str(Path(__file__).resolve().parents[1]) + "/"
        detail_text = detail_text.replace(root_pref, "")
        (output_dir / "pairwise_raw_comparison.csv").write_text(detail_text)
    return output_summary


def _export_ground_truth(run_root: Path, output_dir: Path) -> dict[str, str]:
    source_dir = run_root / "ground-truth-comparison"
    mapping = {
        "summary_csv": "ground_truth_comparison_summary.csv",
        "summary_md": "ground_truth_comparison_summary.md",
        "detail_csv": "ground_truth_comparison_detail.csv",
    }
    paths: dict[str, str] = {}
    for key, name in mapping.items():
        source = source_dir / name
        if source.is_file():
            destination = output_dir / name
            destination.write_text(source.read_text())
            paths[key] = str(destination)
    return paths


def _overall_concentration_rows(
    run_id: str,
    summary_rows: list[dict[str, str | float | int]],
) -> list[dict[str, str | float | int]]:
    totals: dict[tuple[str, str, str, str, str], tuple[float, int]] = {}
    for row in summary_rows:
        if row.get("aggregation") != "series":
            continue
        key = (
            str(row["arm_id"]),
            str(row["input_source"]),
            str(row["preprocess_profile"]),
            str(row["variant"]),
        )
        weight = int(row["matched_spectra"])
        weighted = float(row["mae"]) * weight
        prev_sum, prev_count = totals.get(key, (0.0, 0))
        totals[key] = (prev_sum + weighted, prev_count + weight)
    rows: list[dict[str, str | float | int]] = []
    for (arm_id, input_source, preprocess_profile, variant), (total, count) in sorted(totals.items()):
        if count <= 0:
            continue
        rows.append({
            "run_id": run_id,
            "arm_id": arm_id,
            "input_source": input_source,
            "preprocess_profile": preprocess_profile,
            "variant": variant,
            "concentration_overall_mae": total / count,
            "concentration_matched_spectra": count,
        })
    return rows


def _write_reconstruction_selection_summary(
    output_dir: Path,
    summary_rows: list[dict[str, str | float | int]],
    raw_fidelity_path: Path | None,
    pairwise_summary_path: Path | None = None,
) -> Path:
    run_id = ""
    for row in summary_rows:
        if row.get("run_id"):
            run_id = str(row["run_id"])
            break
    concentration_rows = _overall_concentration_rows(run_id, summary_rows)
    raw_rows: dict[tuple[str, str], dict[str, str]] = {}
    if raw_fidelity_path is not None and raw_fidelity_path.is_file():
        with raw_fidelity_path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                raw_rows[(row["arm_id"], row["variant"])] = row
    pairwise_rows = load_pairwise_summary(pairwise_summary_path) if pairwise_summary_path is not None else {}

    selection_rows: list[dict[str, str | float | int]] = []
    for row in concentration_rows:
        key = (str(row["arm_id"]), str(row["variant"]))
        raw = raw_rows.get(key, {})
        selection_rows.append({
            **row,
            "archive_raw_matched_spectra": raw.get("matched", ""),
            "archive_raw_mean_complex_correlation": raw.get("mean_complex_correlation", ""),
            "archive_raw_mean_relative_residual_after_scale": raw.get("mean_relative_residual_after_scale", ""),
            "archive_raw_mean_norm_ratio_generated_over_archive": raw.get("mean_norm_ratio_generated_over_archive", ""),
            "comparison_grid_mean_complex_correlation": raw.get("mean_comparison_complex_correlation", ""),
            "comparison_grid_mean_relative_residual_after_scale": raw.get("mean_comparison_relative_residual_after_scale", ""),
            "vs_dicom_none_grid_mean_complex_correlation": _reference_pairwise_metric(
                pairwise_rows,
                str(row["arm_id"]),
                "dicom-none",
                str(row["variant"]),
                "mean_comparison_complex_correlation",
            ),
            "vs_dicom_none_grid_mean_relative_residual_after_scale": _reference_pairwise_metric(
                pairwise_rows,
                str(row["arm_id"]),
                "dicom-none",
                str(row["variant"]),
                "mean_comparison_relative_residual_after_scale",
            ),
            "vs_scanner_none_grid_mean_complex_correlation": _reference_pairwise_metric(
                pairwise_rows,
                str(row["arm_id"]),
                "scanner-none",
                str(row["variant"]),
                "mean_comparison_complex_correlation",
            ),
            "vs_scanner_none_grid_mean_relative_residual_after_scale": _reference_pairwise_metric(
                pairwise_rows,
                str(row["arm_id"]),
                "scanner-none",
                str(row["variant"]),
                "mean_comparison_relative_residual_after_scale",
            ),
        })

    def concentration_key(row: dict[str, str | float | int]) -> float:
        return float(row["concentration_overall_mae"])

    def raw_key(row: dict[str, str | float | int]) -> float:
        value = row.get("archive_raw_mean_relative_residual_after_scale", "")
        try:
            return float(value)
        except (TypeError, ValueError):
            return math.inf

    for variant in sorted({str(row["variant"]) for row in selection_rows}):
        variant_rows = [row for row in selection_rows if str(row["variant"]) == variant]
        for rank, row in enumerate(sorted(variant_rows, key=concentration_key), start=1):
            row["concentration_rank"] = rank
        for rank, row in enumerate(sorted(variant_rows, key=raw_key), start=1):
            row["archive_raw_fidelity_rank"] = rank if raw_key(row) != math.inf else ""

    fields = [
        "run_id",
        "arm_id",
        "input_source",
        "preprocess_profile",
        "variant",
        "concentration_rank",
        "concentration_overall_mae",
        "concentration_matched_spectra",
        "archive_raw_fidelity_rank",
        "archive_raw_matched_spectra",
        "archive_raw_mean_complex_correlation",
        "archive_raw_mean_relative_residual_after_scale",
        "archive_raw_mean_norm_ratio_generated_over_archive",
        "comparison_grid_mean_complex_correlation",
        "comparison_grid_mean_relative_residual_after_scale",
        "vs_dicom_none_grid_mean_complex_correlation",
        "vs_dicom_none_grid_mean_relative_residual_after_scale",
        "vs_scanner_none_grid_mean_complex_correlation",
        "vs_scanner_none_grid_mean_relative_residual_after_scale",
    ]
    path = output_dir / "reconstruction_selection_summary.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(selection_rows, key=lambda item: (str(item["variant"]), concentration_key(item))))
    return path


def _write_quant_selection_by_series(
    output_dir: Path,
    summary_rows: list[dict[str, str | float | int]],
    raw_fidelity_path: Path | None,
    benchmark_root: Path,
) -> Path | None:
    from .inventory import load_benchmark_series_config
    from .quant_selection import select_quant_winners, write_quant_selection_csvs

    detail_rows, _ = select_quant_winners(summary_rows)
    if not detail_rows:
        return None

    series_families: dict[str, str] = {}
    if benchmark_root.is_dir():
        for series_id, info in load_benchmark_series_config(benchmark_root, validate=False).ready.items():
            series_families[series_id] = info.sequence_family

    raw_by_key: dict[tuple[str, str, str, str], dict[str, str]] = {}
    by_series_path = output_dir / "archive_raw_fidelity_by_series.csv"
    if by_series_path.is_file():
        with by_series_path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                key = (
                    str(row.get("series", "")),
                    str(row.get("variant", "")),
                    str(row.get("arm_id", "")),
                    str(row.get("preprocess_profile", "")),
                )
                raw_by_key[key] = row

    enriched: list[dict[str, str | float | int | bool]] = []
    for row in detail_rows:
        series = str(row["series"])
        raw = raw_by_key.get((
            series,
            str(row["variant"]),
            str(row["arm_id"]),
            str(row["preprocess_profile"]),
        ), {})
        enriched.append({
            **row,
            "sequence_family": series_families.get(series, ""),
            "archive_mean_complex_correlation": raw.get("mean_complex_correlation", ""),
            "archive_mean_relative_residual_after_scale": raw.get("mean_relative_residual_after_scale", ""),
        })

    detail_path, _ = write_quant_selection_csvs(enriched, output_dir)
    return detail_path


def _reference_pairwise_metric(
    rows: dict[tuple[str, str, str], dict[str, str]],
    arm_id: str,
    reference_arm_id: str,
    variant: str,
    metric: str,
) -> str:
    if arm_id == reference_arm_id:
        return ""
    value = pairwise_metric(rows, arm_id, reference_arm_id, variant, metric)
    return "" if math.isnan(value) else str(value)


def _prediction_rows(long_csv: Path, arm: BenchmarkArm) -> list[dict[str, str | float | int]]:
    rows: list[dict[str, str | float | int]] = []
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row["metabolite"])
            if metab not in ALL_METABOLITES:
                continue
            try:
                index = int(row["index"])
            except (TypeError, ValueError):
                continue
            rows.append({
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                "series": row["series"],
                "index": index,
                "id": row.get("id", ""),
                "sample": row.get("id", ""),
                "variant": row["variant"],
                "metabolite": metab,
                "lcmodel_concentration": parse_float(row["lcmodel_concentration"]),
                "sd_percent": parse_float(row.get("sd_percent", "")),
                "control_profile": row.get("control_profile", ""),
            })
    return rows


def _archive_prediction_rows(long_csv: Path, arm: BenchmarkArm, benchmark_root: Path) -> list[dict[str, str | float | int]]:
    rows: list[dict[str, str | float | int]] = []
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row["metabolite"])
            if metab not in ALL_METABOLITES:
                continue
            row_id = str(row.get("id") or row.get("benchmark_label") or "")
            parts = row_id.split("-")
            if len(parts) < 2:
                continue
            series = parts[0]
            benchmark_series = benchmark_series_for_archive_id(benchmark_root, series)
            try:
                index = int(parts[1]) - 1
            except ValueError:
                continue
            truth = ground_truth_for_archive_row(benchmark_root, row_id)
            gt = truth.get(metab)
            rows.append({
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                "series": benchmark_series,
                "index": index,
                "variant": row["variant"],
                "metabolite": metab,
                "lcmodel_concentration": parse_float(row["lcmodel_concentration"]),
                "sd_percent": parse_float(row.get("sd_percent", "")),
                "control_profile": row.get("control_profile", ""),
                "archive_row": row_id,
                "ground_truth": gt if gt is not None else "",
            })
    return rows


def compare_ground_truth_matrix(
    benchmark_root: Path,
    run_root: Path,
    output_dir: Path,
    arms: list[BenchmarkArm] | None = None,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    detail_rows = build_detail_rows(benchmark_root, run_root, arms)

    summary_rows: list[dict[str, str | float | int]] = []
    grouped: dict[tuple[str, str, str, str], list[dict[str, str | float | int]]] = {}
    for row in detail_rows:
        key = (str(row["arm_id"]), str(row["input_source"]), str(row["preprocess_profile"]), str(row["variant"]))
        grouped.setdefault(key, []).append(row)

    for (arm_id, input_source, preprocess_profile, variant), rows in sorted(grouped.items()):
        by_spectrum: dict[tuple[str, int], dict[str, float]] = {}
        truth_by_spectrum: dict[tuple[str, int], dict[str, float]] = {}
        for row in rows:
            spectrum_key = (str(row["series"]), int(row["index"]))
            by_spectrum.setdefault(spectrum_key, {})[str(row["metabolite"])] = float(row["lcmodel_concentration"])
            gt = row.get("ground_truth")
            if gt in ("", None):
                continue
            try:
                gt_value = float(gt)
            except (TypeError, ValueError):
                continue
            if math.isnan(gt_value):
                continue
            truth_by_spectrum.setdefault(spectrum_key, {})[str(row["metabolite"])] = gt_value
        errors = [
            normalised_abs_errors(by_spectrum[key], complete_metabolite_dict(truth_by_spectrum[key]))
            for key in sorted(by_spectrum)
            if key in truth_by_spectrum and any(truth_by_spectrum[key].values())
        ]
        for metab in METABOLITES:
            values = [error[metab] for error in errors]
            summary_rows.append({
                "arm_id": arm_id,
                "input_source": input_source,
                "preprocess_profile": preprocess_profile,
                "variant": variant,
                "metabolite": metab,
                "matched_spectra": len(values),
                "mean_max_normalised_abs_error": mean(values),
                "max_max_normalised_abs_error": max(values) if values else math.nan,
            })
        overall = [mean([error[metab] for metab in METABOLITES]) for error in errors]
        summary_rows.append({
            "arm_id": arm_id,
            "input_source": input_source,
            "preprocess_profile": preprocess_profile,
            "variant": variant,
            "metabolite": "overall",
            "matched_spectra": len(overall),
            "mean_max_normalised_abs_error": mean(overall),
            "max_max_normalised_abs_error": max(overall) if overall else math.nan,
        })

    detail_path = output_dir / "ground_truth_comparison_detail.csv"
    summary_path = output_dir / "ground_truth_comparison_summary.csv"
    detail_fields = [
        "arm_id",
        "input_source",
        "preprocess_profile",
        "series",
        "index",
        "variant",
        "metabolite",
        "lcmodel_concentration",
        "ground_truth",
        "sd_percent",
        "control_profile",
        "archive_row",
    ]
    summary_fields = [
        "arm_id",
        "input_source",
        "preprocess_profile",
        "variant",
        "metabolite",
        "matched_spectra",
        "mean_max_normalised_abs_error",
        "max_max_normalised_abs_error",
    ]
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=detail_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(detail_rows)
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields)
        writer.writeheader()
        writer.writerows(summary_rows)
    _write_summary_markdown(output_dir / "ground_truth_comparison_summary.md", summary_rows)
    return output_dir


def _write_summary_markdown(path: Path, summary_rows: list[dict[str, str | float | int]]) -> None:
    overall = [
        row for row in summary_rows
        if row["metabolite"] == "overall"
    ]
    lines = [
        "# LCModel ground-truth comparison matrix",
        "",
        "Errors are max-normalised mean absolute errors against benchmark `info.json` `concentrations`.",
        "",
        "| Arm | Source | Preprocess | Variant | Matched | Overall error | OFF GABA | DIFF GABA |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: |",
    ]
    gaba_by_arm: dict[tuple[str, str], float] = {}
    for row in summary_rows:
        if row["metabolite"] == "GABA":
            gaba_by_arm[(str(row["arm_id"]), str(row["variant"]))] = float(row["mean_max_normalised_abs_error"])
    for row in sorted(overall, key=lambda item: float(item["mean_max_normalised_abs_error"])):
        arm_id = str(row["arm_id"])
        lines.append(
            "| `{arm}` | `{source}` | `{pre}` | {variant} | {matched} | {overall:.4f} | {off_gaba} | {diff_gaba} |".format(
                arm=arm_id,
                source=row["input_source"],
                pre=row["preprocess_profile"],
                variant=row["variant"],
                matched=row["matched_spectra"],
                overall=float(row["mean_max_normalised_abs_error"]),
                off_gaba=f"{gaba_by_arm.get((arm_id, 'off'), math.nan):.4f}",
                diff_gaba=f"{gaba_by_arm.get((arm_id, 'diff'), math.nan):.4f}",
            )
        )
    path.write_text("\n".join(lines) + "\n")
