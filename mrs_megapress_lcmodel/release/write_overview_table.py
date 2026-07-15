#!/usr/bin/env python3
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


SOURCE_LABELS = {
    "archive": "archive RAW",
    "dicom": "scanner export",
    "scanner_dat": "scanner .dat reconstruction",
}

OVERVIEW_COLUMNS = (
    "run_id",
    "variant",
    "arm_id",
    "input_source",
    "source_label",
    "preprocess_profile",
    "concentration_rank",
    "concentration_overall_mae",
    "concentration_matched_spectra",
    "archive_raw_fidelity_rank",
    "archive_raw_matched_spectra",
    "archive_raw_mean_relative_residual_after_scale",
    "archive_raw_mean_complex_correlation",
    "comparison_grid_mean_relative_residual_after_scale",
    "comparison_grid_mean_complex_correlation",
    "vs_dicom_none_grid_mean_relative_residual_after_scale",
    "vs_dicom_none_grid_mean_complex_correlation",
    "vs_scanner_none_grid_mean_relative_residual_after_scale",
    "vs_scanner_none_grid_mean_complex_correlation",
)


def _load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _float_or_none(value: str | None) -> float | None:
    if value in (None, ""):
        return None
    return float(value)


def _format_metric(value: str | None, digits: int = 4) -> str:
    parsed = _float_or_none(value)
    if parsed is None:
        return ""
    return f"{parsed:.{digits}f}"


def _format_int(value: str | None) -> str:
    if value in (None, ""):
        return ""
    return str(int(float(value)))


def overview_rows(selection_rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for row in selection_rows:
        input_source = row.get("input_source", "")
        overview = {
            column: row.get(column, "")
            for column in OVERVIEW_COLUMNS
            if column != "source_label"
        }
        overview["source_label"] = SOURCE_LABELS.get(input_source, input_source)
        rows.append(overview)
    return sorted(
        rows,
        key=lambda item: (
            item["variant"],
            int(float(item["concentration_rank"] or 999999)),
            item["arm_id"],
        ),
    )


def write_csv(rows: list[dict[str, str]], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OVERVIEW_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def _best_by(rows: list[dict[str, str]], variant: str, metric: str, reverse: bool = False) -> dict[str, str] | None:
    candidates = [
        row for row in rows
        if row["variant"] == variant and _float_or_none(row.get(metric)) is not None
    ]
    if not candidates:
        return None
    return sorted(candidates, key=lambda row: _float_or_none(row[metric]) or 0.0, reverse=reverse)[0]


def _markdown_table(rows: list[dict[str, str]], variant: str) -> list[str]:
    lines = [
        f"## {variant.upper()} Overview",
        "",
        "| Rank | Arm | Source | Preprocess | Conc. MAE | Conc. n | RAW rank | RAW resid. | RAW corr. | Grid resid. | Grid corr. | RAW n |",
        "| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in [item for item in rows if item["variant"] == variant]:
        lines.append(
            "| "
            f"{_format_int(row['concentration_rank'])} | "
            f"`{row['arm_id']}` | "
            f"{row['source_label']} | "
            f"`{row['preprocess_profile']}` | "
            f"{_format_metric(row['concentration_overall_mae'])} | "
            f"{_format_int(row['concentration_matched_spectra'])} | "
            f"{_format_int(row['archive_raw_fidelity_rank'])} | "
            f"{_format_metric(row['archive_raw_mean_relative_residual_after_scale'])} | "
            f"{_format_metric(row['archive_raw_mean_complex_correlation'])} | "
            f"{_format_metric(row['comparison_grid_mean_relative_residual_after_scale'])} | "
            f"{_format_metric(row['comparison_grid_mean_complex_correlation'])} | "
            f"{_format_int(row['archive_raw_matched_spectra'])} |"
        )
    lines.append("")
    lines.extend([
        "| Arm | vs DICOM resid. | vs DICOM corr. | vs scanner-none resid. | vs scanner-none corr. |",
        "| --- | ---: | ---: | ---: | ---: |",
    ])
    for row in [item for item in rows if item["variant"] == variant]:
        lines.append(
            "| "
            f"`{row['arm_id']}` | "
            f"{_format_metric(row.get('vs_dicom_none_grid_mean_relative_residual_after_scale'))} | "
            f"{_format_metric(row.get('vs_dicom_none_grid_mean_complex_correlation'))} | "
            f"{_format_metric(row.get('vs_scanner_none_grid_mean_relative_residual_after_scale'))} | "
            f"{_format_metric(row.get('vs_scanner_none_grid_mean_complex_correlation'))} |"
        )
    lines.append("")
    return lines


def _source_summary(rows: list[dict[str, str]]) -> list[str]:
    by_source_variant: dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in rows:
        mae = _float_or_none(row.get("concentration_overall_mae"))
        if mae is None:
            continue
        by_source_variant[(row["variant"], row["source_label"])].append(mae)

    lines = [
        "## Source Summary",
        "",
        "| Variant | Source | Best concentration MAE | Worst concentration MAE | Arms |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for variant, source in sorted(by_source_variant):
        values = by_source_variant[(variant, source)]
        lines.append(
            f"| {variant} | {source} | {min(values):.4f} | {max(values):.4f} | {len(values)} |"
        )
    lines.append("")
    return lines


def _findings(rows: list[dict[str, str]]) -> list[str]:
    lines = ["## Key Conclusions", ""]
    for variant in ("off", "diff"):
        best_conc = _best_by(rows, variant, "concentration_overall_mae")
        best_raw = _best_by(rows, variant, "archive_raw_mean_relative_residual_after_scale")
        if best_conc:
            lines.append(
                f"- **Best {variant.upper()} concentration:** `{best_conc['arm_id']}` "
                f"(MAE {_format_metric(best_conc['concentration_overall_mae'])}, "
                f"{_format_int(best_conc['concentration_matched_spectra'])} spectra)."
            )
        if best_raw:
            lines.append(
                f"- **Closest {variant.upper()} reconstruction to archive RAW:** `{best_raw['arm_id']}` "
                f"(RAW residual {_format_metric(best_raw['archive_raw_mean_relative_residual_after_scale'])}, "
                f"correlation {_format_metric(best_raw['archive_raw_mean_complex_correlation'])})."
            )
        if best_conc and best_raw and best_conc["arm_id"] != best_raw["arm_id"]:
            lines.append(
                f"- **{variant.upper()} concentration and spectral fidelity select different arms:** "
                f"`{best_conc['arm_id']}` is best against benchmark concentrations, while "
                f"`{best_raw['arm_id']}` is closest to archived RAW."
            )

    scanner_off = [
        row for row in rows
        if row["variant"] == "off" and row["input_source"] == "scanner_dat"
    ]
    scanner_diff = [
        row for row in rows
        if row["variant"] == "diff" and row["input_source"] == "scanner_dat"
    ]
    if scanner_off and scanner_diff:
        best_off = min(scanner_off, key=lambda row: float(row["concentration_overall_mae"]))
        best_diff = min(scanner_diff, key=lambda row: float(row["concentration_overall_mae"]))
        lines.append(
            f"- **Scanner `.dat` remains asymmetric:** best OFF MAE is "
            f"{_format_metric(best_off['concentration_overall_mae'])} "
            f"(`{best_off['arm_id']}`), while best DIFF MAE is "
            f"{_format_metric(best_diff['concentration_overall_mae'])} "
            f"(`{best_diff['arm_id']}`)."
        )
    lines.append("")
    return lines


def write_markdown(run_id: str, rows: list[dict[str, str]], result_dir: Path, docs_dir: Path) -> Path:
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = [
        f"# Benchmark Overview - `{run_id}`",
        "",
        f"Generated {timestamp} from [`results/{run_id}/overview_table.csv`](../results/{run_id}/overview_table.csv).",
        "",
        "This table links three layers for each arm: input source and preprocessing, "
        "spectral reconstruction fidelity against archived LCModel RAW where available, "
        "and concentration performance against benchmark relative concentrations.",
        "The primary input sources are scanner-processed DICOM and Siemens `.dat`; "
        "archived RAW is retained as a historical LCModel replay/reference, not as a primary source.",
        "",
        "Lower concentration MAE and RAW residual are better. Higher complex correlation is better. "
        "The comparison-grid metrics repeat the spectral comparison after max-magnitude normalisation "
        "and interpolation to a shared frequency grid.",
        "",
    ]
    lines.extend(_findings(rows))
    lines.extend(_source_summary(rows))
    for variant in ("off", "diff"):
        lines.extend(_markdown_table(rows, variant))
    lines.extend([
        "## Artifacts",
        "",
        f"- [`overview_table.csv`](../results/{run_id}/overview_table.csv)",
        f"- [`reconstruction_selection_summary.csv`](../results/{run_id}/reconstruction_selection_summary.csv)",
        f"- [`archive_raw_fidelity_summary.csv`](../results/{run_id}/archive_raw_fidelity_summary.csv)",
        f"- [`benchmark_mae_summary.csv`](../results/{run_id}/benchmark_mae_summary.csv)",
        f"- [`pairwise_raw_summary.csv`](../results/{run_id}/pairwise_raw_summary.csv)",
        f"- [`pairwise_raw_comparison.csv`](../results/{run_id}/pairwise_raw_comparison.csv)",
        "",
    ])

    docs_dir.mkdir(parents=True, exist_ok=True)
    output_path = docs_dir / f"overview-{run_id}.md"
    output_path.write_text("\n".join(lines))
    return output_path


def write_overview(run_id: str, result_dir: Path, docs_dir: Path | None = None) -> tuple[Path, Path]:
    result_dir = result_dir.resolve()
    selection_path = result_dir / "reconstruction_selection_summary.csv"
    if not selection_path.is_file():
        raise FileNotFoundError(f"missing selection summary CSV: {selection_path}")
    rows = overview_rows(_load_rows(selection_path))
    csv_path = result_dir / "overview_table.csv"
    write_csv(rows, csv_path)
    md_path = write_markdown(run_id, rows, result_dir, (docs_dir or Path("docs")).resolve())
    return csv_path, md_path


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} RUN_ID RESULT_DIR")
    csv_path, md_path = write_overview(sys.argv[1], Path(sys.argv[2]))
    print(csv_path)
    print(md_path)


if __name__ == "__main__":
    main()
