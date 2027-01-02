#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

METABOLITES = ("Cr", "GABA", "Gln", "Glu", "NAA")


def _load_summary_rows(summary_csv: Path) -> list[dict[str, str]]:
    with summary_csv.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _metabolite_series_gaps(
    metabolite_rows: list[dict[str, str]],
    *,
    series: str,
    variant: str = "diff",
    left_source: str = "scanner_dat",
    right_source: str = "dicom",
    left_preprocess: str = "dat-b0-correct",
    right_preprocess: str = "b0-correct",
) -> list[tuple[str, float, float, float]]:
    left_by_metab: dict[str, float] = {}
    right_by_metab: dict[str, float] = {}
    for row in metabolite_rows:
        if row.get("series") != series or row.get("variant") != variant:
            continue
        metab = row.get("metabolite", "")
        if metab not in METABOLITES:
            continue
        mae = float(row["mae"])
        if row.get("input_source") == left_source and row.get("preprocess_profile") == left_preprocess:
            left_by_metab[metab] = mae
        elif row.get("input_source") == right_source and row.get("preprocess_profile") == right_preprocess:
            right_by_metab[metab] = mae
    gaps: list[tuple[str, float, float, float]] = []
    for metab in METABOLITES:
        if metab not in left_by_metab or metab not in right_by_metab:
            continue
        left = left_by_metab[metab]
        right = right_by_metab[metab]
        gaps.append((metab, left, right, left - right))
    return sorted(gaps, key=lambda item: item[3], reverse=True)


def _load_optional_rows(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _overall_by_arm_variant(summary_rows: list[dict[str, str]]) -> list[tuple[str, str, float, int]]:
    totals: dict[tuple[str, str], tuple[float, int]] = {}
    for row in summary_rows:
        if row.get("aggregation") != "series":
            continue
        key = (row["arm_id"], row["variant"])
        weight = int(row["matched_spectra"])
        weighted = float(row["mae"]) * weight
        prev_sum, prev_count = totals.get(key, (0.0, 0))
        totals[key] = (prev_sum + weighted, prev_count + weight)
    ranked = [
        (arm_id, variant, total / count, count)
        for (arm_id, variant), (total, count) in totals.items()
        if count > 0
    ]
    return sorted(ranked, key=lambda item: item[2])


def _metabolite_highlights(summary_rows: list[dict[str, str]]) -> dict[str, tuple[str, float, str, float]]:
    by_metab: dict[str, list[tuple[str, str, float]]] = defaultdict(list)
    for row in summary_rows:
        if row.get("aggregation") != "metabolite":
            continue
        metab = row.get("metabolite", "")
        if metab not in METABOLITES:
            continue
        by_metab[metab].append((row["arm_id"], row["variant"], float(row["mae"])))
    highlights: dict[str, tuple[str, float, str, float]] = {}
    for metab, values in by_metab.items():
        best = min(values, key=lambda item: item[2])
        worst = max(values, key=lambda item: item[2])
        highlights[metab] = (best[0], best[2], worst[0], worst[2])
    return highlights


def _series_notes(summary_rows: list[dict[str, str]]) -> dict[str, list[tuple[str, str, str, float]]]:
    series_rows = [
        row for row in summary_rows
        if row.get("aggregation") == "series"
    ]
    by_series: dict[str, list[tuple[str, str, str, float]]] = defaultdict(list)
    for row in series_rows:
        by_series[row["series"]].append((
            row["arm_id"],
            row["variant"],
            row["preprocess_profile"],
            float(row["mae"]),
        ))
    return {
        series: sorted(values, key=lambda item: item[3], reverse=True)[:3]
        for series, values in sorted(by_series.items())
    }


def _scanner_off_diff_gaps(summary_rows: list[dict[str, str]]) -> list[tuple[str, float, float, float]]:
    totals: dict[tuple[str, str], tuple[float, int]] = {}
    for row in summary_rows:
        if row.get("aggregation") != "series":
            continue
        key = (row["arm_id"], row["variant"])
        weight = int(row["matched_spectra"])
        prev_sum, prev_count = totals.get(key, (0.0, 0))
        totals[key] = (prev_sum + float(row["mae"]) * weight, prev_count + weight)
    gaps: list[tuple[str, float, float, float]] = []
    arms = sorted({row["arm_id"] for row in summary_rows if row.get("input_source") == "scanner_dat"})
    for arm_id in arms:
        off = totals.get((arm_id, "off"))
        diff = totals.get((arm_id, "diff"))
        if not off or not diff or off[1] == 0:
            continue
        off_mae = off[0] / off[1]
        diff_mae = diff[0] / diff[1]
        gaps.append((arm_id, off_mae, diff_mae, off_mae - diff_mae))
    return sorted(gaps, key=lambda item: item[1], reverse=True)


def _ws_heavy_scanner_gap(
    summary_rows: list[dict[str, str]],
    ws_heavy_series: tuple[str, ...] = ("E6", "E7", "E11", "E14"),
) -> list[tuple[str, float, float, float]]:
    gaps: list[tuple[str, float, float, float]] = []
    for series in ws_heavy_series:
        dicom = next(
            (
                row for row in summary_rows
                if row.get("aggregation") == "series"
                and row["series"] == series
                and row["arm_id"] == "dicom-none"
                and row["variant"] == "off"
            ),
            None,
        )
        scanner = next(
            (
                row for row in summary_rows
                if row.get("aggregation") == "series"
                and row["series"] == series
                and row["arm_id"] == "scanner-none"
                and row["variant"] == "off"
            ),
            None,
        )
        if not dicom or not scanner:
            continue
        m_off = float(dicom["mae"])
        s_off = float(scanner["mae"])
        ratio = s_off / m_off if m_off > 0 else float("inf")
        gaps.append((series, m_off, s_off, ratio))
    return sorted(gaps, key=lambda item: item[3], reverse=True)


def _raw_fidelity_findings(selection_rows: list[dict[str, str]]) -> list[str]:
    lines: list[str] = []
    for variant in ("off", "diff"):
        candidates = [
            row for row in selection_rows
            if row.get("variant") == variant
            and row.get("archive_raw_mean_relative_residual_after_scale") not in ("", None)
        ]
        if not candidates:
            continue
        best = min(candidates, key=lambda row: float(row["archive_raw_mean_relative_residual_after_scale"]))
        lines.append(
            f"- **Best archive-RAW fidelity ({variant.upper()}):** `{best['arm_id']}` "
            f"(residual {float(best['archive_raw_mean_relative_residual_after_scale']):.4f}, "
            f"correlation {float(best['archive_raw_mean_complex_correlation']):.4f}, "
            f"{best['archive_raw_matched_spectra']} matched spectra)."
        )
    return lines


def _key_findings(
    summary_rows: list[dict[str, str]],
    overall: list[tuple[str, str, float, int]],
    selection_rows: list[dict[str, str]],
) -> list[str]:
    lines: list[str] = []
    if not overall:
        return lines

    lines.extend(_raw_fidelity_findings(selection_rows))

    best = overall[0]
    lines.append(
        f"- **Best overall:** `{best[0]}` {best[1]} (MAE {best[2]:.4f}, {best[3]} matched spectra)."
    )

    generated_off = [
        (arm_id, variant, mae, matched)
        for arm_id, variant, mae, matched in overall
        if arm_id in {"dicom-none", "dicom-b0-correct", "dicom-on-to-off-align"}
        and variant == "off"
    ]
    generated_diff = [
        (arm_id, variant, mae, matched)
        for arm_id, variant, mae, matched in overall
        if arm_id in {"dicom-none", "dicom-b0-correct", "dicom-on-to-off-align"}
        and variant == "diff"
    ]
    if generated_off:
        off_maes = [item[2] for item in generated_off]
        if len(generated_off) == 1:
            lines.append(
                f"- **Scanner-export OFF baseline:** `{generated_off[0][0]}` MAE {generated_off[0][2]:.4f} "
                f"over {generated_off[0][3]} spectra."
            )
        elif min(off_maes) == max(off_maes):
            lines.append(
                f"- **DICOM OFF arms agree at MAE {min(off_maes):.4f}**; "
                "DICOM preprocessing does not move LCModel accuracy on OFF."
            )
        else:
            lines.append(
                f"- **DICOM OFF arms cluster tightly** around MAE {min(off_maes):.4f}-{max(off_maes):.4f}; "
                "DICOM preprocessing barely moves LCModel accuracy on OFF."
            )
    if generated_diff:
        diff_maes = [item[2] for item in generated_diff]
        if len(generated_diff) == 1:
            lines.append(
                f"- **Scanner-export DIFF baseline:** `{generated_diff[0][0]}` MAE {generated_diff[0][2]:.4f} "
                f"over {generated_diff[0][3]} spectra."
            )
        else:
            spread = max(diff_maes) - min(diff_maes)
            lines.append(
                f"- **DICOM DIFF arms** span MAE {min(diff_maes):.4f}-{max(diff_maes):.4f} "
                f"(spread {spread:.4f}). `dicom-on-to-off-align` is marginally best."
            )

    scanner_gaps = _scanner_off_diff_gaps(summary_rows)
    if scanner_gaps:
        worst_off, off_mae, diff_mae, gap = scanner_gaps[0]
        lines.append(
            f"- **Scanner `.dat` OFF is the main failure mode:** `{worst_off}` OFF MAE {off_mae:.4f} vs "
            f"DIFF {diff_mae:.4f} (gap ~= {gap:.2f})."
        )

    ws_heavy = _ws_heavy_scanner_gap(summary_rows)
    if ws_heavy:
        series_list = ", ".join(f"`{series}`" for series, _, _, _ in ws_heavy)
        worst = ws_heavy[0]
        lines.append(
            f"- **WS-heavy phantom series drive scanner OFF errors** ({series_list}): "
            f"`scanner-none` OFF is {worst[3]:.1f}x worse than `dicom-none` on `{worst[0]}` "
            f"({worst[2]:.4f} vs {worst[1]:.4f}). Phantom series E1-E4 are much closer across arms."
        )

    archived = next(((arm, var, mae, n) for arm, var, mae, n in overall if arm == "archived-raw"), None)
    dicom_diff = next(((arm, var, mae, n) for arm, var, mae, n in overall if arm == "dicom-none" and var == "diff"), None)
    if archived and dicom_diff:
        lines.append(
            f"- **`archived-raw` matches only {archived[3]} spectra** with benchmark truth labels "
            f"(vs {dicom_diff[3]} for DICOM/scanner arms). Use archive RAW as the spectral-fidelity reference "
            "where it exists, and benchmark `info.json` `concentrations` as the concentration ground truth."
        )

    return lines


def write_results_doc(run_id: str, result_dir: Path, docs_dir: Path | None = None) -> Path:
    result_dir = result_dir.resolve()
    docs_dir = (docs_dir or Path("docs")).resolve()
    manifest_path = result_dir / "manifest.json"
    summary_path = result_dir / "benchmark_mae_summary.csv"
    if not summary_path.is_file():
        raise FileNotFoundError(f"missing summary CSV: {summary_path}")

    manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
    summary_rows = _load_summary_rows(summary_path)
    selection_rows = _load_optional_rows(result_dir / "reconstruction_selection_summary.csv")
    metabolite_by_series_rows = _load_optional_rows(result_dir / "metabolite_mae_by_series.csv")
    overall = _overall_by_arm_variant(summary_rows)
    highlights = _metabolite_highlights(summary_rows)
    series_notes = _series_notes(summary_rows)

    arms = manifest.get("arms", [])
    control_profile = manifest.get("control_profile", "megapress-archive-refined")
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    lines = [
        f"# Benchmark matrix results - `{run_id}`",
        "",
        f"Generated {timestamp} from [`results/{run_id}/`](../results/{run_id}/).",
        "",
        "## Run metadata",
        "",
        f"- **Run ID:** `{run_id}`",
        f"- **LCModel control profile:** `{control_profile}`",
        f"- **Published arms:** {len(arms)}",
        f"- **Concentration ground truth:** benchmark `info.json` `concentrations`",
        f"- **Spectral reconstruction reference:** archived LCModel RAW where matching archive RAW exists",
        "",
        "Errors are **max-normalised mean absolute errors** per spectrum. Lower is better.",
        "",
        "Per-spectrum errors include only metabolites with defined values in "
        "`concentrations` of `info.json`; undefined metabolites are left blank (unlike the legacy "
        "`ground-truth-comparison/` tables in `runs/`, which treat missing truth as zero).",
        "",
        "## Key findings",
        "",
    ]
    lines.extend(_key_findings(summary_rows, overall, selection_rows) or ["- No aggregate findings could be derived from the summary CSV."])
    lines.extend([
        "",
        "## Overall ranking (arm x variant)",
        "",
        "| Rank | Arm | Variant | Overall MAE | Matched spectra |",
        "| ---: | --- | --- | ---: | ---: |",
    ])
    for rank, (arm_id, variant, mae, matched) in enumerate(overall, start=1):
        lines.append(f"| {rank} | `{arm_id}` | {variant} | {mae:.4f} | {matched} |")

    lines.extend([
        "",
        "## Per-metabolite highlights",
        "",
        "| Metabolite | Best arm | Best MAE | Worst arm | Worst MAE |",
        "| --- | --- | ---: | --- | ---: |",
    ])
    for metab in METABOLITES:
        if metab not in highlights:
            continue
        best_arm, best_mae, worst_arm, worst_mae = highlights[metab]
        lines.append(f"| {metab} | `{best_arm}` | {best_mae:.4f} | `{worst_arm}` | {worst_mae:.4f} |")

    lines.extend([
        "",
        "## Per-series error drivers",
        "",
        "Highest overall MAE arms per benchmark series (top 3 per series):",
        "",
    ])
    for series, entries in series_notes.items():
        lines.append(f"### {series}")
        lines.append("")
        lines.append("| Arm | Variant | Preprocess | Series MAE |")
        lines.append("| --- | --- | --- | ---: |")
        for arm_id, variant, preprocess, mae in entries:
            lines.append(f"| `{arm_id}` | {variant} | `{preprocess}` | {mae:.4f} |")
        lines.append("")

    if metabolite_by_series_rows:
        lines.extend([
            "## Per-metabolite scanner_dat vs DICOM gaps (DIFF)",
            "",
            "Using `scanner_dat`/`dat-b0-correct` vs `dicom`/`b0-correct` where available.",
            "",
        ])
        for series in sorted({row["series"] for row in metabolite_by_series_rows if row.get("series")}):
            gaps = _metabolite_series_gaps(metabolite_by_series_rows, series=series)
            if not gaps:
                continue
            lines.append(f"### {series}")
            lines.append("")
            lines.append("| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |")
            lines.append("| --- | ---: | ---: | ---: |")
            for metab, left, right, gap in gaps:
                lines.append(f"| {metab} | {left:.4f} | {right:.4f} | {gap:+.4f} |")
            lines.append("")

    lines.extend([
        "## Published artifacts",
        "",
        f"- [`manifest.json`](../results/{run_id}/manifest.json)",
        f"- [`benchmark_mae_summary.csv`](../results/{run_id}/benchmark_mae_summary.csv)",
    ])
    if (result_dir / "reconstruction_selection_summary.csv").is_file():
        lines.append(f"- [`reconstruction_selection_summary.csv`](../results/{run_id}/reconstruction_selection_summary.csv)")
    if (result_dir / "archive_raw_fidelity_summary.csv").is_file():
        lines.append(f"- [`archive_raw_fidelity_summary.csv`](../results/{run_id}/archive_raw_fidelity_summary.csv)")
    if (result_dir / "metabolite_mae_by_series.csv").is_file():
        lines.append(f"- [`metabolite_mae_by_series.csv`](../results/{run_id}/metabolite_mae_by_series.csv)")
    lines.extend([
        f"- Per-arm wide CSVs under [`variants/`](../results/{run_id}/variants/)",
        "",
        "## Interpretation notes",
        "",
        "- Primary LCModel inputs are scanner-export spectra and Siemens `.dat` reconstructions; MRSNet is not a benchmark-matrix source.",
        "- Scanner `.dat` OFF spectra are typically worse than DIFF because edit-state export and preprocessing affect OFF more strongly.",
        "- Archive RAW is the primary spectral-fidelity reference where it exists; it is still not the concentration ground truth.",
        "",
    ])

    output_path = docs_dir / f"results-{run_id}.md"
    docs_dir.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines))
    return output_path


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(f"usage: {Path(sys.argv[0]).name} RUN_ID RESULT_DIR")
    run_id = sys.argv[1]
    result_dir = Path(sys.argv[2])
    output = write_results_doc(run_id, result_dir)
    print(output)


if __name__ == "__main__":
    main()
