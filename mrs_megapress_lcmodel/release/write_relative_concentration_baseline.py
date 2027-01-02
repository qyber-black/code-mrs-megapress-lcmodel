#!/usr/bin/env python3
"""Stitch the phantom and Big GABA relative-concentration results into one baseline report.

The two quant targets each produce their own relative-concentration outputs:
- ``make quant_benchmark_megapress`` (phantom, known truth) ->
  ``results/quant_benchmark_megapress/metabolite_mae_across_series.csv`` (max-normalised concentration
  MAE +/- CI per metabolite) and ``per_metabolite_across_series.csv`` (Pearson r vs truth, reference-ratio
  error). This is relative-concentration *accuracy*.
- ``make quant_biggaba_megapress`` (in-vivo, no truth) ->
  ``runs/quant_biggaba_megapress/biggaba_metabolite_relative.csv`` (per-vendor metab/Cr, metab/NAA
  median + CV) and ``biggaba_reference_match.json`` (GABA+/Cr vs the published Big GABA consensus).
  This is relative-concentration *consistency* + official agreement.

This script only *reads and joins* those existing metrics (no recomputation) into a single
``docs/relative-concentration-baseline.md`` plus a flat ``relative_concentration_baseline.csv``,
so the baseline is reproducible from ``make quant`` and never drifts from the source CSVs.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from mrs_megapress_lcmodel.biggaba import reference_verdict

# Report order: core 5 first, then gel-only OFF extras where the phantom has truth.
CORE = ["NAA", "Cr", "GABA", "Glu", "Gln"]
GEL_EXTRA = ["mI", "Tau"]
# Reconstruction sources for the phantom, reported separately because their reproducibility differs:
# DICOM and scanner-.dat regenerate end-to-end from the scanner data (reproducible); archived-raw
# replays the preserved LCModel RAW and is NOT bit-reproducible (LCModel-version drift).
SOURCES = [("dicom", "DICOM"), ("scanner-dat", "scanner-`.dat`"), ("archived-raw", "archived-raw")]


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def _f(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _source_of(arm_id: str) -> str | None:
    if arm_id.startswith("dicom"):
        return "dicom"
    if arm_id.startswith("scanner") or arm_id.startswith("dat"):
        return "scanner-dat"
    if "archiv" in arm_id:
        return "archived-raw"
    return None


def _best_for_source(rows, variant, metab, source, key, maximise=False):
    """Best row within one source for (variant, metabolite): min `key` (MAE) or max `key` (r)."""
    best = None
    for r in rows:
        if r.get("variant") != variant or r.get("metabolite") != metab:
            continue
        if _source_of(r.get("arm_id", "")) != source:
            continue
        v = _f(r.get(key, ""))
        if v != v:  # NaN
            continue
        if best is None or (v > _f(best[key]) if maximise else v < _f(best[key])):
            best = r
    return best


def _phantom_section(results_dir: Path, flat: list[dict]) -> list[str]:
    mae_rows = _read_csv(results_dir / "metabolite_mae_across_series.csv")
    corr_rows = _read_csv(results_dir / "per_metabolite_across_series.csv")
    lines = [
        "## Phantom benchmark - relative-concentration accuracy vs known truth",
        "",
        f"Source: `{results_dir}/metabolite_mae_across_series.csv`. Max-normalised concentration MAE per "
        "metabolite (pooled across series, best preprocess arm **within each reconstruction source**). "
        "Reported per source because reproducibility differs: **DICOM** and **scanner-`.dat`** regenerate "
        "end-to-end from the scanner data (fully reproducible); **archived-raw** replays preserved LCModel "
        "RAW and is *not* bit-reproducible (LCModel-version drift) - a historical reference. On the edited "
        "GABA (the target) the reproducible DICOM source is typically best.",
        "",
    ]
    if not mae_rows:
        lines += [f"_No phantom results found under `{results_dir}` - run `make quant_benchmark_megapress` first._", ""]
        return lines
    present = {r.get("metabolite") for r in mae_rows}
    for variant in ("diff", "off"):
        metabs = [m for m in (CORE + GEL_EXTRA) if m in present]
        body = []
        for m in metabs:
            cells, any_val = {}, False
            for skey, _label in SOURCES:
                acc = _best_for_source(mae_rows, variant, m, skey, "pooled_mae")
                if acc is None:
                    cells[skey] = "-"
                    continue
                any_val = True
                mae = _f(acc["pooled_mae"])
                cells[skey] = f"{mae:.3f}"
                corr = _best_for_source(corr_rows, variant, m, skey, "median_pearson_r", maximise=True)
                pr = _f(corr["median_pearson_r"]) if corr else float("nan")
                flat.append({
                    "domain": "phantom", "group": skey, "variant": variant, "metabolite": m,
                    "value": f"{mae:.4f}",
                    "cv_or_ci": f"{_f(acc.get('pooled_ci95_lo','')):.4f}-{_f(acc.get('pooled_ci95_hi','')):.4f}",
                    "extra": f"r={pr:.3f};arm={acc.get('arm_id','')}",
                })
            if any_val:
                body.append((m, cells))
        if not body:
            continue
        lines += [
            f"### {variant.upper()} spectrum (nMAE per source)",
            "",
            "| Metabolite | " + " | ".join(l for _, l in SOURCES) + " |",
            "| --- | " + " | ".join(["---"] * len(SOURCES)) + " |",
        ]
        for m, cells in body:
            lines.append("| " + m + " | " + " | ".join(cells[s] for s, _ in SOURCES) + " |")
        lines.append("")
    lines += [
        "_archived-raw is a replay of preserved LCModel RAW - **not bit-reproducible**; the reproducible "
        "baseline is DICOM / scanner-`.dat`. Per-source best-arm + Pearson r are in the flat CSV._",
        "",
    ]
    return lines


# Difference bases of the edited fits: the run itself, and its subfolder govindaraju/.
BASES = ("Kaiser", "Govindaraju")


def _biggaba_section(run_dir: Path, flat: list[dict]) -> list[str]:
    metab_rows = _read_csv(run_dir / "biggaba_metabolite_relative.csv")
    ref_path = run_dir / "biggaba_reference_match.json"
    ref = json.loads(ref_path.read_text()) if ref_path.is_file() else {}
    lines = [
        "## Big GABA (in-vivo) - relative-concentration consistency + published agreement",
        "",
        f"Source: `{run_dir}/biggaba_metabolite_relative.csv` (+ `biggaba_reference_match.json`). "
        "There is no per-subject truth in vivo, so relative concentrations are judged by their "
        "physiological plausibility (median metab/Cr within a 3T literature band - the edit-off "
        "medians are tissue-molar, e.g. NAA/Cr ~1.3) and their **consistency** (CV across "
        "subjects, the scale-invariant reproducibility). The one metabolite with a published "
        "value, **GABA+/Cr**, is scored formally against the Big GABA consensus.",
        "",
    ]
    refs = {BASES[0]: ref}
    second = run_dir / "govindaraju" / "biggaba_reference_match.json"
    if second.is_file():
        refs[BASES[1]] = json.loads(second.read_text())
    if ref:
        lines += [
            "**GABA+/Cr vs published Big GABA (Mikkelsen 2017/2019)**, for both difference bases. Calibration "
            "removes one scale for all vendors; it does not affect the pattern or the CVs. Cells: calibrated "
            "mean (fits of CRLB <= 20%, CV).",
            "",
            "| Basis | calibration | max-normalised MAE | GE | Philips | Siemens | vendors that match | overall |",
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
    for basis, r in refs.items() if ref else ():
        cal = r.get("calibration_factor", float("nan"))
        mae = r.get("max_normalised_mae", float("nan"))
        verdict = reference_verdict(r)
        cal_s = "n/a" if cal != cal else f"x{cal:.3f}"
        mae_s = "n/a" if mae != mae else f"{mae:.3f}"
        rows = {v["vendor"]: v for v in r.get("rows", [])}
        cells = [
            f"{v['our_cal_mean']:.3f} (n={v['n_qc']}, {v['our_cv']:.0f}%)" if (v := rows.get(name)) else "-"
            for name in ("GE", "Philips", "Siemens")
        ]
        lines.append(f"| {basis} | {cal_s} | {mae_s} | " + " | ".join(cells)
                     + f" | {r.get('n_vendors_pass', 0)}/{r.get('n_vendors_scored', 0)} | {verdict} |")
        flat.append({
            "domain": "biggaba", "group": "all-vendors", "variant": "diff", "metabolite": "GABA+/Cr",
            "value": mae_s, "cv_or_ci": "", "extra": f"basis={basis};calibration={cal_s};verdict={verdict}",
        })
    if ref:
        lines.append("")
    if metab_rows:
        lines += [
            "Medians are tissue-molar (NAA/Cr ~1.3). **in range** = median within a physiological "
            "3T literature band; **consistent** = metab/Cr CV within the reproducibility ceiling.",
            "",
            "### Per-vendor relative concentrations (edit-off fit)",
            "",
            "| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
        for r in metab_rows:
            crm, crv = _f(r.get("cr_median", "")), _f(r.get("cr_cv_percent", ""))
            nam, nav = _f(r.get("naa_median", "")), _f(r.get("naa_cv_percent", ""))
            def cell(m, cv):
                return "-" if m != m else (f"{m:.3g} ({cv:.0f}%)" if cv == cv else f"{m:.3g}")
            sym = {"yes": "[ok]", "no": "[x]", "": "-"}
            lines.append(
                f"| {r.get('vendor','')} | {r.get('metabolite','')} | {r.get('n','')} | "
                f"{cell(crm, crv)} | {cell(nam, nav)} | "
                f"{sym.get(r.get('in_range',''),'-')} | {sym.get(r.get('consistent',''),'-')} |"
            )
            flat.append({
                "domain": "biggaba", "group": r.get("vendor", ""), "variant": "off",
                "metabolite": r.get("metabolite", ""), "value": r.get("cr_median", ""),
                "cv_or_ci": r.get("cr_cv_percent", ""), "extra": f"consistent={r.get('consistent','')}",
            })
        lines.append("")
    elif not ref:
        lines += [f"_No Big GABA MEGA-PRESS results found under `{run_dir}` - run "
                  "`make quant_biggaba_megapress` first._", ""]
    return lines


def _biggaba_press_section(run_dir: Path, flat: list[dict]) -> list[str]:
    metab_rows = _read_csv(run_dir / "biggaba_press_metabolite_relative.csv")
    if not metab_rows:
        return []
    lines = [
        "## Big GABA (in-vivo) - short-TE PRESS relative concentrations",
        "",
        f"Source: `{run_dir}/biggaba_press_metabolite_relative.csv`. Unedited PRESS (TE=35 ms) has no "
        "GABA+ difference; per-vendor median +/- CV of each metabolite relative to tCr and NAA (tissue-"
        "molar, e.g. NAA/Cr ~1.4). Short-TE resolves the coupled metabolites better than the MEGA "
        "edit-off (Glu/tCr runs higher); GABA is not reliably quantifiable unedited.",
        "",
        "| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in metab_rows:
        crm, crv = _f(r.get("cr_median", "")), _f(r.get("cr_cv_percent", ""))
        nam, nav = _f(r.get("naa_median", "")), _f(r.get("naa_cv_percent", ""))
        def cell(m, cv):
            return "-" if m != m else (f"{m:.3g} ({cv:.0f}%)" if cv == cv else f"{m:.3g}")
        sym = {"yes": "[ok]", "no": "[x]", "": "-"}
        lines.append(
            f"| {r.get('vendor','')} | {r.get('metabolite','')} | {r.get('n','')} | "
            f"{cell(crm, crv)} | {cell(nam, nav)} | "
            f"{sym.get(r.get('in_range',''),'-')} | {sym.get(r.get('consistent',''),'-')} |"
        )
        flat.append({
            "domain": "biggaba", "group": r.get("vendor", ""), "variant": "press",
            "metabolite": r.get("metabolite", ""), "value": r.get("cr_median", ""),
            "cv_or_ci": r.get("cr_cv_percent", ""), "extra": f"consistent={r.get('consistent','')}",
        })
    lines.append("")
    return lines


def _fitchallenge_section(run_dir: Path, flat: list[dict]) -> list[str]:
    rows = _read_csv(run_dir / "fitchallenge_metabolite_accuracy.csv")
    if not rows:
        return []
    core = [r for r in rows if r.get("tier") == "core"]
    lines = [
        "## Fitting challenge (synthetic) - ground-truth PRESS accuracy",
        "",
        f"Source: `{run_dir}/fitchallenge_metabolite_accuracy.csv`. 28 synthetic short-TE PRESS spectra "
        "with known truth (ISMRM 2016 challenge). Like the phantom, this is a ground-truth accuracy test "
        "- **max-normalised MAE in the metric of the phantoms** for the five main metabolites, over all fits, "
        "and the median relative error of metab/tCr over the fits with CRLB <= 50%.",
        "",
        "| Metabolite | tier | n | max-norm MAE | median rel err | median CRLB |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for r in rows:
        rel = _f(r.get("median_rel_err", ""))
        relcell = f"{rel*100:.0f}%" if rel == rel else "-"
        lines.append(
            f"| {r.get('metabolite','')} | {r.get('tier','')} | {r.get('n_scored','')} | "
            f"{r.get('max_norm_mae','') or '-'} | {relcell} | {r.get('median_crlb','')}% |")
        flat.append({
            "domain": "fitchallenge", "group": r.get("tier", ""), "variant": "press",
            "metabolite": r.get("metabolite", ""), "value": r.get("max_norm_mae", ""),
            "cv_or_ci": r.get("median_rel_err", ""), "extra": f"crlb={r.get('median_crlb','')}",
        })
    if core:
        maes = [_f(r.get("max_norm_mae", "")) for r in core]
        maes = [m for m in maes if m == m]
        if maes:
            lines.insert(4, f"**Max-normalised MAE: {sum(maes)/len(maes):.3f}** "
                            "(Cr+PCr, GABA, Gln, Glu, NAA).")
            lines.insert(5, "")
    lines.append("")
    return lines


def _wand_section(run_dir: Path, flat: list[dict]) -> list[str]:
    tables = {
        basis: {r["group"]: r for r in _read_csv(folder / "biggaba_reproducibility.csv") if r.get("grouping") == "site"}
        for basis, folder in zip(BASES, (run_dir, run_dir / "govindaraju"))
    }
    tables = {basis: rows for basis, rows in tables.items() if rows}
    if not tables:
        return []
    lines = [
        "## WAND (in-vivo, single-site) - multi-region MEGA-PRESS GABA+/Cr reproducibility",
        "",
        f"Source: `{run_dir}/biggaba_reproducibility.csv` and the same file in `govindaraju/`. WAND ses-05 "
        "(Cardiff/CUBRIC, Siemens Prisma TE68) reuses the Big GABA Siemens pipeline. One site and four voxels, so "
        "the CV of GABA+/Cr has no variance between sites. The two bases have different scales. Cells: median, "
        "robust CV (fits of CRLB <= 20%).",
        "",
        "| Voxel | n | " + " | ".join(tables) + " |",
        "| --- | --- | " + " | ".join("---" for _ in tables) + " |",
    ]
    for group in sorted(set().union(*tables.values())):
        cells, n = [], ""
        for basis, rows in tables.items():
            r = rows.get(group, {})
            n = n or r.get("n_subjects", "")
            median, cv = _f(r.get("gaba_cr_median", "")), _f(r.get("gaba_cr_robust_cv_percent", ""))
            cells.append(f"{median:.3g}, {cv:.1f}% ({r.get('n_qc_pass', '')})" if median == median else "-")
            flat.append({
                "domain": "wand", "group": group, "variant": "megapress", "metabolite": "GABA",
                "value": r.get("gaba_cr_median", ""), "cv_or_ci": r.get("gaba_cr_robust_cv_percent", ""),
                "extra": f"basis={basis};qc_pass={r.get('n_qc_pass', '')}",
            })
        lines.append(f"| {group} | {n} | " + " | ".join(cells) + " |")
    lines.append("")
    return lines


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phantom-results", type=Path, default=Path("results/quant_benchmark_megapress"))
    ap.add_argument("--biggaba-run", type=Path, default=Path("results/quant_biggaba_megapress"))
    ap.add_argument("--biggaba-press-run", type=Path, default=Path("results/quant_biggaba_press"))
    ap.add_argument("--fitchallenge-run", type=Path, default=Path("results/quant_fitchallenge_press"))
    ap.add_argument("--wand-run", type=Path, default=Path("results/quant_wand_megapress"))
    ap.add_argument("--doc", type=Path, default=Path("docs/relative-concentration-baseline.md"))
    ap.add_argument("--csv", type=Path, default=Path("results/relative_concentration_baseline.csv"))
    args = ap.parse_args()

    flat: list[dict] = []
    lines = [
        "# Relative-concentration baseline (phantom + Big GABA + fitting challenge + WAND)",
        "",
        "Reproducible via `make quant` (or regenerate this doc alone with `make relative-baseline`). "
        "It joins the quant pipelines' relative-concentration outputs; every number is read from a "
        "source CSV, not recomputed here.",
        "",
        "All results are **relative** concentrations. The **phantom** and the **fitting challenge** have a "
        "known truth and give the accuracy. **Big GABA** and **WAND** have none: they give the spread across "
        "vendors, sites and brain regions, and the agreement with published vendor means.",
        "",
    ]
    lines += _phantom_section(args.phantom_results, flat)
    lines += _biggaba_section(args.biggaba_run, flat)
    lines += _biggaba_press_section(args.biggaba_press_run, flat)
    lines += _fitchallenge_section(args.fitchallenge_run, flat)
    lines += _wand_section(args.wand_run, flat)
    lines += [
        "## How to read this as a baseline",
        "",
        "- **Phantom and fitting challenge:** error against known concentrations. The metric divides each "
        "spectrum by its largest metabolite, so the error of NAA is 0 wherever NAA is the largest in both.",
        "- **Big GABA:** the comparison with published GABA+/Cr removes one factor for all vendors, which is "
        "fitted to the same vendor means. It tests the pattern across vendors, not the scale.",
        "- **WAND:** one scanner and four regions, so its CV has no variance between sites.",
        "- **QC:** a fit counts when LCModel's CRLB of GABA+ is at most 20%. The fitted values are not limited.",
        "- **Water scale:** absolute values are referenced to creatine for each vendor "
        "(`biggaba_water_calibration.csv`).",
        "",
    ]

    args.doc.parent.mkdir(parents=True, exist_ok=True)
    args.doc.write_text("\n".join(lines))
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["domain", "group", "variant", "metabolite", "value", "cv_or_ci", "extra"]
        )
        writer.writeheader()
        writer.writerows(flat)
    print(f"Wrote {args.doc} and {args.csv} ({len(flat)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
