#!/usr/bin/env python3
"""Publish a dataset's quant summaries from runs/ (scratch, git-ignored) to results/ (tracked).

`runs/` holds the per-subject LCModel computation (RAW + out.table, git-ignored); `results/` holds
the compact, committed summary of each dataset. This copies the summary files (reports + summary
CSVs, never the per-subject job dirs) into `results/quant_<dataset>_<sequence>/`, and - for the
edited-MEGA-PRESS datasets - writes an `approach_comparison.md` across the reasonable approaches
(MM-handling control profile and difference basis tag) so the *best* is justified by the comparison,
not just asserted.

Usage:
  publish_quant_results.py <kind> --run <run_dir> --results <results_dir> \
      [--compare LABEL:run_dir ...]      # for the MEGA-PRESS approach comparison
      [--beside NAME:run_dir ...]        # the same summaries of another approach, in <results_dir>/NAME
where <kind> in {biggaba-mega, wand, biggaba-press, fitchallenge}.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mrs_megapress_lcmodel.collect import parse_table  # noqa: E402
from mrs_megapress_lcmodel.util import path_for_publish, repo_root  # noqa: E402
from mrs_megapress_lcmodel.biggaba import reference_verdict

SUMMARY_FILES = {
    "biggaba-mega": [
        "biggaba_reference_match.md", "biggaba_reference_match.json",
        "biggaba_reproducibility.md", "biggaba_reproducibility.csv",
        "biggaba_metabolite_relative.csv", "biggaba_subject_results.csv",
        "biggaba_water_calibration.csv", "biggaba_manifest.json", "lcmodel_run_summary.csv",
    ],
    "biggaba-press": [
        "biggaba_press_report.md", "biggaba_press_metabolite_relative.csv",
        "biggaba_press_subject_results.csv", "biggaba_manifest.json",
    ],
    "fitchallenge": [
        "fitchallenge_report.md", "fitchallenge_metabolite_accuracy.csv",
        "fitchallenge_quantification_long.csv",
    ],
}
SUMMARY_FILES["wand"] = SUMMARY_FILES["biggaba-mega"]

# The approaches whose results are given in full; the others are variants in the comparison.
REPORTED = ("stiff-kasier", "stiff-govindaraju")


def _scrub_published_text(text: str) -> str:
    """Rewrite absolute machine paths in published summary text to portable forms."""
    root_pref = str(repo_root().resolve()) + "/"
    out = text.replace(root_pref, "")
    out = re.sub(r"(?:/[^\s,\"']+|\bexternal)?/basis-dist/", "external/basis-dist/", out)

    def repl(match: re.Match[str]) -> str:
        return path_for_publish(match.group(0))

    # Only scrub absolute local filesystem roots, not URLs.
    return re.sub(r"/(?:srv|home|tmp|var|opt|Users)/[^\s,\"']+", repl, out)


def _scrub_published_file(path: Path) -> None:
    if path.suffix.lower() not in {".csv", ".json", ".md"}:
        return
    text = path.read_text(encoding="utf-8")
    scrubbed = _scrub_published_text(text)
    if scrubbed != text:
        path.write_text(scrubbed, encoding="utf-8")


def copy_summaries(run: Path, results: Path, kind: str) -> int:
    results.mkdir(parents=True, exist_ok=True)
    n = 0
    for name in SUMMARY_FILES[kind]:
        src = run / name
        if src.is_file():
            dest = results / name
            shutil.copy(src, dest)
            _scrub_published_file(dest)
            n += 1
    return n


def _mega_comparison(compare: list[tuple[str, Path]], results: Path) -> None:
    lines = [
        "# Approach comparison - edited MEGA-PRESS GABA+",
        "",
        "Reasonable approaches (all share the same reconstruction + edit-off fit; only the difference "
        "fit changes). Metric: max-normalised MAE of calibrated GABA+/Cr vs the published Big GABA "
        "consensus (lower = better); per-vendor calibrated GABA+/Cr with the number of fits of CRLB <= 20% "
        "and the CV. The fitted values are not limited. The Kaiser (stiff-kasier) and the Govindaraju basis are both reported in full; the other rows are variants.",
        "",
        "| Approach | calibration | max-norm MAE | GE | Philips | Siemens | overall |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for label, run in compare:
        j = run / "biggaba_reference_match.json"
        if not j.is_file():
            continue
        d = json.loads(j.read_text())
        vend = {r["vendor"]: r for r in d.get("rows", [])}

        def cell(v: str) -> str:
            r = vend.get(v)
            return f"{r['our_cal_mean']:.3f} (n={r['n_qc']}, CV {r['our_cv']:.0f}%)" if r else "-"

        mae = float(d["max_normalised_mae"])
        lines.append(
            f"| {label} | x{float(d['calibration_factor']):.3f} | {mae:.3f} | "
            f"{cell('GE')} | {cell('Philips')} | {cell('Siemens')} | "
            f"{reference_verdict(d)} |")
    for i, ln in enumerate(lines):
        if ln.startswith("| ") and (label := ln.split("|")[1].strip()) in REPORTED:
            lines[i] = ln.replace(f"| {label} |", f"| **{label}** |", 1)
    lines += [
        "",
        "The MM3co approaches report GABA+ as the sum `GABA+MM30`, so their scale differs from that of the "
        "others; each approach has its own calibration factor. Three vendor means and one free factor are a "
        "weak test, so a small difference in the MAE does not rank the approaches.",
    ]
    (results / "approach_comparison.md").write_text("\n".join(lines) + "\n")


def _wand_comparison(compare: list[tuple[str, Path]], results: Path) -> None:
    regions = ["occipital", "anteriorcingulate", "smleft", "rightauditory"]
    lines = [
        "# Approach comparison - WAND MEGA-PRESS (single-site reproducibility)",
        "",
        "Per region: median GABA+/Cr, its robust CV (1.4826 MAD over the median), and the number of fits of CRLB <= 20%. The fitted values are "
        "not limited. The Kaiser (stiff-kasier) and the Govindaraju basis are both reported in full; the last row is a variant.",
        "",
        "| Approach | " + " | ".join(regions) + " | total QC |",
        "| --- | " + " | ".join(["---"] * len(regions)) + " | --- |",
    ]
    for label, run in compare:
        f = run / "biggaba_reproducibility.csv"
        if not f.is_file():
            continue
        rows = {r["group"]: r for r in csv.DictReader(f.open()) if r.get("grouping") == "site"}
        cells = []
        total_qc = 0
        for reg in regions:
            r = rows.get(reg)
            cv = (r or {}).get("gaba_cr_robust_cv_percent", "")
            qc = (r or {}).get("n_qc_pass", "")
            if r and cv not in ("", None):
                cells.append(f"{float(r['gaba_cr_median']):.3f}, {float(cv):.1f}% (n={qc})")
                total_qc += int(qc) if str(qc).isdigit() else 0
            else:
                cells.append("-")
        name = f"**{label}**" if label in REPORTED else label
        lines.append(f"| {name} | " + " | ".join(cells) + f" | {total_qc} |")
    lines += [
        "",
        "`mm3co-gsoft` reports GABA+ as the sum `GABA+MM30`, so its values are on another scale.",
    ]
    (results / "approach_comparison.md").write_text("\n".join(lines) + "\n")


def _per_spectrum_concentrations(compare: list[tuple[str, Path]], results: Path) -> int:
    """Write one long CSV of every metabolite's predicted concentration, per spectrum, per approach.

    Rows: approach, vendor, site, subject, variant (off/diff), metabolite, concentration, sd_percent,
    ratio_cr - read straight from each approach's per-job LCModel out.table (in runs/). Lets the
    variants be compared spectrum-by-spectrum without opening the scratch job dirs.
    """
    rows: list[dict] = []
    for label, run in compare:
        for job in sorted(run.glob("*/*/*/*")):  # <run>/<vendor>/<site>/<subject>/<variant>
            table = job / "out.table"
            if job.name not in ("off", "diff", "press") or not table.is_file():
                continue
            vendor, site, subject, variant = job.parts[-4:]
            for r in parse_table(table):
                rows.append({
                    "approach": label, "vendor": vendor, "site": site, "subject": subject,
                    "variant": variant, "metabolite": r["metabolite"],
                    "concentration": r["lcmodel_concentration"], "sd_percent": r["sd_percent"],
                    "ratio_cr": r.get("ratio_cr", ""),
                })
    out = results / "predicted_concentrations.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["approach", "vendor", "site", "subject", "variant",
                                           "metabolite", "concentration", "sd_percent", "ratio_cr"])
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=["biggaba-mega", "wand", "biggaba-press", "fitchallenge"])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--compare", action="append", default=[],
                    help="LABEL:run_dir for an approach in the comparison (repeatable; primary/adopted first).")
    ap.add_argument("--beside", action="append", default=[],
                    help="NAME:run_dir of an approach reported beside the first, with the same summaries (repeatable).")
    args = ap.parse_args()

    n = copy_summaries(args.run, args.results, args.kind)
    for item in args.beside:
        name, run = item.split(":", 1)
        copied = copy_summaries(Path(run), args.results / name, args.kind)
        if not copied:
            ap.error(f"no summaries in {run}")
        n += copied
    if args.compare:
        compare = [(c.split(":", 1)[0], Path(c.split(":", 1)[1])) for c in args.compare]
        if args.kind == "wand":
            _wand_comparison(compare, args.results)
        else:
            _mega_comparison(compare, args.results)
        m = _per_spectrum_concentrations(compare, args.results)
        print(f"published {n} summaries + approach_comparison.md + predicted_concentrations.csv "
              f"({m} rows) -> {args.results}")
    elif args.kind == "biggaba-press":
        # Single-approach PRESS still gets a per-spectrum CSV (fitchallenge has its own long CSV).
        m = _per_spectrum_concentrations([("press-biggaba", args.run)], args.results)
        print(f"published {n} summaries + predicted_concentrations.csv ({m} rows) -> {args.results}")
    else:
        print(f"published {n} summaries -> {args.results}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
