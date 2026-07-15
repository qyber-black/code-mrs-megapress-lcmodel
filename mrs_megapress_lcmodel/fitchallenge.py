"""ISMRM 2016 MRS fitting-challenge quantification pipeline.

The fitting challenge ships 28 synthetic short-TE PRESS spectra (TE=30 ms, 123.2 MHz)
already as LCModel ``.RAW``/``.H2O`` with a provided basis and **known ground-truth
concentrations** (``external/data-fitchallenge``). So - unlike Big GABA - this is a
*ground-truth* pipeline like the phantom benchmark: fit each dataset with LCModel, then
score against truth with the **max-normalised concentration MAE** (per metabolite,
scale-invariant, so the institutional-unit offset between LCModel and the answer key
cancels), plus metab/Cr ratios and Pearson r.

No reconstruction is needed (the data is already LCModel-ready), so the pipeline is a
thin driver: write a control per dataset, run LCModel, parse, compare.
"""
from __future__ import annotations

import csv
import math
import shutil
import statistics as st
import subprocess
from pathlib import Path

from .collect import parse_table
from .controls import write_control
from .lcmodel import resolve_lcmodel_binary

# Acquisition constants (challenge README): PRESS TE=30 ms, 123.2 MHz, 4000 Hz, 2048 pts.
HZPPPM = 123.2
NUNFIL = 2048
DELTAT = 1.0 / 4000.0
# Water scaling (challenge README): relaxation-corrected water conc, metabolite T2 correction.
WCONC = 29697.0
ATTH2O = 1.0
ATTMET = 1.206

CONTROL_PROFILE = "fitchallenge-press"
BASIS_REL = "basis/press3T_30ms.BASIS"

# Core metabolites (shared with the rest of the repo) then the extended set the basis/truth
# both provide. Names must match the LCModel out.table AND ground_truth/concentrations.csv
# (whitespace in combinations is normalised out).
CORE = ["Cr", "GABA", "Gln", "Glu", "NAA"]
EXTENDED = ["Ins", "GSH", "NAAG", "Tau", "Asp", "Asc", "PCr", "GPC", "PCho", "sIns", "Lac", "Ala", "Glc", "Gly", "PE"]
COMBINATIONS = ["NAA+NAAG", "Glu+Gln", "Cr+PCr", "GPC+PCho", "Ins+Gly", "Glc+Tau"]


def _norm_name(name: str) -> str:
    return name.replace(" ", "")


def _load_truth(root: Path) -> dict[int, dict[str, float]]:
    csv_path = root / "ground_truth" / "concentrations.csv"
    if not csv_path.is_file():
        raise SystemExit(f"ground truth not found: {csv_path} (run tools/extract_ground_truth.py)")
    truth: dict[int, dict[str, float]] = {}
    for r in csv.DictReader(csv_path.open()):
        truth.setdefault(int(r["dataset"]), {})[_norm_name(r["metabolite"])] = float(r["true_conc"])
    return truth


def _datasets(root: Path) -> list[int]:
    return sorted(int(p.stem.replace("dataset", "")) for p in (root / "press").glob("dataset*.RAW"))


def run_fitchallenge(
    root: Path,
    output: Path,
    binary: Path,
    *,
    limit: int = 0,
    force: bool = False,
    prepare_only: bool = False,
) -> int:
    """Write + run one LCModel job per dataset. Returns the number of jobs run."""
    root = root.resolve()
    if not prepare_only:
        binary = resolve_lcmodel_binary(binary)  # LCModel runs with cwd=job, so the binary path must be absolute
    basis = (root / BASIS_REL).resolve()
    if not basis.is_file():
        raise SystemExit(f"basis not found: {basis}")
    output.mkdir(parents=True, exist_ok=True)
    ids = _datasets(root)
    if limit > 0:
        ids = ids[:limit]
    n = 0
    for ds in ids:
        job = output / f"dataset{ds}"
        job.mkdir(parents=True, exist_ok=True)
        if (job / "out.table").is_file() and not force:
            continue
        shutil.copy(root / "press" / f"dataset{ds}.RAW", job / "data.raw")
        shutil.copy(root / "press" / f"dataset{ds}.H2O", job / "data.h2o")
        write_control(job / "control.file", basis, NUNFIL, DELTAT, HZPPPM, "210387309",
                      CONTROL_PROFILE, "press", water_reference=True, water_filename="data.h2o",
                      water_concentration=WCONC, water_attenuation=ATTH2O, metabolite_attenuation=ATTMET)
        if prepare_only:
            n += 1
            print(f"[{n}/{len(ids)}] prepared dataset{ds} -> {job/'control.file'}", flush=True)
            continue
        with (job / "control.file").open() as ctl, (job / "lcmodel.out").open("w") as log:
            subprocess.run([str(binary)], cwd=job, stdin=ctl, stdout=log, stderr=subprocess.STDOUT, check=False)
        n += 1
        print(f"[{n}/{len(ids)}] dataset{ds} -> {job/'out.table'}", flush=True)
    return n


def _fit_row(job: Path) -> dict[str, tuple[float, int]]:
    """metab(normalised) -> (concentration, %SD) from a dataset's out.table."""
    table = job / "out.table"
    if not table.is_file():
        return {}
    return {_norm_name(r["metabolite"]): (r["lcmodel_concentration"], r["sd_percent"]) for r in parse_table(table)}


# A fit is too degraded to score a metabolite once its CRLB exceeds this (the hard
# challenge datasets - low SNR, artifacts, tumor-mimicking - blow individual fits up).
CRLB_GATE = 50


def _score_metabolite(pairs: list[tuple[float, float, float, float]]) -> tuple[float, float, float, int]:
    """Score a metabolite from (pred, true, pred_tcr, true_tcr) rows across datasets.

    Each synthetic dataset has an independent absolute scale (per-dataset water scaling),
    so - exactly as Big GABA does with GABA+/Cr - the repo's **max-normalised MAE** is
    computed on the scale-invariant internal-creatine ratio metab/tCr (not raw
    concentrations, which max-norm cannot rescale across 28 independent scales). The
    median tCr-referenced relative error is reported alongside as an interpretable %.
    Returns (max-normalised MAE, median relative error, MAD of that error, n).
    """
    ratios: list[tuple[float, float]] = []  # (pred/tCr, true/tCr)
    for pred, true, ptcr, ttcr in pairs:
        if ptcr > 0 and ttcr > 0 and true > 0:
            ratios.append((pred / ptcr, true / ttcr))
    if len(ratios) < 2:
        return math.nan, math.nan, math.nan, len(ratios)
    pmax = max(p for p, _ in ratios)
    tmax = max(t for _, t in ratios)
    if pmax <= 0 or tmax <= 0:
        return math.nan, math.nan, math.nan, len(ratios)
    maxnorm_mae = sum(abs(p / pmax - t / tmax) for p, t in ratios) / len(ratios)
    rel = [abs(p - t) / t for p, t in ratios if t > 0]
    med = st.median(rel)
    mad = st.median([abs(e - med) for e in rel]) if len(rel) > 1 else 0.0
    return maxnorm_mae, med, mad, len(ratios)


def collect_fitchallenge_results(root: Path, output: Path) -> Path:
    """Parse the LCModel fits, compare to ground truth, write CSVs + a report. Returns the report path."""
    root = root.resolve()
    truth = _load_truth(root)
    ids = _datasets(root)

    per_metab: dict[str, list[tuple[float, float, float, float]]] = {}  # metab -> [(pred, true, ptcr, ttcr)]
    crlb: dict[str, list[int]] = {}
    long_rows: list[dict] = []
    for ds in ids:
        fit = _fit_row(output / f"dataset{ds}")
        tvals = truth.get(ds, {})
        # Total creatine (Cr+PCr) is the internal reference - provided by both the fit and truth.
        ptcr = fit.get("Cr+PCr", (math.nan, 999))[0]
        ttcr = tvals.get("Cr+PCr", math.nan)
        for metab in CORE + EXTENDED + COMBINATIONS:
            key = _norm_name(metab)
            if key not in fit or key not in tvals:
                continue
            pred, sd = fit[key]
            true = tvals[key]
            long_rows.append({
                "dataset": ds, "metabolite": metab,
                "lcmodel_concentration": f"{pred:.6g}", "true_concentration": f"{true:.6g}",
                "sd_percent": sd,
                "lcmodel_ratio_tcr": f"{pred/ptcr:.4g}" if ptcr and ptcr == ptcr else "",
                "true_ratio_tcr": f"{true/ttcr:.4g}" if ttcr and ttcr == ttcr else "",
            })
            # Gate blown-up fits out of the scored summary (keep them in the long CSV).
            if sd <= CRLB_GATE:
                per_metab.setdefault(metab, []).append((pred, true, ptcr, ttcr))
                crlb.setdefault(metab, []).append(sd)

    # Per-metabolite summary: max-normalised MAE on the scale-invariant metab/tCr ratio
    # (the repo's primary metric, as for Big GABA's GABA+/Cr), + median relative error.
    summary_rows: list[dict] = []
    for metab in CORE + EXTENDED + COMBINATIONS:
        pairs = per_metab.get(metab)
        if not pairs:
            continue
        maxnorm, med, _mad, n = _score_metabolite(pairs)
        summary_rows.append({
            "metabolite": metab, "n_scored": n,
            "max_norm_mae": f"{maxnorm:.4f}" if maxnorm == maxnorm else "",
            "median_rel_err": f"{med:.3f}" if med == med else "",
            "median_crlb": int(st.median(crlb[metab])) if crlb.get(metab) else "",
            "tier": "core" if metab in CORE else ("combination" if metab in COMBINATIONS else "extended"),
        })

    output.mkdir(parents=True, exist_ok=True)
    long_csv = output / "fitchallenge_quantification_long.csv"
    with long_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["dataset", "metabolite", "lcmodel_concentration",
                                           "true_concentration", "sd_percent", "lcmodel_ratio_tcr", "true_ratio_tcr"])
        w.writeheader(); w.writerows(long_rows)
    summary_csv = output / "fitchallenge_metabolite_accuracy.csv"
    with summary_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["metabolite", "n_scored", "max_norm_mae", "median_rel_err", "median_crlb", "tier"])
        w.writeheader(); w.writerows(summary_rows)

    report = _write_report(output, summary_rows, len(ids))
    print(f"fitchallenge: {len(ids)} datasets -> {report}")
    return report


def _write_report(output: Path, summary_rows: list[dict], n_datasets: int) -> Path:
    # tCr excludes Cr itself (Cr/tCr ~= the Cr fraction, trivial); score on the metabolites.
    scored = [r for r in summary_rows if r["metabolite"] != "Cr" and r["max_norm_mae"]]
    core = [r for r in scored if r["tier"] == "core"]
    core_maes = [float(r["max_norm_mae"]) for r in core]
    lines = [
        "# ISMRM 2016 fitting-challenge - ground-truth PRESS quantification",
        "",
        f"LCModel fit of the {n_datasets} synthetic short-TE PRESS datasets "
        "(`external/data-fitchallenge`, provided basis), scored against the published ground-truth "
        "concentrations. Primary metric (as elsewhere in the repo): **max-normalised concentration MAE** "
        "per metabolite. Each synthetic dataset has an *independent* absolute scale (per-dataset water "
        "scaling), so - exactly as Big GABA does with GABA+/Cr - the MAE is taken on the scale-invariant "
        "**metab/tCr ratio** (raw-concentration max-norm cannot rescale 28 independent scales). Fits are "
        f"CRLB-gated (<= {CRLB_GATE}%) to drop the deliberate blow-ups on the hard datasets; the median "
        "tCr-referenced relative error is reported alongside as an interpretable %.",
        "",
    ]
    if core_maes:
        lines.append(f"**Core-metabolite mean max-normalised MAE: {st.mean(core_maes):.3f}** "
                     f"(GABA, Gln, Glu, NAA on metab/tCr).")
        lines.append("")
    lines += ["| Metabolite | tier | n scored | max-norm MAE | median rel err | median CRLB |",
              "| --- | --- | --- | --- | --- | --- |"]
    for r in summary_rows:
        rel = f"{float(r['median_rel_err'])*100:.0f}%" if r["median_rel_err"] else "-"
        lines.append(f"| {r['metabolite']} | {r['tier']} | {r['n_scored']} | {r['max_norm_mae'] or '-'} "
                     f"| {rel} | {r['median_crlb']}% |")
    lines.append("")
    report = output / "fitchallenge_report.md"
    report.write_text("\n".join(lines))
    return report
