"""ISMRM 2016 MRS fitting-challenge quantification pipeline.

The fitting challenge ships 28 synthetic short-TE PRESS spectra (TE=30 ms, 123.2 MHz)
already as LCModel ``.RAW``/``.H2O`` with a provided basis and **known ground-truth
concentrations** (``external/data-fitchallenge``). So - unlike Big GABA - this is a
*ground-truth* pipeline like the phantom benchmark: fit each dataset with LCModel, then
score against truth with the **max-normalised concentration MAE** of the phantoms, in which
each spectrum and its truth are divided by their largest metabolite, and with the relative
error of metab/tCr.

No reconstruction is needed (the data is already LCModel-ready), so the pipeline is a
thin driver: write a control per dataset, run LCModel, parse, compare.
"""
from __future__ import annotations

import csv
import math
import shutil
import statistics as st
from pathlib import Path

from .collect import parse_table
from .controls import write_control
from .compare import normalised_abs_errors
from .lcmodel import run_jobs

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
    """Name without spaces, with the parts of a sum in alphabetical order.

    LCModel and the answer key order them differently, such as ``Tau+Glc`` and ``Glc + Tau``.
    """
    return "+".join(sorted(name.replace(" ", "").split("+")))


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
    """Write + run one LCModel job per dataset. Returns the number of jobs written."""
    root = root.resolve()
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
        shutil.copy(root / "press" / f"dataset{ds}.RAW", job / "data.raw")
        shutil.copy(root / "press" / f"dataset{ds}.H2O", job / "data.h2o")
        write_control(job / "control.file", basis, NUNFIL, DELTAT, HZPPPM, "210387309",
                      CONTROL_PROFILE, "press", water_reference=True, water_filename="data.h2o",
                      water_concentration=WCONC, water_attenuation=ATTH2O, metabolite_attenuation=ATTMET)
        n += 1
    if not prepare_only:
        run_jobs(output, binary, force=force)
    return n


def _fit_row(job: Path) -> dict[str, tuple[float, int]]:
    """metab(normalised) -> (concentration, %SD) from a dataset's out.table."""
    table = job / "out.table"
    if not table.is_file():
        return {}
    fit = {_norm_name(r["metabolite"]): (r["lcmodel_concentration"], r["sd_percent"]) for r in parse_table(table)}
    for name in map(_norm_name, COMBINATIONS):
        parts = name.split("+")
        if name not in fit and all(part in fit for part in parts):
            fit[name] = _sum_of_parts([fit[part] for part in parts])
    return fit


def _sum_of_parts(parts: list[tuple[float, int]]) -> tuple[float, int]:
    """Sum that LCModel does not print, with the largest CRLB its parts allow for any correlation."""
    total = sum(value for value, _sd in parts)
    bound = sum(value * sd for value, sd in parts) / total if total > 0 else 999
    return total, min(999, math.ceil(bound))


# A fit is too degraded to score a metabolite once its CRLB exceeds this (the hard
# challenge datasets - low SNR, artifacts, tumor-mimicking - blow individual fits up).
CRLB_GATE = 50


def _score_metabolite(pairs: list[tuple[float, float, float, float]]) -> tuple[float, float, float, int]:
    """Score a metabolite from (pred, true, pred_tcr, true_tcr) rows across datasets.

    Works on metab/tCr, since each dataset has its own scale. The first error divides the
    fitted and the true ratios by their maxima over the datasets, so one failed fit changes the
    scale of all others; the median relative error does not have this.
    Returns (MAE normalised across datasets, median relative error, MAD of that error, n).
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


def _spectrum_errors(output: Path, truth: dict[int, dict[str, float]], ids: list[int]) -> dict[int, dict[str, float]]:
    """Error of the core metabolites of each dataset in the metric of the phantoms.

    The fit and the truth of a spectrum are each divided by their largest metabolite. Creatine is
    the total, as in the phantoms, and no fit is left out.
    """
    errors = {}
    for ds in ids:
        fit = {name: value for name, (value, _sd) in _fit_row(output / f"dataset{ds}").items()}
        if not fit or ds not in truth:
            continue
        total = _norm_name("Cr+PCr")
        errors[ds] = normalised_abs_errors(
            {**fit, "Cr": fit.get(total, 0.0)}, {**truth[ds], "Cr": truth[ds].get(total, 0.0)}, CORE
        )
    return errors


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
        ptcr = fit.get(_norm_name("Cr+PCr"), (math.nan, 999))[0]
        ttcr = tvals.get(_norm_name("Cr+PCr"), math.nan)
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

    spectrum_errors = _spectrum_errors(output, truth, ids)
    summary_rows: list[dict] = []
    for metab in CORE + EXTENDED + COMBINATIONS:
        pairs = per_metab.get(metab)
        if not pairs:
            continue
        maxnorm, med, _mad, n = _score_metabolite(pairs)
        summary_rows.append({
            "metabolite": metab, "n_scored": n,
            "max_norm_mae": f"{st.mean(e[metab] for e in spectrum_errors.values()):.4f}"
            if spectrum_errors and metab in CORE else "",
            "across_dataset_mae": f"{maxnorm:.4f}" if maxnorm == maxnorm else "",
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
        w = csv.DictWriter(fh, fieldnames=["metabolite", "n_scored", "max_norm_mae", "across_dataset_mae", "median_rel_err", "median_crlb", "tier"])
        w.writeheader(); w.writerows(summary_rows)

    report = _write_report(output, summary_rows, spectrum_errors, len(ids))
    print(f"fitchallenge: {len(ids)} datasets -> {report}")
    return report


def _write_report(
    output: Path, summary_rows: list[dict], spectrum_errors: dict[int, dict[str, float]], n_datasets: int
) -> Path:
    lines = [
        "# ISMRM 2016 fitting-challenge - ground-truth PRESS quantification",
        "",
        f"LCModel fit of the {n_datasets} synthetic short-TE PRESS datasets "
        "(`external/data-fitchallenge`, provided basis), scored against the published concentrations.",
        "",
        "- **max-norm MAE** is the metric of the phantoms: fit and truth of each spectrum are divided by "
        "their largest metabolite (of Cr+PCr, GABA, Gln, Glu and NAA). All fits count.",
        f"- **median rel err** is the median of the relative error of metab/tCr over the fits with CRLB <= {CRLB_GATE}%.",
        "- **across datasets** divides metab/tCr by its maximum over the datasets, with the same limit of the "
        "CRLB. A single failed fit sets this scale, so it is no measure of the typical error.",
        "",
    ]
    if spectrum_errors:
        per_spectrum = {ds: st.mean(errors.values()) for ds, errors in spectrum_errors.items()}
        worst = max(per_spectrum, key=per_spectrum.get)
        lines += [
            f"**Max-normalised MAE over {len(per_spectrum)} spectra and the five metabolites: "
            f"{st.mean(per_spectrum.values()):.3f}** (median over spectra {st.median(per_spectrum.values()):.3f}; "
            f"largest {per_spectrum[worst]:.3f}, dataset {worst}).",
            "",
        ]
    lines += ["| Metabolite | tier | n (CRLB) | max-norm MAE | median rel err | across datasets | median CRLB |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    for r in summary_rows:
        rel = f"{float(r['median_rel_err'])*100:.0f}%" if r["median_rel_err"] else "-"
        lines.append(f"| {r['metabolite']} | {r['tier']} | {r['n_scored']} | {r['max_norm_mae'] or '-'} "
                     f"| {rel} | {r['across_dataset_mae'] or '-'} | {r['median_crlb']}% |")
    lines.append("")
    report = output / "fitchallenge_report.md"
    report.write_text("\n".join(lines))
    return report
