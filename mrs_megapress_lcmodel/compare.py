from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

from .util import ALL_METABOLITES, METABOLITES, parse_float, target_metabolite


def load_archive_csv(archive_root: Path, variant: str) -> dict[str, dict[str, float]]:
    path = archive_root / ("LCM_DIFF_ALL.csv" if variant == "diff" else "LCM_OFF_ALL.csv")
    out: dict[str, dict[str, float]] = {}
    with path.open(newline="") as handle:
        for raw in csv.DictReader(handle):
            row = {k.strip(): v for k, v in raw.items()}
            row_id = row["Row"].strip()
            if variant == "off":
                row_id = row_id.removesuffix("-EDIT")
            out[row_id] = {metab: parse_float(row.get(metab, "0")) for metab in METABOLITES}
    return out


def load_long_csv(path: Path, variant: str) -> dict[str, dict[str, float]]:
    out: dict[str, dict[str, float]] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row["variant"] != variant:
                continue
            row_id = row["id"]
            metab = target_metabolite(row["metabolite"])
            if metab not in METABOLITES:
                continue
            out.setdefault(row_id, {})[metab] = parse_float(row["lcmodel_concentration"])
    return {row_id: {metab: values.get(metab, 0.0) for metab in METABOLITES} for row_id, values in out.items()}


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def compare_variant(label: str, old: dict[str, dict[str, float]], new: dict[str, dict[str, float]]) -> list[dict[str, float | int | str]]:
    common = sorted(set(old) & set(new))
    rows: list[dict[str, float | int | str]] = []
    for metab in METABOLITES:
        deltas = [new[row_id][metab] - old[row_id][metab] for row_id in common]
        abs_deltas = [abs(value) for value in deltas]
        rows.append({
            "variant": label,
            "metabolite": metab,
            "matched": len(common),
            "mean_abs_delta": mean(abs_deltas),
            "max_abs_delta": max(abs_deltas) if abs_deltas else math.nan,
            "mean_delta": mean(deltas),
        })
    return rows


def compare_archive(archive_root: Path, long_csv: Path, output: Path) -> Path:
    rows = []
    for variant in ("off", "diff"):
        rows.extend(compare_variant(variant, load_archive_csv(archive_root, variant), load_long_csv(long_csv, variant)))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        fieldnames = ["variant", "metabolite", "matched", "mean_abs_delta", "max_abs_delta", "mean_delta"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return output


def load_archived_by_series_index(archive_root: Path, variant: str) -> dict[tuple[str, int], dict[str, float]]:
    path = archive_root / ("LCM_DIFF_ALL.csv" if variant == "diff" else "LCM_OFF_ALL.csv")
    out: dict[tuple[str, int], dict[str, float]] = {}
    with path.open(newline="") as handle:
        for raw in csv.DictReader(handle):
            row = {k.strip(): v for k, v in raw.items()}
            row_id = row["Row"].strip()
            if variant == "off":
                row_id = row_id.removesuffix("-EDIT")
            parts = row_id.split("-")
            if len(parts) != 2:
                continue
            try:
                key = (parts[0], int(parts[1]))
            except ValueError:
                continue
            out[key] = {metab: parse_float(row.get(metab, "0")) for metab in METABOLITES}
    return out


def load_benchmark_long(path: Path, variant: str) -> tuple[dict[tuple[str, int], dict[str, float]], dict[tuple[str, int], dict[str, float]]]:
    predicted: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
    truth: dict[tuple[str, int], dict[str, float]] = defaultdict(dict)
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row["variant"] != variant:
                continue
            metab = target_metabolite(row["metabolite"])
            if metab not in METABOLITES:
                continue
            try:
                key = (row["series"], int(row["index"]) + 1)
            except ValueError:
                continue
            predicted[key][metab] = parse_float(row["lcmodel_concentration"])
            gt = row.get("ground_truth") or row.get("ground_truth_base_metabolite")
            if gt not in (None, ""):
                truth[key][metab] = parse_float(gt)
    predicted_full = {key: {metab: values.get(metab, 0.0) for metab in METABOLITES} for key, values in predicted.items()}
    truth_full = {key: {metab: values.get(metab, 0.0) for metab in METABOLITES} for key, values in truth.items()}
    return predicted_full, truth_full


def pearson(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 2:
        return math.nan
    mean_x = mean(xs)
    mean_y = mean(ys)
    dx = [x - mean_x for x in xs]
    dy = [y - mean_y for y in ys]
    denom = math.sqrt(sum(x * x for x in dx) * sum(y * y for y in dy))
    if denom == 0:
        return math.nan
    return sum(x * y for x, y in zip(dx, dy, strict=False)) / denom


def median(values: list[float]) -> float:
    if not values:
        return math.nan
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[mid]
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def normalised_abs_errors(
    pred: dict[str, float],
    truth: dict[str, float],
    metabolites: list[str] | None = None,
) -> dict[str, float]:
    """Max-normalised absolute concentration error per metabolite.

    ``metabolites`` selects the comparison set and the max-normalisation basis. Defaults
    to the core 5 (``METABOLITES``); pass a per-series set (e.g. the series' ground-truth
    keys, which for gel phantoms include mI/Tau) to score extra metabolites without
    affecting the 5-metabolite series.
    """
    metabs = metabolites if metabolites is not None else METABOLITES
    pred_vals = [pred.get(m, 0.0) for m in metabs]
    truth_vals = [truth.get(m, 0.0) for m in metabs]
    pred_scale = max(pred_vals) if pred_vals and max(pred_vals) > 0 else 1.0
    truth_scale = max(truth_vals) if truth_vals and max(truth_vals) > 0 else 1.0
    return {m: abs(pred.get(m, 0.0) / pred_scale - truth.get(m, 0.0) / truth_scale) for m in metabs}


def max_normalised(values: dict[str, float]) -> dict[str, float]:
    scale = max(values.values()) if values and max(values.values()) > 0 else 1.0
    return {metab: values.get(metab, 0.0) / scale for metab in METABOLITES}


# Secondary, more-robust metrics (item 5). The primary metric max-normalises each
# spectrum by its largest metabolite, so a single failed/blown-up component drags the
# whole spectrum. These two views separate "measurable" from "accurate":
#   - %SD gating: drop metabolite reads LCModel itself flags as unreliable (high %SD,
#     e.g. the 999% "not determined"), and report how many were dropped.
#   - reference-ratio error: metabolite/reference ratio vs the same truth ratio, which
#     is scale-free and does not collapse when one component blows up. Reference is Cr
#     for the edit-OFF spectrum and NAA for the edited DIFF spectrum.
DEFAULT_SD_GATE = 50
REFERENCE_METABOLITE = {"off": "Cr", "diff": "NAA"}


def reference_ratio_errors(
    pred: dict[str, float], truth: dict[str, float], reference: str
) -> dict[str, float]:
    pred_ref = pred.get(reference, 0.0)
    truth_ref = truth.get(reference, 0.0)
    out: dict[str, float] = {}
    for metab in METABOLITES:
        if metab == reference:
            continue
        pred_ratio = pred.get(metab, 0.0) / pred_ref if pred_ref > 0 else math.nan
        truth_ratio = truth.get(metab, 0.0) / truth_ref if truth_ref > 0 else math.nan
        if math.isnan(pred_ratio) or math.isnan(truth_ratio):
            out[metab] = math.nan
        else:
            out[metab] = abs(pred_ratio - truth_ratio)
    return out


def _finite_mean(values: list[float]) -> float:
    finite = [v for v in values if not math.isnan(v)]
    return mean(finite) if finite else math.nan


def per_metabolite_metrics_from_long(
    long_csv: Path, *, sd_gate: int = DEFAULT_SD_GATE
) -> list[dict[str, str | float | int]]:
    """Per-(series, variant, metabolite) quality for ALL metabolites, not just GABA.

    For each metabolite reports, within a series: the count, the %SD-measured fraction,
    the Pearson correlation of predicted vs ground-truth concentration across the
    titration (only meaningful where truth varies; NaN otherwise), and the mean
    reference-ratio error (metabolite/Cr for OFF, metabolite/NAA for DIFF - scale-free).
    This is the all-metabolite companion to the GABA-focused secondary summary.
    """
    # (series, variant, metab) -> list of (pred, sd, truth); plus per-spectrum refs
    cells: dict[tuple[str, str, str], list[tuple[float, float, float]]] = defaultdict(list)
    refs: dict[tuple[str, str, str], float] = {}
    truth_refs: dict[tuple[str, str, str], float] = {}
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row.get("metabolite", ""))
            if metab not in ALL_METABOLITES:
                continue
            series = row.get("series", "")
            variant = row.get("variant", "")
            index = row.get("index", "")
            pred = parse_float(row.get("lcmodel_concentration"))
            sd = parse_float(row.get("sd_percent"))
            gt_raw = row.get("ground_truth") or row.get("ground_truth_base_metabolite") or ""
            truth = parse_float(gt_raw) if gt_raw not in ("", None) else math.nan
            cells[(series, variant, metab)].append((pred, sd, truth))
            reference = REFERENCE_METABOLITE.get(variant, "Cr")
            if metab == reference:
                refs[(series, variant, index)] = pred
                truth_refs[(series, variant, index)] = truth

    # re-read to compute per-spectrum reference ratios keyed on the same (series,variant,index)
    ratio_errors: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row.get("metabolite", ""))
            if metab not in ALL_METABOLITES:
                continue
            series = row.get("series", "")
            variant = row.get("variant", "")
            index = row.get("index", "")
            reference = REFERENCE_METABOLITE.get(variant, "Cr")
            if metab == reference:
                continue
            pred_ref = refs.get((series, variant, index), 0.0)
            truth_ref = truth_refs.get((series, variant, index), math.nan)
            if pred_ref <= 0 or math.isnan(truth_ref) or truth_ref <= 0:
                continue
            pred = parse_float(row.get("lcmodel_concentration"))
            gt_raw = row.get("ground_truth") or row.get("ground_truth_base_metabolite") or ""
            if gt_raw in ("", None):
                continue
            truth = parse_float(gt_raw)
            ratio_errors[(series, variant, metab)].append(abs(pred / pred_ref - truth / truth_ref))

    rows: list[dict[str, str | float | int]] = []
    for (series, variant, metab), values in sorted(cells.items()):
        with_truth = [(p, sd, t) for p, sd, t in values if not math.isnan(t)]
        n = len(with_truth)
        measured = sum(1 for _p, sd, _t in with_truth if sd <= sd_gate)
        truths = [t for _p, _sd, t in with_truth]
        preds = [p for p, _sd, _t in with_truth]
        r = pearson(truths, preds) if len(set(truths)) >= 3 else math.nan
        rows.append({
            "series": series,
            "variant": variant,
            "metabolite": metab,
            "n_truth": n,
            "measured": measured,
            "measured_fraction": (measured / n) if n else math.nan,
            "truth_varies": int(len(set(truths)) >= 3),
            "pearson_r": r,
            "reference_ratio_mae": _finite_mean(ratio_errors.get((series, variant, metab), [])),
        })
    return rows


def write_per_metabolite_metric_summary(
    long_csv: Path, output: Path, *, sd_gate: int = DEFAULT_SD_GATE
) -> Path:
    rows = per_metabolite_metrics_from_long(long_csv, sd_gate=sd_gate)
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "series", "variant", "metabolite", "n_truth", "measured",
        "measured_fraction", "truth_varies", "pearson_r", "reference_ratio_mae",
    ]
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return output


def secondary_metrics_from_long(
    long_csv: Path, *, sd_gate: int = DEFAULT_SD_GATE
) -> list[dict[str, str | float | int]]:
    """Compute %SD-gated GABA accuracy and reference-ratio errors from a long CSV.

    Groups predictions by (series, variant, spectrum) using the per-row ``ground_truth``
    column, then aggregates per (series, variant). Returns one row per group.
    """
    # (series, variant, index) -> {metab: (conc, sd, truth)}
    spectra: dict[tuple[str, str, str], dict[str, tuple[float, float, float]]] = defaultdict(dict)
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row.get("metabolite", ""))
            if metab not in METABOLITES:
                continue
            key = (row.get("series", ""), row.get("variant", ""), row.get("index", ""))
            gt_raw = row.get("ground_truth") or row.get("ground_truth_base_metabolite") or ""
            truth = parse_float(gt_raw) if gt_raw not in ("", None) else math.nan
            spectra[key][metab] = (
                parse_float(row.get("lcmodel_concentration")),
                parse_float(row.get("sd_percent")),
                truth,
            )

    grouped: dict[tuple[str, str], list[dict[str, tuple[float, float, float]]]] = defaultdict(list)
    for (series, variant, _index), metabs in spectra.items():
        grouped[(series, variant)].append(metabs)

    summary: list[dict[str, str | float | int]] = []
    for (series, variant), spectrum_list in sorted(grouped.items()):
        reference = REFERENCE_METABOLITE.get(variant, "Cr")
        gaba_nmae: list[float] = []
        gaba_nmae_gated: list[float] = []
        gaba_ref_ratio: list[float] = []
        overall_ref_ratio: list[float] = []
        gaba_truth_count = 0
        gaba_measured_count = 0
        for metabs in spectrum_list:
            pred = {m: v[0] for m, v in metabs.items()}
            sd = {m: v[1] for m, v in metabs.items()}
            truth = {m: v[2] for m, v in metabs.items() if not math.isnan(v[2])}
            if not truth or not any(truth.values()):
                continue
            errors = normalised_abs_errors(pred, {m: truth.get(m, 0.0) for m in METABOLITES})
            ratio_errors = reference_ratio_errors(pred, truth, reference)
            if "GABA" in truth:
                gaba_truth_count += 1
                gaba_nmae.append(errors["GABA"])
                if sd.get("GABA", 999.0) <= sd_gate:
                    gaba_measured_count += 1
                    gaba_nmae_gated.append(errors["GABA"])
                    # Reference-ratio GABA accuracy is reported over measured spectra only:
                    # an unmeasurable GABA (pred ~0, %SD 999) is not a quantification error.
                    if not math.isnan(ratio_errors.get("GABA", math.nan)):
                        gaba_ref_ratio.append(ratio_errors["GABA"])
            spectrum_ratio = _finite_mean([ratio_errors[m] for m in ratio_errors])
            if not math.isnan(spectrum_ratio):
                overall_ref_ratio.append(spectrum_ratio)
        summary.append({
            "series": series,
            "variant": variant,
            "reference_metabolite": reference,
            "sd_gate": sd_gate,
            "n_spectra": len(spectrum_list),
            "gaba_truth_spectra": gaba_truth_count,
            "gaba_measured_spectra": gaba_measured_count,
            "gaba_measured_fraction": (gaba_measured_count / gaba_truth_count) if gaba_truth_count else math.nan,
            "gaba_nmae": _finite_mean(gaba_nmae),
            "gaba_nmae_sd_gated": _finite_mean(gaba_nmae_gated),
            "gaba_reference_ratio_mae": _finite_mean(gaba_ref_ratio),
            "overall_reference_ratio_mae": _finite_mean(overall_ref_ratio),
        })
    return summary


def write_secondary_metric_summary(
    long_csv: Path, output: Path, *, sd_gate: int = DEFAULT_SD_GATE
) -> Path:
    rows = secondary_metrics_from_long(long_csv, sd_gate=sd_gate)
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "series",
        "variant",
        "reference_metabolite",
        "sd_gate",
        "n_spectra",
        "gaba_truth_spectra",
        "gaba_measured_spectra",
        "gaba_measured_fraction",
        "gaba_nmae",
        "gaba_nmae_sd_gated",
        "gaba_reference_ratio_mae",
        "overall_reference_ratio_mae",
    ]
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return output


def compare_benchmark(archive_root: Path, long_csv: Path, output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    delta_rows: list[dict[str, float | int | str]] = []
    relative_delta_rows: list[dict[str, float | int | str]] = []
    truth_rows: list[dict[str, float | int | str]] = []
    archived_truth_rows: list[dict[str, float | int | str]] = []
    for variant in ("off", "diff"):
        archived = load_archived_by_series_index(archive_root, variant)
        regenerated, truth = load_benchmark_long(long_csv, variant)
        common = sorted(set(archived) & set(regenerated))
        for metab in METABOLITES:
            old_values = [archived[key][metab] for key in common]
            new_values = [regenerated[key][metab] for key in common]
            deltas = [new - old for old, new in zip(old_values, new_values, strict=False)]
            ratios = [new / old for old, new in zip(old_values, new_values, strict=False) if old != 0]
            delta_rows.append({
                "variant": variant,
                "metabolite": metab,
                "matched": len(common),
                "archived_mean": mean(old_values),
                "regenerated_mean": mean(new_values),
                "mean_abs_delta": mean([abs(value) for value in deltas]),
                "max_abs_delta": max([abs(value) for value in deltas]) if deltas else math.nan,
                "median_ratio": median(ratios),
                "pearson_r": pearson(old_values, new_values),
            })
        archived_relative = {key: max_normalised(archived[key]) for key in common}
        regenerated_relative = {key: max_normalised(regenerated[key]) for key in common}
        for metab in METABOLITES:
            old_values = [archived_relative[key][metab] for key in common]
            new_values = [regenerated_relative[key][metab] for key in common]
            deltas = [new - old for old, new in zip(old_values, new_values, strict=False)]
            relative_delta_rows.append({
                "variant": variant,
                "metabolite": metab,
                "matched": len(common),
                "archived_relative_mean": mean(old_values),
                "regenerated_relative_mean": mean(new_values),
                "mean_max_normalised_abs_delta": mean([abs(value) for value in deltas]),
                "max_max_normalised_abs_delta": max([abs(value) for value in deltas]) if deltas else math.nan,
                "pearson_r": pearson(old_values, new_values),
            })
        relative_overall = [
            mean([abs(regenerated_relative[key][metab] - archived_relative[key][metab]) for metab in METABOLITES])
            for key in common
        ]
        relative_delta_rows.append({
            "variant": variant,
            "metabolite": "overall",
            "matched": len(common),
            "archived_relative_mean": math.nan,
            "regenerated_relative_mean": math.nan,
            "mean_max_normalised_abs_delta": mean(relative_overall),
            "max_max_normalised_abs_delta": max(relative_overall) if relative_overall else math.nan,
            "pearson_r": math.nan,
        })
        truth_common = sorted(set(regenerated) & set(truth))
        errors = [normalised_abs_errors(regenerated[key], truth[key]) for key in truth_common]
        for metab in METABOLITES:
            values = [row[metab] for row in errors]
            truth_rows.append({
                "variant": variant,
                "metabolite": metab,
                "matched": len(truth_common),
                "mean_max_normalised_abs_error": mean(values),
                "max_max_normalised_abs_error": max(values) if values else math.nan,
            })
        overall = [mean([row[metab] for metab in METABOLITES]) for row in errors]
        truth_rows.append({
            "variant": variant,
            "metabolite": "overall",
            "matched": len(truth_common),
            "mean_max_normalised_abs_error": mean(overall),
            "max_max_normalised_abs_error": max(overall) if overall else math.nan,
        })
        archived_truth_common = sorted(set(archived) & set(truth))
        archived_errors = [normalised_abs_errors(archived[key], truth[key]) for key in archived_truth_common]
        for metab in METABOLITES:
            values = [row[metab] for row in archived_errors]
            archived_truth_rows.append({
                "variant": variant,
                "metabolite": metab,
                "matched": len(archived_truth_common),
                "mean_max_normalised_abs_error": mean(values),
                "max_max_normalised_abs_error": max(values) if values else math.nan,
            })
        archived_overall = [mean([row[metab] for metab in METABOLITES]) for row in archived_errors]
        archived_truth_rows.append({
            "variant": variant,
            "metabolite": "overall",
            "matched": len(archived_truth_common),
            "mean_max_normalised_abs_error": mean(archived_overall),
            "max_max_normalised_abs_error": max(archived_overall) if archived_overall else math.nan,
        })

    delta_path = output_dir / "archived_delta_summary.csv"
    with delta_path.open("w", newline="") as handle:
        fieldnames = [
            "variant",
            "metabolite",
            "matched",
            "archived_mean",
            "regenerated_mean",
            "mean_abs_delta",
            "max_abs_delta",
            "median_ratio",
            "pearson_r",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(delta_rows)

    relative_delta_path = output_dir / "archived_relative_delta_summary.csv"
    with relative_delta_path.open("w", newline="") as handle:
        fieldnames = [
            "variant",
            "metabolite",
            "matched",
            "archived_relative_mean",
            "regenerated_relative_mean",
            "mean_max_normalised_abs_delta",
            "max_max_normalised_abs_delta",
            "pearson_r",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(relative_delta_rows)

    truth_path = output_dir / "ground_truth_mae_summary.csv"
    with truth_path.open("w", newline="") as handle:
        fieldnames = [
            "variant",
            "metabolite",
            "matched",
            "mean_max_normalised_abs_error",
            "max_max_normalised_abs_error",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(truth_rows)
    archived_truth_path = output_dir / "archived_ground_truth_mae_summary.csv"
    with archived_truth_path.open("w", newline="") as handle:
        fieldnames = [
            "variant",
            "metabolite",
            "matched",
            "mean_max_normalised_abs_error",
            "max_max_normalised_abs_error",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(archived_truth_rows)
    return output_dir
