from __future__ import annotations

import csv
import json
from pathlib import Path

from .benchmark_matrix import compare_ground_truth_matrix
from .collect import collect_tables
from .compare import mean, normalised_abs_errors
from .concentrations import complete_metabolite_dict, load_ground_truth_index
from .lcmodel import run_jobs
from .scanner_dat import prepare_scanner_raw_jobs
from .series_info import INFO_JSON_FILENAME, Stage1Config, load_series_info, resolve_stage1_config
from .util import METABOLITES, parse_float, target_metabolite


STAGE1_QUANT_VARIANT_OVERRIDES: list[tuple[str, dict[str, object]]] = [
    ("baseline", {}),
    # Stage-1 water-removal / OFF-referencing axes (new).
    ("no-water-removal", {"water_removal": False}),
    ("no-off-reference", {"reference_off": False}),
    ("no-water-no-ref", {"water_removal": False, "reference_off": False}),
    # Coil-combine and scaling / transform axes.
    ("coil-svd", {"coil_combine": "svd"}),
    ("coil-hybrid", {"coil_combine": "hybrid"}),
    ("scale-sample-max", {"raw_scale_mode": "sample-max"}),
    ("raw-identity", {"raw_transform": "identity"}),
]

# Stage-2 preprocessing profiles crossed with the stage-1 axes above. ECC-bearing
# profiles are now effective because the water reference is wired through for all
# coil-combine methods; keep the list short to bound the grid size.
STAGE1_GRID_PREPROCESS: tuple[str, ...] = ("none", "dat-realign-ecc", "dat-realign-full")

STAGE1_GRID_VARIANTS: tuple[str, ...] = ("off", "diff")


def merge_stage1_variant(base: Stage1Config, overrides: dict[str, object]) -> Stage1Config:
    payload = base.to_dict()
    payload.update(overrides)
    profile = str(payload.pop("profile"))
    edit_counter = payload.pop("edit_counter")
    return resolve_stage1_config(profile, {"edit_counter": edit_counter, **payload})


def stage1_quant_variants(base: Stage1Config) -> list[tuple[str, Stage1Config]]:
    return [
        (variant_id, merge_stage1_variant(base, overrides))
        for variant_id, overrides in STAGE1_QUANT_VARIANT_OVERRIDES
    ]


def _scanner_prediction_rows(long_csv: Path) -> list[dict[str, str | float | int]]:
    rows: list[dict[str, str | float | int]] = []
    with long_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            metab = target_metabolite(row["metabolite"])
            if metab not in METABOLITES:
                continue
            try:
                index = int(row["index"])
            except (TypeError, ValueError):
                continue
            rows.append({
                "series": row["series"],
                "index": index,
                "variant": row["variant"],
                "metabolite": metab,
                "lcmodel_concentration": parse_float(row["lcmodel_concentration"]),
            })
    return rows


def _attach_ground_truth(
    predictions: list[dict[str, str | float | int]],
    benchmark_root: Path,
) -> None:
    truth_index = load_ground_truth_index(benchmark_root)
    for row in predictions:
        truth = truth_index.get((str(row["series"]), int(row["index"])), {})
        gt = truth.get(str(row["metabolite"]))
        row["ground_truth"] = gt if gt is not None else ""


def variant_mae_for_series(
    detail_rows: list[dict[str, str | float | int]],
    *,
    series: str,
    variant: str,
) -> tuple[float, int]:
    grouped: dict[int, dict[str, float]] = {}
    truth_by_index: dict[int, dict[str, float]] = {}
    for row in detail_rows:
        if str(row.get("series")) != series:
            continue
        if str(row.get("variant")) != variant:
            continue
        index = int(row["index"])
        metab = str(row["metabolite"])
        grouped.setdefault(index, {})[metab] = float(row["lcmodel_concentration"])
        gt = row.get("ground_truth")
        if gt in ("", None):
            continue
        try:
            gt_value = float(gt)
        except (TypeError, ValueError):
            continue
        truth_by_index.setdefault(index, {})[metab] = gt_value

    per_spectrum: list[float] = []
    for index in sorted(grouped):
        if index not in truth_by_index:
            continue
        truth = truth_by_index[index]
        if not any(truth.values()):
            continue
        error = normalised_abs_errors(grouped[index], complete_metabolite_dict(truth))
        values = [error[metab] for metab in truth if metab in error]
        if values:
            per_spectrum.append(mean(values))
    if not per_spectrum:
        return float("nan"), 0
    return mean(per_spectrum), len(per_spectrum)


def diff_mae_for_series(
    detail_rows: list[dict[str, str | float | int]],
    *,
    series: str,
) -> tuple[float, int]:
    return variant_mae_for_series(detail_rows, series=series, variant="diff")


def run_stage1_quant_variant(
    benchmark_root: Path,
    basis_root: Path,
    lcmodel_binary: Path,
    output_root: Path,
    *,
    series: str,
    variant_id: str,
    stage1: Stage1Config,
    preprocess: str,
    control_profile: str,
    key: str,
    force: bool = False,
) -> dict[str, tuple[float, int]]:
    """Reconstruct + quantify one stage-1 config and score OFF and DIFF separately.

    Returns a mapping variant -> (mae, matched_spectra) for both "off" and "diff",
    so a caller can rank the two edit states independently.
    """
    label = f"{variant_id}__{preprocess}"
    jobs_root = output_root / "jobs" / series / label
    gt_dir = output_root / "ground-truth" / series / label
    prepare_scanner_raw_jobs(
        benchmark_root,
        basis_root,
        jobs_root,
        variant="both",
        control_profile=control_profile,
        key=key,
        preprocess=preprocess,
        stage1_override=stage1,
        series_filter={series},
    )
    run_jobs(jobs_root, lcmodel_binary, force=force)
    long_csv = jobs_root / "lcmodel_quantification_long.csv"
    collect_tables(jobs_root, long_csv)
    compare_ground_truth_matrix(benchmark_root, jobs_root, gt_dir)
    predictions = _scanner_prediction_rows(long_csv)
    _attach_ground_truth(predictions, benchmark_root)
    return {
        variant: variant_mae_for_series(predictions, series=series, variant=variant)
        for variant in STAGE1_GRID_VARIANTS
    }


def write_stage1_grid_summary(rows: list[dict[str, str | float | int]], output_path: Path) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "series",
        "variant_id",
        "preprocess_profile",
        "off_mae",
        "diff_mae",
        "combined_mae",
        "off_matched",
        "diff_matched",
        "stage1_profile",
        "coil_combine",
        "raw_scale",
        "raw_scale_mode",
        "raw_transform",
        "pair_transients",
        "water_removal",
        "reference_off",
        "off_rank_within_series",
        "diff_rank_within_series",
        "combined_rank_within_series",
        "off_is_winner",
        "diff_is_winner",
        "is_winner",
    ]
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return output_path


def apply_stage1_winner(benchmark_root: Path, series: str, stage1: Stage1Config) -> None:
    info_path = benchmark_root / series / INFO_JSON_FILENAME
    payload = json.loads(info_path.read_text())
    payload["stage1"] = stage1.to_dict()
    info_path.write_text(json.dumps(payload, indent=2) + "\n")


def _safe_mae(value: object) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return float("inf")
    return result if result == result else float("inf")  # NaN -> inf so it sorts last


def _combined_mae(row: dict[str, str | float | int]) -> float:
    off = _safe_mae(row.get("off_mae"))
    diff = _safe_mae(row.get("diff_mae"))
    # Require both edit states to have data: a config that quantified only one
    # variant must not win the combined (applicable) ranking on that half alone.
    if off == float("inf") or diff == float("inf"):
        return float("inf")
    return (off + diff) / 2.0


def rank_stage1_grid_rows(
    rows: list[dict[str, str | float | int]],
) -> list[dict[str, str | float | int]]:
    """Rank grid rows per series, scoring OFF and DIFF separately and combined.

    OFF and DIFF each get an independent rank so the two edit states can be
    diagnosed on their own. A combined rank (mean of the two MAEs) drives the
    single applicable stage-1 winner, since one reconstruction produces both.
    """
    by_series: dict[str, list[dict[str, str | float | int]]] = {}
    for row in rows:
        enriched = {**row, "combined_mae": _combined_mae(row)}
        by_series.setdefault(str(row["series"]), []).append(enriched)

    ranked: list[dict[str, str | float | int]] = []
    for _series, series_rows in sorted(by_series.items()):
        off_order = {id(r): i for i, r in enumerate(
            sorted(series_rows, key=lambda item: _safe_mae(item.get("off_mae"))), start=1)}
        diff_order = {id(r): i for i, r in enumerate(
            sorted(series_rows, key=lambda item: _safe_mae(item.get("diff_mae"))), start=1)}
        combined_order = {id(r): i for i, r in enumerate(
            sorted(series_rows, key=lambda item: _safe_mae(item.get("combined_mae"))), start=1)}
        for row in series_rows:
            off_rank = off_order[id(row)]
            diff_rank = diff_order[id(row)]
            combined_rank = combined_order[id(row)]
            ranked.append({
                **row,
                "off_rank_within_series": off_rank,
                "diff_rank_within_series": diff_rank,
                "combined_rank_within_series": combined_rank,
                "off_is_winner": int(off_rank == 1),
                "diff_is_winner": int(diff_rank == 1),
                "is_winner": int(combined_rank == 1),
            })
    return ranked


def load_series_stage1(benchmark_root: Path, series: str) -> Stage1Config:
    return load_series_info(benchmark_root / series, validate=False).stage1
