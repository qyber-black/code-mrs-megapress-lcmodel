from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np

from .inventory import scanner_dat_inventory
from .raw_compare import (
    archive_raw_index,
    best_scalar,
    complex_correlation,
    generated_raw_index,
    norm,
    parse_lcmodel_raw,
    relative_residual,
)
from .scanner_dat import (
    RAW_TRANSFORMS,
    coil_weights_from_svd,
    coil_weights_from_water,
    combine_coils,
    read_twix_data,
    select_edit_state_counter,
    transform_fid,
)


def _mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def scanner_edit_candidates(
    edit_dat: Path,
    water_reference_dat: Path | None,
    coil_combine: str,
    raw_transform: str,
    raw_scale: float,
) -> tuple[dict[str, list[complex]], dict[str, object]]:
    edit_data, edit_meta = read_twix_data(edit_dat)
    water_meta = {}
    if water_reference_dat and water_reference_dat.is_file() and coil_combine == "water":
        water_data, water_meta = read_twix_data(water_reference_dat, require_acquisition_metadata=False)
        weights = coil_weights_from_water(water_data)
        weight_source = "water"
    elif coil_combine in {"water", "svd"}:
        weights = coil_weights_from_svd(edit_data)
        weight_source = "svd"
    else:
        raise ValueError(f"Unknown coil-combine method: {coil_combine}")

    combined = combine_coils(edit_data, weights)
    counter_name, edit_counter = select_edit_state_counter(edit_meta.pop("_counters"))
    state_values = sorted(set(edit_counter.tolist()))
    if len(state_values) != 2:
        raise RuntimeError(f"Expected two edit states in {edit_dat}; found {state_values}")
    state0_mask = edit_counter == state_values[0]
    state1_mask = edit_counter == state_values[1]
    state0 = combined[:, state0_mask].mean(axis=1)
    state1 = combined[:, state1_mask].mean(axis=1)
    candidates = {
        "state0": state0,
        "state1": state1,
        "state1_minus_state0": state1 - state0,
        "state0_minus_state1": state0 - state1,
    }
    candidates = {
        name: list((transform_fid(fid, raw_transform) * raw_scale).astype(np.complex128))
        for name, fid in candidates.items()
    }
    meta = {
        "edit_state_counter": counter_name,
        "state0_value": state_values[0],
        "state1_value": state_values[1],
        "state0_averages": int(np.sum(state0_mask)),
        "state1_averages": int(np.sum(state1_mask)),
        "coil_weight_source": weight_source,
        "raw_transform": raw_transform,
        "raw_scale": float(raw_scale),
        "edit_nonfinite_values_replaced": edit_meta.get("nonfinite_values_replaced", 0),
        "water_nonfinite_values_replaced": water_meta.get("nonfinite_values_replaced", 0),
    }
    return candidates, meta


def _compare_candidate(
    target_values: list[complex],
    candidate_values: list[complex],
) -> dict[str, float]:
    scale = best_scalar(target_values, candidate_values)
    return {
        "target_norm": norm(target_values),
        "candidate_norm": norm(candidate_values),
        "norm_ratio_candidate_over_target": norm(candidate_values) / norm(target_values) if norm(target_values) else math.nan,
        "complex_correlation": complex_correlation(target_values, candidate_values),
        "least_squares_scale_real": scale.real,
        "least_squares_scale_imag": scale.imag,
        "relative_residual_after_scale": relative_residual(target_values, candidate_values, scale),
    }


def diagnose_scanner_edit_states(
    benchmark_root: Path,
    output_dir: Path,
    archive_root: Path | None = None,
    archive_raw_root: Path | None = None,
    generated_root: Path | None = None,
    coil_combine: str = "water",
    raw_transform: str = "conjugate",
    raw_scale: float = 1.0,
    limit: int = 0,
) -> Path:
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown scanner RAW transform: {raw_transform}")
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if limit > 0:
        rows = rows[:limit]

    targets: dict[str, dict[tuple[str, int, str], Path | tuple[Path, dict]]] = {}
    if archive_root is not None and archive_raw_root is not None:
        targets["archive"] = archive_raw_index(archive_root, archive_raw_root)
    if generated_root is not None:
        targets["generated"] = generated_raw_index(generated_root)

    detail_rows: list[dict[str, object]] = []
    for row in rows:
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        candidates, meta = scanner_edit_candidates(
            edit_dat,
            water_reference,
            coil_combine=coil_combine,
            raw_transform=raw_transform,
            raw_scale=raw_scale,
        )
        for target_name, target_index in targets.items():
            for variant, candidate_names in {
                "off": ("state0", "state1"),
                "diff": ("state1_minus_state0", "state0_minus_state1"),
            }.items():
                key = (row["series"], int(row["index"]) + 1, variant)
                target_entry = target_index.get(key)
                if target_entry is None:
                    continue
                target_path = target_entry[0] if isinstance(target_entry, tuple) else target_entry
                target_values = parse_lcmodel_raw(target_path)
                for candidate_name in candidate_names:
                    metrics = _compare_candidate(target_values, candidates[candidate_name])
                    detail_rows.append({
                        "target": target_name,
                        "series": row["series"],
                        "index": int(row["index"]) + 1,
                        "sample": row["sample"],
                        "variant": variant,
                        "candidate": candidate_name,
                        "target_raw": str(target_path),
                        "edit_dat": str(edit_dat),
                        **meta,
                        **metrics,
                    })

    detail_path = output_dir / "scanner_edit_state_diagnostics.csv"
    fieldnames = [
        "target",
        "series",
        "index",
        "sample",
        "variant",
        "candidate",
        "target_raw",
        "edit_dat",
        "edit_state_counter",
        "state0_value",
        "state1_value",
        "state0_averages",
        "state1_averages",
        "coil_weight_source",
        "raw_transform",
        "raw_scale",
        "edit_nonfinite_values_replaced",
        "water_nonfinite_values_replaced",
        "target_norm",
        "candidate_norm",
        "norm_ratio_candidate_over_target",
        "complex_correlation",
        "least_squares_scale_real",
        "least_squares_scale_imag",
        "relative_residual_after_scale",
    ]
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(detail_rows)

    summary_rows = []
    groups = sorted({(row["target"], row["variant"], row["candidate"]) for row in detail_rows})
    for target, variant, candidate in groups:
        group_rows = [
            row for row in detail_rows
            if row["target"] == target and row["variant"] == variant and row["candidate"] == candidate
        ]
        summary_rows.append({
            "target": target,
            "variant": variant,
            "candidate": candidate,
            "matched": len(group_rows),
            "mean_norm_ratio_candidate_over_target": _mean([float(row["norm_ratio_candidate_over_target"]) for row in group_rows]),
            "mean_complex_correlation": _mean([float(row["complex_correlation"]) for row in group_rows]),
            "mean_relative_residual_after_scale": _mean([float(row["relative_residual_after_scale"]) for row in group_rows]),
        })
    summary_path = output_dir / "scanner_edit_state_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "target",
            "variant",
            "candidate",
            "matched",
            "mean_norm_ratio_candidate_over_target",
            "mean_complex_correlation",
            "mean_relative_residual_after_scale",
        ])
        writer.writeheader()
        writer.writerows(summary_rows)
    return output_dir
