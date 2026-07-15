from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from .raw_compare import (
    best_scalar,
    comparison_grid_metrics,
    complex_correlation,
    generated_raw_index,
    norm,
    parse_lcmodel_raw,
    relative_residual,
)
from .util import parse_float, path_for_publish, sha256_file


def mean(values: list[float]) -> float:
    finite = [value for value in values if not math.isnan(value)]
    return sum(finite) / len(finite) if finite else math.nan


def _manifest_arm_ids(run_root: Path) -> set[str] | None:
    manifest_path = run_root / "benchmark_matrix_manifest.json"
    if not manifest_path.is_file():
        return None
    manifest = json.loads(manifest_path.read_text())
    arm_ids = {
        str(row["arm_id"])
        for row in manifest.get("arms", [])
        if row.get("status", "ok") != "failed" and row.get("arm_id")
    }
    return arm_ids or None


def _arm_dirs(run_root: Path, requested: set[str] | None = None) -> dict[str, Path]:
    arms_root = run_root / "arms"
    if not arms_root.is_dir():
        raise FileNotFoundError(f"missing benchmark arms directory: {arms_root}")
    selected = requested or _manifest_arm_ids(run_root)
    out: dict[str, Path] = {}
    for path in sorted(arms_root.iterdir()):
        if not path.is_dir():
            continue
        if selected and path.name not in selected:
            continue
        out[path.name] = path
    return out


def _meta_label(meta: dict, fallback_arm_id: str) -> tuple[str, str]:
    return (
        str(meta.get("input_source") or meta.get("source") or fallback_arm_id),
        str(meta.get("preprocess_profile") or ""),
    )


def _compare_one(
    left_arm: str,
    right_arm: str,
    key: tuple[str, int, str],
    left_item: tuple[Path, dict],
    right_item: tuple[Path, dict],
) -> dict[str, str | int | float]:
    series, index, variant = key
    left_path, left_meta = left_item
    right_path, right_meta = right_item
    left_values = parse_lcmodel_raw(left_path)
    right_values = parse_lcmodel_raw(right_path)
    n = min(len(left_values), len(right_values))
    scale = best_scalar(left_values, right_values)
    left_source, left_preprocess = _meta_label(left_meta, left_arm)
    right_source, right_preprocess = _meta_label(right_meta, right_arm)
    return {
        "left_arm_id": left_arm,
        "right_arm_id": right_arm,
        "pair_id": f"{left_arm}__vs__{right_arm}",
        "series": series,
        "index": index,
        "variant": variant,
        "left_source": left_source,
        "right_source": right_source,
        "left_preprocess_profile": left_preprocess,
        "right_preprocess_profile": right_preprocess,
        "left_raw": path_for_publish(left_path),
        "right_raw": path_for_publish(right_path),
        "left_sha256": sha256_file(left_path),
        "right_sha256": sha256_file(right_path),
        "byte_identical": int(sha256_file(left_path) == sha256_file(right_path)),
        "left_points": len(left_values),
        "right_points": len(right_values),
        "matched_points": n,
        "left_norm": norm(left_values),
        "right_norm": norm(right_values),
        "norm_ratio_right_over_left": norm(right_values) / norm(left_values) if norm(left_values) else math.nan,
        "complex_correlation": complex_correlation(left_values, right_values),
        "least_squares_scale_real": scale.real,
        "least_squares_scale_imag": scale.imag,
        "relative_residual_after_scale": relative_residual(left_values, right_values, scale),
        **comparison_grid_metrics(left_values, right_values, {
            "nunfil": left_meta.get("nunfil", 0),
            "deltat": left_meta.get("deltat", 0.0),
            "hzpppm": left_meta.get("hzpppm", 0.0),
        }, {
            "nunfil": right_meta.get("nunfil", 0),
            "deltat": right_meta.get("deltat", 0.0),
            "hzpppm": right_meta.get("hzpppm", 0.0),
        }),
        "left_nunfil": left_meta.get("nunfil", ""),
        "right_nunfil": right_meta.get("nunfil", ""),
        "left_deltat": left_meta.get("deltat", ""),
        "right_deltat": right_meta.get("deltat", ""),
        "left_hzpppm": left_meta.get("hzpppm", ""),
        "right_hzpppm": right_meta.get("hzpppm", ""),
        "left_control_profile": left_meta.get("control_profile", ""),
        "right_control_profile": right_meta.get("control_profile", ""),
    }


DETAIL_FIELDS = [
    "left_arm_id",
    "right_arm_id",
    "pair_id",
    "series",
    "index",
    "variant",
    "left_source",
    "right_source",
    "left_preprocess_profile",
    "right_preprocess_profile",
    "left_raw",
    "right_raw",
    "left_sha256",
    "right_sha256",
    "byte_identical",
    "left_points",
    "right_points",
    "matched_points",
    "left_norm",
    "right_norm",
    "norm_ratio_right_over_left",
    "complex_correlation",
    "least_squares_scale_real",
    "least_squares_scale_imag",
    "relative_residual_after_scale",
    "comparison_grid_points",
    "comparison_grid_ppm_min",
    "comparison_grid_ppm_max",
    "comparison_grid_ppm_step",
    "comparison_complex_correlation",
    "comparison_relative_residual_after_scale",
    "comparison_least_squares_scale_real",
    "comparison_least_squares_scale_imag",
    "left_nunfil",
    "right_nunfil",
    "left_deltat",
    "right_deltat",
    "left_hzpppm",
    "right_hzpppm",
    "left_control_profile",
    "right_control_profile",
]


SUMMARY_FIELDS = [
    "left_arm_id",
    "right_arm_id",
    "pair_id",
    "variant",
    "matched",
    "byte_identical",
    "mean_norm_ratio_right_over_left",
    "mean_complex_correlation",
    "mean_relative_residual_after_scale",
    "mean_comparison_complex_correlation",
    "mean_comparison_relative_residual_after_scale",
    "left_source",
    "right_source",
    "left_preprocess_profile",
    "right_preprocess_profile",
]


def _summary_rows(rows: list[dict[str, str | int | float]]) -> list[dict[str, str | int | float]]:
    grouped: dict[tuple[str, str, str], list[dict[str, str | int | float]]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["left_arm_id"]), str(row["right_arm_id"]), str(row["variant"]))].append(row)

    out: list[dict[str, str | int | float]] = []
    for (left_arm, right_arm, variant), items in sorted(grouped.items()):
        first = items[0]
        out.append({
            "left_arm_id": left_arm,
            "right_arm_id": right_arm,
            "pair_id": f"{left_arm}__vs__{right_arm}",
            "variant": variant,
            "matched": len(items),
            "byte_identical": sum(int(row["byte_identical"]) for row in items),
            "mean_norm_ratio_right_over_left": mean([float(row["norm_ratio_right_over_left"]) for row in items]),
            "mean_complex_correlation": mean([float(row["complex_correlation"]) for row in items]),
            "mean_relative_residual_after_scale": mean([float(row["relative_residual_after_scale"]) for row in items]),
            "mean_comparison_complex_correlation": mean([float(row["comparison_complex_correlation"]) for row in items]),
            "mean_comparison_relative_residual_after_scale": mean([float(row["comparison_relative_residual_after_scale"]) for row in items]),
            "left_source": first["left_source"],
            "right_source": first["right_source"],
            "left_preprocess_profile": first["left_preprocess_profile"],
            "right_preprocess_profile": first["right_preprocess_profile"],
        })
    return out


def compare_pairwise_raw_matrix(
    run_root: Path,
    output_dir: Path,
    *,
    arms: set[str] | None = None,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    arm_dirs = _arm_dirs(run_root, requested=arms)
    indexes = {arm_id: generated_raw_index(path) for arm_id, path in arm_dirs.items()}
    rows: list[dict[str, str | int | float]] = []
    for left_arm, right_arm in combinations(sorted(indexes), 2):
        left = indexes[left_arm]
        right = indexes[right_arm]
        for key in sorted(set(left) & set(right)):
            rows.append(_compare_one(left_arm, right_arm, key, left[key], right[key]))

    detail_path = output_dir / "pairwise_raw_comparison.csv"
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=DETAIL_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    summary_path = output_dir / "pairwise_raw_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUMMARY_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(_summary_rows(rows))

    return output_dir


def load_pairwise_summary(path: Path) -> dict[tuple[str, str, str], dict[str, str]]:
    if not path.is_file():
        return {}
    with path.open(newline="") as handle:
        return {
            (row["left_arm_id"], row["right_arm_id"], row["variant"]): row
            for row in csv.DictReader(handle)
        }


def pairwise_metric(
    rows: dict[tuple[str, str, str], dict[str, str]],
    left: str,
    right: str,
    variant: str,
    metric: str,
) -> float:
    row = rows.get((left, right, variant))
    if row is None:
        row = rows.get((right, left, variant))
    if row is None:
        return math.nan
    return parse_float(row.get(metric, ""))
