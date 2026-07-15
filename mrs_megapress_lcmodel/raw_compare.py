from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import numpy as np

from .archive import control_for_row, csv_rows, raw_for_control
from .util import sha256_file


CONTROL_FLOAT_RE = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)"


def parse_lcmodel_raw(path: Path) -> list[complex]:
    values: list[complex] = []
    in_header = False
    with path.open(errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            upper = line.upper()
            if upper.startswith("$NMID"):
                in_header = True
                continue
            if in_header:
                if upper.startswith("$END"):
                    in_header = False
                continue
            parts = line.replace("D", "E").split()
            if len(parts) < 2:
                continue
            try:
                values.append(complex(float(parts[0]), float(parts[1])))
            except ValueError:
                continue
    return values


def parse_control_timing(path: Path) -> dict[str, float | int]:
    text = path.read_text(errors="replace")
    out: dict[str, float | int] = {}
    for name in ("nunfil", "deltat", "hzpppm"):
        match = re.search(rf"\b{name}\s*=\s*{CONTROL_FLOAT_RE}", text, flags=re.I)
        if not match:
            continue
        value = float(match.group(1).replace("D", "E").replace("d", "E"))
        out[name] = int(round(value)) if name == "nunfil" else value
    return out


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def norm(values: list[complex]) -> float:
    return math.sqrt(sum(abs(value) ** 2 for value in values))


def complex_correlation(left: list[complex], right: list[complex]) -> float:
    n = min(len(left), len(right))
    if n < 2:
        return math.nan
    left = left[:n]
    right = right[:n]
    denom = math.sqrt(sum(abs(value) ** 2 for value in left) * sum(abs(value) ** 2 for value in right))
    if denom == 0:
        return math.nan
    return abs(sum(a.conjugate() * b for a, b in zip(left, right, strict=False))) / denom


def best_scalar(left: list[complex], right: list[complex]) -> complex:
    n = min(len(left), len(right))
    if n == 0:
        return complex(math.nan, math.nan)
    denom = sum(abs(value) ** 2 for value in right[:n])
    if denom == 0:
        return complex(math.nan, math.nan)
    return sum(a * b.conjugate() for a, b in zip(left[:n], right[:n], strict=False)) / denom


def relative_residual(left: list[complex], right: list[complex], scale: complex) -> float:
    n = min(len(left), len(right))
    if n == 0:
        return math.nan
    denom = norm(left[:n])
    if denom == 0:
        return math.nan
    return norm([a - scale * b for a, b in zip(left[:n], right[:n], strict=False)]) / denom


def _max_magnitude_normalise(values: np.ndarray) -> np.ndarray:
    max_magnitude = float(np.max(np.abs(values))) if values.size else 0.0
    return values / max_magnitude if max_magnitude > 0 else values


def _frequency_axis_ppm(npoints: int, deltat: float, hzpppm: float) -> np.ndarray:
    if npoints <= 0 or deltat <= 0 or hzpppm <= 0:
        return np.array([], dtype=float)
    return np.fft.fftshift(np.fft.fftfreq(npoints, d=deltat)) / hzpppm


def _frequency_spectrum(fid: list[complex]) -> np.ndarray:
    values = np.asarray(fid, dtype=np.complex128)
    return np.fft.fftshift(np.fft.fft(values))


def _interp_complex(x_new: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    order = np.argsort(x)
    x_sorted = x[order]
    y_sorted = y[order]
    return (
        np.interp(x_new, x_sorted, y_sorted.real)
        + 1j * np.interp(x_new, x_sorted, y_sorted.imag)
    )


def comparison_grid_metrics(
    left: list[complex],
    right: list[complex],
    left_meta: dict[str, float | int],
    right_meta: dict[str, float | int],
) -> dict[str, float | int]:
    grid_values = comparison_grid_values(left, right, left_meta, right_meta)
    if grid_values is None:
        left_deltat = float(left_meta.get("deltat", 0.0) or 0.0)
        right_deltat = float(right_meta.get("deltat", 0.0) or 0.0)
        left_hzpppm = float(left_meta.get("hzpppm", 0.0) or 0.0)
        right_hzpppm = float(right_meta.get("hzpppm", 0.0) or 0.0)
        left_axis = _frequency_axis_ppm(len(left), left_deltat, left_hzpppm)
        right_axis = _frequency_axis_ppm(len(right), right_deltat, right_hzpppm)
        ppm_min = max(float(np.min(left_axis)), float(np.min(right_axis))) if left_axis.size and right_axis.size else math.nan
        ppm_max = min(float(np.max(left_axis)), float(np.max(right_axis))) if left_axis.size and right_axis.size else math.nan
        left_step = float(np.median(np.abs(np.diff(np.sort(left_axis))))) if left_axis.size > 1 else math.nan
        right_step = float(np.median(np.abs(np.diff(np.sort(right_axis))))) if right_axis.size > 1 else math.nan
        ppm_step = max(left_step, right_step) if not (math.isnan(left_step) or math.isnan(right_step)) else math.nan
        return {
            "comparison_grid_points": 0,
            "comparison_grid_ppm_min": ppm_min,
            "comparison_grid_ppm_max": ppm_max,
            "comparison_grid_ppm_step": ppm_step,
            "comparison_complex_correlation": math.nan,
            "comparison_relative_residual_after_scale": math.nan,
            "comparison_least_squares_scale_real": math.nan,
            "comparison_least_squares_scale_imag": math.nan,
        }
    grid, left_values, right_values = grid_values
    left_list = [complex(value) for value in left_values]
    right_list = [complex(value) for value in right_values]
    scale = best_scalar(left_list, right_list)
    return {
        "comparison_grid_points": int(len(grid)),
        "comparison_grid_ppm_min": float(np.min(grid)),
        "comparison_grid_ppm_max": float(np.max(grid)),
        "comparison_grid_ppm_step": float(np.median(np.abs(np.diff(grid)))) if len(grid) > 1 else math.nan,
        "comparison_complex_correlation": complex_correlation(left_list, right_list),
        "comparison_relative_residual_after_scale": relative_residual(left_list, right_list, scale),
        "comparison_least_squares_scale_real": scale.real,
        "comparison_least_squares_scale_imag": scale.imag,
    }


def comparison_grid_values(
    left: list[complex],
    right: list[complex],
    left_meta: dict[str, float | int],
    right_meta: dict[str, float | int],
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    left_deltat = float(left_meta.get("deltat", 0.0) or 0.0)
    right_deltat = float(right_meta.get("deltat", 0.0) or 0.0)
    left_hzpppm = float(left_meta.get("hzpppm", 0.0) or 0.0)
    right_hzpppm = float(right_meta.get("hzpppm", 0.0) or 0.0)
    left_axis = _frequency_axis_ppm(len(left), left_deltat, left_hzpppm)
    right_axis = _frequency_axis_ppm(len(right), right_deltat, right_hzpppm)
    if left_axis.size < 2 or right_axis.size < 2:
        return None

    ppm_min = max(float(np.min(left_axis)), float(np.min(right_axis)))
    ppm_max = min(float(np.max(left_axis)), float(np.max(right_axis)))
    left_step = float(np.median(np.abs(np.diff(np.sort(left_axis)))))
    right_step = float(np.median(np.abs(np.diff(np.sort(right_axis)))))
    ppm_step = max(left_step, right_step)
    if ppm_step <= 0 or ppm_max <= ppm_min:
        return None

    grid = np.arange(ppm_min, ppm_max + ppm_step / 2.0, ppm_step)
    if len(grid) < 2:
        return None

    left_fft = _max_magnitude_normalise(_frequency_spectrum(left))
    right_fft = _max_magnitude_normalise(_frequency_spectrum(right))
    left_values = _max_magnitude_normalise(_interp_complex(grid, left_axis, left_fft))
    right_values = _max_magnitude_normalise(_interp_complex(grid, right_axis, right_fft))
    return grid, left_values, right_values


def archive_raw_index(archive_root: Path, raw_root: Path) -> dict[tuple[str, int, str], tuple[Path, dict[str, float | int]]]:
    out: dict[tuple[str, int, str], tuple[Path, dict[str, float | int]]] = {}
    for variant in ("off", "diff"):
        for row_id in csv_rows(archive_root, variant):
            parts = row_id.split("-")
            if len(parts) != 2:
                continue
            try:
                index = int(parts[1])
            except ValueError:
                continue
            control = control_for_row(archive_root / "control", row_id, variant)
            control_text = control.read_text(errors="replace")
            raw = raw_for_control(raw_root, control_text)
            out[(parts[0], index, variant)] = (raw, parse_control_timing(control))
    return out


def generated_raw_index(generated_root: Path) -> dict[tuple[str, int, str], tuple[Path, dict]]:
    out: dict[tuple[str, int, str], tuple[Path, dict]] = {}
    for meta_path in generated_root.rglob("meta.json"):
        meta = json.loads(meta_path.read_text())
        if meta.get("source") not in {"averaged_benchmark", "mrsnet_benchmark", "dicom", "scanner_dat", "archived_raw"}:
            continue
        variant = str(meta["variant"])
        try:
            key = (str(meta["series"]), int(meta["index"]) + 1, variant)
        except (KeyError, ValueError, TypeError):
            continue
        raw = meta_path.parent / "data.raw"
        if not raw.is_file() and meta.get("source") == "archived_raw" and meta.get("archived_raw"):
            raw = Path(str(meta["archived_raw"]))
        if raw.is_file():
            if not all(meta.get(name) for name in ("nunfil", "deltat", "hzpppm")):
                control = meta_path.parent / "control.file"
                if control.is_file():
                    meta = {**parse_control_timing(control), **meta}
            out[key] = (raw, meta)
    return out


def compare_raw_sources(
    archive_root: Path,
    raw_root: Path,
    generated_root: Path,
    output_dir: Path,
    *,
    series_aliases: dict[str, str] | None = None,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    archive = archive_raw_index(archive_root, raw_root)
    generated = generated_raw_index(generated_root)
    aliases = series_aliases or {}
    common: list[tuple[str, int, str, str]] = []
    for benchmark_series, index, variant in sorted(generated):
        archive_series = aliases.get(benchmark_series, benchmark_series)
        archive_key = (archive_series, index, variant)
        if archive_key in archive:
            common.append((benchmark_series, archive_series, index, variant))
    rows: list[dict[str, str | int | float]] = []
    for benchmark_series, archive_series, index, variant in common:
        archive_path, archive_meta = archive[(archive_series, index, variant)]
        generated_path, meta = generated[(benchmark_series, index, variant)]
        archive_values = parse_lcmodel_raw(archive_path)
        generated_values = parse_lcmodel_raw(generated_path)
        n = min(len(archive_values), len(generated_values))
        scale = best_scalar(archive_values, generated_values)
        rows.append({
            "series": benchmark_series,
            "archive_series": archive_series,
            "index": index,
            "variant": variant,
            "archive_raw": str(archive_path),
            "generated_raw": str(generated_path),
            "archive_sha256": sha256_file(archive_path),
            "generated_sha256": sha256_file(generated_path),
            "byte_identical": int(sha256_file(archive_path) == sha256_file(generated_path)),
            "archive_points": len(archive_values),
            "generated_points": len(generated_values),
            "matched_points": n,
            "archive_norm": norm(archive_values),
            "generated_norm": norm(generated_values),
            "norm_ratio_generated_over_archive": norm(generated_values) / norm(archive_values) if norm(archive_values) else math.nan,
            "complex_correlation": complex_correlation(archive_values, generated_values),
            "least_squares_scale_real": scale.real,
            "least_squares_scale_imag": scale.imag,
            "relative_residual_after_scale": relative_residual(archive_values, generated_values, scale),
            **comparison_grid_metrics(archive_values, generated_values, archive_meta, {
                "nunfil": meta.get("nunfil", 0),
                "deltat": meta.get("deltat", 0.0),
                "hzpppm": meta.get("hzpppm", 0.0),
            }),
            "generated_source": meta.get("source", ""),
            "generated_input_source": meta.get("input_source", ""),
            "generated_preprocess_profile": meta.get("preprocess_profile", ""),
            "generated_effective_preprocess_profile": meta.get("preprocess_effective_profile", ""),
            "generated_reconstruction_profile": meta.get("reconstruction_profile", ""),
            "generated_nunfil": meta.get("nunfil", ""),
            "generated_deltat": meta.get("deltat", ""),
            "generated_hzpppm": meta.get("hzpppm", ""),
            "generated_sample_rate": meta.get("sample_rate", ""),
            "generated_control_profile": meta.get("control_profile", ""),
        })

    detail_path = output_dir / "raw_source_comparison.csv"
    fieldnames = [
        "series",
        "archive_series",
        "index",
        "variant",
        "archive_raw",
        "generated_raw",
        "archive_sha256",
        "generated_sha256",
        "byte_identical",
        "archive_points",
        "generated_points",
        "matched_points",
        "archive_norm",
        "generated_norm",
        "norm_ratio_generated_over_archive",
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
        "generated_source",
        "generated_input_source",
        "generated_preprocess_profile",
        "generated_effective_preprocess_profile",
        "generated_reconstruction_profile",
        "generated_nunfil",
        "generated_deltat",
        "generated_hzpppm",
        "generated_sample_rate",
        "generated_control_profile",
    ]
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    summary_rows = []
    for variant in ("off", "diff"):
        variant_rows = [row for row in rows if row["variant"] == variant]
        summary_rows.append({
            "variant": variant,
            "matched": len(variant_rows),
            "byte_identical": sum(int(row["byte_identical"]) for row in variant_rows),
            "mean_norm_ratio_generated_over_archive": mean([float(row["norm_ratio_generated_over_archive"]) for row in variant_rows]),
            "mean_complex_correlation": mean([float(row["complex_correlation"]) for row in variant_rows]),
            "mean_relative_residual_after_scale": mean([float(row["relative_residual_after_scale"]) for row in variant_rows]),
            "mean_comparison_complex_correlation": mean([float(row["comparison_complex_correlation"]) for row in variant_rows]),
            "mean_comparison_relative_residual_after_scale": mean([float(row["comparison_relative_residual_after_scale"]) for row in variant_rows]),
        })
    summary_path = output_dir / "raw_source_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)

    series_summary_rows = _series_summary_rows(rows)
    series_summary_path = output_dir / "raw_source_by_series.csv"
    series_fields = list(series_summary_rows[0].keys()) if series_summary_rows else [
        "series", "variant", "matched", "byte_identical",
        "mean_complex_correlation", "mean_relative_residual_after_scale",
        "mean_comparison_complex_correlation", "mean_comparison_relative_residual_after_scale",
        "gate_corr_pass", "gate_residual_pass",
    ]
    with series_summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=series_fields)
        writer.writeheader()
        writer.writerows(series_summary_rows)
    return output_dir


def _series_summary_rows(rows: list[dict[str, str | int | float]]) -> list[dict[str, str | int | float]]:
    grouped: dict[tuple[str, str], list[dict[str, str | int | float]]] = {}
    for row in rows:
        grouped.setdefault((str(row["series"]), str(row["variant"])), []).append(row)
    summary: list[dict[str, str | int | float]] = []
    for (series, variant), series_rows in sorted(grouped.items()):
        summary.append({
            "series": series,
            "variant": variant,
            "matched": len(series_rows),
            "byte_identical": sum(int(row["byte_identical"]) for row in series_rows),
            "mean_complex_correlation": mean([float(row["complex_correlation"]) for row in series_rows]),
            "mean_relative_residual_after_scale": mean([float(row["relative_residual_after_scale"]) for row in series_rows]),
            "mean_comparison_complex_correlation": mean([float(row["comparison_complex_correlation"]) for row in series_rows]),
            "mean_comparison_relative_residual_after_scale": mean([float(row["comparison_relative_residual_after_scale"]) for row in series_rows]),
            "gate_corr_pass": int(mean([float(row["complex_correlation"]) for row in series_rows]) > 0.95),
            "gate_residual_pass": int(mean([float(row["relative_residual_after_scale"]) for row in series_rows]) < 0.15),
        })
    return summary


def compare_generated_raw_sources(left_root: Path, right_root: Path, output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    left = generated_raw_index(left_root)
    right = generated_raw_index(right_root)
    common = sorted(set(left) & set(right))
    rows: list[dict[str, str | int | float]] = []
    for series, index, variant in common:
        left_path, left_meta = left[(series, index, variant)]
        right_path, right_meta = right[(series, index, variant)]
        left_values = parse_lcmodel_raw(left_path)
        right_values = parse_lcmodel_raw(right_path)
        n = min(len(left_values), len(right_values))
        scale = best_scalar(left_values, right_values)
        rows.append({
            "series": series,
            "index": index,
            "variant": variant,
            "left_raw": str(left_path),
            "right_raw": str(right_path),
            "left_source": left_meta.get("source", ""),
            "right_source": right_meta.get("source", ""),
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
        })

    detail_path = output_dir / "generated_raw_source_comparison.csv"
    fieldnames = [
        "series",
        "index",
        "variant",
        "left_raw",
        "right_raw",
        "left_source",
        "right_source",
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
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    summary_rows = []
    for variant in ("off", "diff"):
        variant_rows = [row for row in rows if row["variant"] == variant]
        summary_rows.append({
            "variant": variant,
            "matched": len(variant_rows),
            "byte_identical": sum(int(row["byte_identical"]) for row in variant_rows),
            "mean_norm_ratio_right_over_left": mean([float(row["norm_ratio_right_over_left"]) for row in variant_rows]),
            "mean_complex_correlation": mean([float(row["complex_correlation"]) for row in variant_rows]),
            "mean_relative_residual_after_scale": mean([float(row["relative_residual_after_scale"]) for row in variant_rows]),
            "mean_comparison_complex_correlation": mean([float(row["comparison_complex_correlation"]) for row in variant_rows]),
            "mean_comparison_relative_residual_after_scale": mean([float(row["comparison_relative_residual_after_scale"]) for row in variant_rows]),
        })
    summary_path = output_dir / "generated_raw_source_summary.csv"
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)
    return output_dir
