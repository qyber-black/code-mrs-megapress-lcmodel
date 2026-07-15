from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from .benchmark_matrix import parse_float
from .series_info import (
    INFO_JSON_FILENAME,
    QUANT_INPUT_SOURCES,
    QUANT_VARIANTS,
    QuantSourceConfig,
    merge_quant_config_into_info_dict,
)


def _row_mae(row: dict[str, object]) -> float:
    value = row.get("mae", "")
    if isinstance(value, (int, float)):
        return float(value)
    return parse_float(str(value))


def select_quant_winners(
    summary_rows: list[dict[str, str | float | int]],
    *,
    series_filter: set[str] | None = None,
) -> tuple[list[dict[str, str | float | int | bool]], dict[str, dict[str, dict[str, QuantSourceConfig]]]]:
    candidates: list[dict[str, str | float | int]] = []
    for row in summary_rows:
        if row.get("aggregation") != "series":
            continue
        series = str(row.get("series", ""))
        if not series:
            continue
        if series_filter and series not in series_filter:
            continue
        input_source = str(row.get("input_source", ""))
        if input_source not in QUANT_INPUT_SOURCES:
            continue
        variant = str(row.get("variant", ""))
        if variant not in QUANT_VARIANTS:
            continue
        candidates.append(row)

    grouped: dict[tuple[str, str, str], list[dict[str, str | float | int]]] = defaultdict(list)
    for row in candidates:
        key = (str(row["series"]), str(row["variant"]), str(row["input_source"]))
        grouped[key].append(row)

    detail_rows: list[dict[str, str | float | int | bool]] = []
    winners_by_series: dict[str, dict[str, dict[str, QuantSourceConfig]]] = defaultdict(
        lambda: defaultdict(dict)
    )

    for (series, variant, input_source), rows in sorted(grouped.items()):
        ranked = sorted(rows, key=_row_mae)
        for rank, row in enumerate(ranked, start=1):
            is_winner = rank == 1
            detail_rows.append({
                "series": series,
                "variant": variant,
                "input_source": input_source,
                "arm_id": row.get("arm_id", ""),
                "preprocess_profile": row.get("preprocess_profile", ""),
                "mae": _row_mae(row),
                "matched_spectra": int(row.get("matched_spectra", 0) or 0),
                "run_id": row.get("run_id", ""),
                "rank_within_source": rank,
                "is_winner": int(is_winner),
            })
            if is_winner:
                winners_by_series[series][variant][input_source] = QuantSourceConfig(
                    preprocess_profile=str(row.get("preprocess_profile", "")),
                    arm_id=str(row.get("arm_id", "")),
                    mae=_row_mae(row),
                    run_id=str(row.get("run_id", "")),
                    matched_spectra=int(row.get("matched_spectra", 0) or 0),
                )

    summary_rows_out = [row for row in detail_rows if row.get("is_winner")]
    return detail_rows, dict(winners_by_series)


def write_quant_selection_csvs(
    detail_rows: list[dict[str, str | float | int | bool]],
    output_dir: Path,
) -> tuple[Path, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    detail_path = output_dir / "quant_selection_by_series.csv"
    summary_path = output_dir / "quant_selection_summary.csv"
    if detail_rows:
        fieldnames = sorted({key for row in detail_rows for key in row})
        with detail_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(detail_rows)
        winners = [row for row in detail_rows if row.get("is_winner")]
        with summary_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(winners)
    else:
        detail_path.write_text("")
        summary_path.write_text("")
    return detail_path, summary_path


def apply_quant_winners_to_benchmark(
    benchmark_root: Path,
    winners_by_series: dict[str, dict[str, dict[str, QuantSourceConfig]]],
) -> list[tuple[str, str, str]]:
    applied: list[tuple[str, str, str]] = []
    for series, variants in sorted(winners_by_series.items()):
        info_path = benchmark_root / series / INFO_JSON_FILENAME
        if not info_path.is_file():
            continue
        payload = json.loads(info_path.read_text())
        merge_quant_config_into_info_dict(payload, variants)
        info_path.write_text(json.dumps(payload, indent=2) + "\n")
        for variant, sources in variants.items():
            for source, config in sources.items():
                applied.append((series, variant, f"{source}:{config.preprocess_profile}"))
    return applied


def load_mae_summary_rows(path: Path) -> list[dict[str, str | float | int]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))
