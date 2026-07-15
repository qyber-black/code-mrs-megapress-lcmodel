#!/usr/bin/env python3
"""Backward-compatible wrapper: scanner_dat-only stage-2 selection."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from mrs_megapress_lcmodel.quant_selection import (
    apply_quant_winners_to_benchmark,
    load_mae_summary_rows,
    select_quant_winners,
    write_quant_selection_csvs,
)


def main() -> None:
    parser = argparse.ArgumentParser(description="Summarise per-series concentration MAE by preprocess profile.")
    parser.add_argument("--mae-summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--apply", action="store_true", help="Write stage2_default / quant_config into info.json")
    args = parser.parse_args()

    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    summary_rows = [
        row for row in load_mae_summary_rows(args.mae_summary)
        if row.get("input_source") == "scanner_dat"
    ]
    detail_rows, winners_by_series = select_quant_winners(summary_rows, series_filter=series_filter)
    recommendations_path = args.output / "stage_config_recommendations.csv"
    args.output.mkdir(parents=True, exist_ok=True)
    winners = [row for row in detail_rows if row.get("is_winner")]
    if winners:
        fieldnames = sorted({key for row in winners for key in row})
        with recommendations_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for row in winners:
                writer.writerow({
                    **row,
                    "recommended_preprocess_profile": row.get("preprocess_profile", ""),
                    "recommended_arm_id": row.get("arm_id", ""),
                    "concentration_overall_mae": row.get("mae", ""),
                })
    print(f"wrote {recommendations_path}")
    write_quant_selection_csvs(detail_rows, args.output)

    if args.apply:
        if args.benchmark_root is None:
            raise SystemExit("--apply requires --benchmark-root")
        applied = apply_quant_winners_to_benchmark(args.benchmark_root, winners_by_series)
        for series, variant, label in applied:
            print(f"updated {series}/info.json ({label})")


if __name__ == "__main__":
    main()
