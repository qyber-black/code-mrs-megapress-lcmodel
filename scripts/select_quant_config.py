#!/usr/bin/env python3
"""Select per-series LCModel preprocess winners per input source from a benchmark MAE summary."""
from __future__ import annotations

import argparse
from pathlib import Path

from mrs_megapress_lcmodel.quant_selection import (
    apply_quant_winners_to_benchmark,
    load_mae_summary_rows,
    select_quant_winners,
    write_quant_selection_csvs,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Pick minimum-MAE preprocess profile per series, variant, and input source.",
    )
    parser.add_argument("--mae-summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--apply", action="store_true", help="Write quant_config winners into info.json")
    args = parser.parse_args()

    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    summary_rows = load_mae_summary_rows(args.mae_summary)
    detail_rows, winners_by_series = select_quant_winners(summary_rows, series_filter=series_filter)
    detail_path, summary_path = write_quant_selection_csvs(detail_rows, args.output)
    print(f"wrote {detail_path}")
    print(f"wrote {summary_path}")

    if args.apply:
        if args.benchmark_root is None:
            raise SystemExit("--apply requires --benchmark-root")
        applied = apply_quant_winners_to_benchmark(args.benchmark_root, winners_by_series)
        for series, variant, label in applied:
            print(f"updated {series}/info.json quant_config.{variant}.{label}")
        if not applied:
            print("no info.json files updated")


if __name__ == "__main__":
    main()
