#!/usr/bin/env python3
"""Grid stage-1 scanner .dat reconstruction knobs scored by DIFF concentration MAE."""
from __future__ import annotations

import argparse
from pathlib import Path

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.stage1_grid import (
    STAGE1_GRID_PREPROCESS,
    apply_stage1_winner,
    load_series_stage1,
    rank_stage1_grid_rows,
    run_stage1_quant_variant,
    stage1_quant_variants,
    write_stage1_grid_summary,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Grid stage-1 scanner .dat configs (incl. water-removal / OFF-reference / "
        "ECC preprocess axes) scored by OFF and DIFF MAE separately."
    )
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--basis-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument(
        "--preprocess",
        action="append",
        default=[],
        help="Stage-2 preprocess profile(s) to cross with stage-1 axes; "
        f"repeatable. Default: {', '.join(STAGE1_GRID_PREPROCESS)}",
    )
    parser.add_argument("--control-profile", default="megapress-fit-phase")
    parser.add_argument("--key", default="210387309")
    parser.add_argument("--apply", action="store_true", help="Write winning stage1 into info.json")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root, basis_root=args.basis_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()}
    if not series_filter:
        series_filter = {"E6", "E7", "E8"}
    preprocess_profiles = [p for arg in args.preprocess for p in arg.split(",") if p.strip()]
    if not preprocess_profiles:
        preprocess_profiles = list(STAGE1_GRID_PREPROCESS)

    args.output.mkdir(parents=True, exist_ok=True)
    detail_rows: list[dict[str, str | float | int]] = []

    for series in sorted(series_filter):
        base_stage1 = load_series_stage1(paths.benchmark_root, series)
        for variant_id, stage1 in stage1_quant_variants(base_stage1):
            for preprocess in preprocess_profiles:
                print(f"stage1 grid: {series} {variant_id} x {preprocess}", flush=True)
                mae = run_stage1_quant_variant(
                    paths.benchmark_root,
                    paths.basis_root,
                    args.binary,
                    args.output,
                    series=series,
                    variant_id=variant_id,
                    stage1=stage1,
                    preprocess=preprocess,
                    control_profile=args.control_profile,
                    key=args.key,
                    force=args.force,
                )
                off_mae, off_n = mae["off"]
                diff_mae, diff_n = mae["diff"]
                detail_rows.append({
                    "series": series,
                    "variant_id": variant_id,
                    "preprocess_profile": preprocess,
                    "off_mae": off_mae,
                    "diff_mae": diff_mae,
                    "off_matched": off_n,
                    "diff_matched": diff_n,
                    "stage1_profile": stage1.profile,
                    "coil_combine": stage1.coil_combine,
                    "raw_scale": stage1.raw_scale,
                    "raw_scale_mode": stage1.raw_scale_mode,
                    "raw_transform": stage1.raw_transform,
                    "pair_transients": int(stage1.pair_transients),
                    "water_removal": int(stage1.water_removal),
                    "reference_off": int(stage1.reference_off),
                })

    ranked_rows = rank_stage1_grid_rows(detail_rows)
    summary_path = write_stage1_grid_summary(ranked_rows, args.output / "stage1_quant_grid_summary.csv")
    print(f"wrote {summary_path}")

    if args.apply:
        winners = [row for row in ranked_rows if row.get("is_winner")]
        for row in winners:
            series = str(row["series"])
            variant_id = str(row["variant_id"])
            base_stage1 = load_series_stage1(paths.benchmark_root, series)
            winner_stage1 = dict(stage1_quant_variants(base_stage1))[variant_id]
            apply_stage1_winner(paths.benchmark_root, series, winner_stage1)
            print(
                f"applied stage1 winner for {series}: {variant_id} x {row['preprocess_profile']} "
                f"(combined MAE {float(row['combined_mae']):.4f}; "
                f"OFF {float(row['off_mae']):.4f} / DIFF {float(row['diff_mae']):.4f})"
            )


if __name__ == "__main__":
    main()
