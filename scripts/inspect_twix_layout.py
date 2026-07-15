#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.inventory import scanner_dat_inventory
from mrs_megapress_lcmodel.scanner_dat import read_twix_data


def inspect_twix_layout(
    benchmark_root: Path,
    output: Path,
    *,
    series_filter: set[str] | None = None,
    limit: int = 0,
) -> Path:
    output.mkdir(parents=True, exist_ok=True)
    rows = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if series_filter:
        rows = [row for row in rows if row["series"] in series_filter]
    if limit > 0:
        rows = rows[:limit]

    out_rows: list[dict[str, object]] = []
    for row in rows:
        edit_dat = Path(row["edit_dat"])
        _, meta = read_twix_data(edit_dat, include_auxiliary=True)
        counter_unique = meta.get("counter_unique", {})
        out_rows.append({
            "series": row["series"],
            "index": int(row["index"]) + 1,
            "sample": row["sample"],
            "sequence_variant": row["sequence_variant"],
            "edit_dat": str(edit_dat),
            "points": meta.get("exported_points", ""),
            "coils": meta.get("coils", ""),
            "acquisitions": meta.get("acquisitions", ""),
            "sqz_dims": json.dumps(meta.get("twix_sqzDims", [])),
            "sqz_size": json.dumps(meta.get("twix_sqzSize", [])),
            "full_size": json.dumps(meta.get("twix_fullSize", [])),
            "data_size": json.dumps(meta.get("twix_dataSize", [])),
            "oversampling_removed": meta.get("oversampling_removed", ""),
            "oversampling_factor": meta.get("oversampling_factor", ""),
            "deltat": meta.get("deltat", ""),
            "hzpppm": meta.get("hzpppm", ""),
            "counter_unique": json.dumps(counter_unique, sort_keys=True),
            "phasecor_shape": _shape(meta, "phasecor"),
            "noise_shape": _shape(meta, "noise"),
            "refscan_shape": _shape(meta, "refscan"),
            "refscanpc_shape": _shape(meta, "refscanPC"),
        })

    path = output / "twix_layout.csv"
    fieldnames = list(out_rows[0].keys()) if out_rows else [
        "series", "index", "sample", "sequence_variant", "edit_dat",
        "points", "coils", "acquisitions", "sqz_dims", "sqz_size",
        "full_size", "data_size", "oversampling_removed", "oversampling_factor",
        "deltat", "hzpppm", "counter_unique", "phasecor_shape", "noise_shape",
        "refscan_shape", "refscanpc_shape",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(out_rows)
    return path


def _shape(meta: dict, prefix: str) -> str:
    points = meta.get(f"{prefix}_points")
    coils = meta.get(f"{prefix}_coils")
    acquisitions = meta.get(f"{prefix}_acquisitions")
    if points in ("", None) or coils in ("", None) or acquisitions in ("", None):
        return ""
    return f"{points}x{coils}x{acquisitions}"


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect scanner Twix logical dimensions and counters.")
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[])
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    print(inspect_twix_layout(paths.benchmark_root, args.output, series_filter=series_filter, limit=args.limit))


if __name__ == "__main__":
    main()
