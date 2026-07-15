#!/usr/bin/env python3
from __future__ import annotations

import csv
import sys
from pathlib import Path


PROFILES = ("none", "basic-align", "phantom-megapress", "phantom-megapress-no-ecc")


def read_raw_summary(path: Path) -> dict[str, dict[str, float]]:
    summary_path = path / "raw-source-comparison" / "raw_source_summary.csv"
    if not summary_path.is_file():
        return {}
    out: dict[str, dict[str, float]] = {}
    with summary_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            variant = row["variant"]
            out[variant] = {
                "matched": float(row.get("matched", "0") or 0),
                "complex_correlation_mean": float(row.get("mean_complex_correlation", "nan") or "nan"),
                "relative_residual_after_scale_mean": float(row.get("mean_relative_residual_after_scale", "nan") or "nan"),
            }
    return out


def read_gt_summary(path: Path) -> dict[str, float]:
    summary_path = path / "comparison" / "ground_truth_mae_summary.csv"
    if not summary_path.is_file():
        return {}
    out: dict[str, float] = {}
    with summary_path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("metabolite") == "overall":
                out[row["variant"]] = float(row.get("mean_max_normalised_abs_error", "nan") or "nan")
    return out


def main() -> int:
    sweep_root = Path(sys.argv[1] if len(sys.argv) > 1 else "runs/preprocess-sweep")
    lines = ["# Preprocess sweep summary", "", f"Root: `{sweep_root}`", ""]
    lines.append("| Profile | OFF RAW corr | OFF RAW residual | DIFF RAW corr | DIFF RAW residual | OFF GT overall | DIFF GT overall |")
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for profile in PROFILES:
        profile_root = sweep_root / profile
        raw = read_raw_summary(profile_root)
        gt = read_gt_summary(profile_root)
        off = raw.get("off", {})
        diff = raw.get("diff", {})
        lines.append(
            "| `{profile}` | {off_corr} | {off_res} | {diff_corr} | {diff_res} | {off_gt} | {diff_gt} |".format(
                profile=profile,
                off_corr=_fmt(off.get("complex_correlation_mean")),
                off_res=_fmt(off.get("relative_residual_after_scale_mean")),
                diff_corr=_fmt(diff.get("complex_correlation_mean")),
                diff_res=_fmt(diff.get("relative_residual_after_scale_mean")),
                off_gt=_fmt(gt.get("off")),
                diff_gt=_fmt(gt.get("diff")),
            )
        )
    lines.extend([
        "",
        "Gate targets: complex correlation > 0.95 and relative residual after scale < 0.15.",
        "See `docs/comparison-tiers.md` for tier definitions.",
        "",
    ])
    output = sweep_root / "preprocess-sweep-summary.md"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines))
    print(output)
    return 0


def _fmt(value: object) -> str:
    if value is None or value == "":
        return "n/a"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if number != number:
        return "n/a"
    return f"{number:.4f}"


if __name__ == "__main__":
    raise SystemExit(main())
