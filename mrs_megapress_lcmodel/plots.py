from __future__ import annotations

import csv
import re
from pathlib import Path

from .raw_compare import best_scalar, comparison_grid_values, parse_lcmodel_raw
from .util import parse_float


def _safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


def _row_meta(row: dict[str, str], prefix: str) -> dict[str, float | int]:
    return {
        "nunfil": int(float(row.get(f"{prefix}_points") or row.get(f"{prefix}_nunfil") or 0)),
        "deltat": parse_float(row.get(f"{prefix}_deltat", "")),
        "hzpppm": parse_float(row.get(f"{prefix}_hzpppm", "")),
    }


def _matches(row: dict[str, str], pairs: set[str] | None, variants: set[str] | None, series: set[str] | None) -> bool:
    if pairs and row["pair_id"] not in pairs:
        return False
    if variants and row["variant"] not in variants:
        return False
    if series and row["series"] not in series:
        return False
    return True


def _load_rows(detail_csv: Path, pairs: set[str] | None, variants: set[str] | None, series: set[str] | None) -> list[dict[str, str]]:
    with detail_csv.open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if _matches(row, pairs, variants, series)]
    return sorted(
        rows,
        key=lambda row: (
            row["pair_id"],
            row["variant"],
            row["series"],
            int(float(row["index"])),
        ),
    )


def _plot_row(row: dict[str, str], output_dir: Path, *, dpi: int = 220) -> Path | None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    left = parse_lcmodel_raw(Path(row["left_raw"]))
    right = parse_lcmodel_raw(Path(row["right_raw"]))
    grid_values = comparison_grid_values(left, right, _row_meta(row, "left"), _row_meta(row, "right"))
    if grid_values is None:
        return None
    import numpy as np

    ppm, left_values, right_values = grid_values
    left_values = np.asarray(left_values, dtype=np.complex128)
    right_values = np.asarray(right_values, dtype=np.complex128)

    # Two reconstructions of the same spectrum can differ by a frequency-referencing
    # offset and a global phase (each is quantified fine by LCModel, which references
    # internally, but they are not aligned to each other). A plain best-scalar overlay
    # then collapses a poorly-correlated trace to ~0 and hides it. Instead: normalise
    # each to its own max magnitude, align the right trace to the left in frequency
    # (integer bin shift on the common ppm grid) and global phase, then overlay.
    def _norm(values: np.ndarray) -> np.ndarray:
        peak = float(np.max(np.abs(values))) if values.size else 0.0
        return values / peak if peak > 0 else values

    left_n = _norm(left_values)
    right_n = _norm(right_values)
    n = min(len(left_n), len(right_n))
    left_n, right_n = left_n[:n], right_n[:n]
    ppm = np.asarray(ppm)[:n]
    # best integer frequency shift by cross-correlation of magnitude spectra
    mag_xc = np.fft.ifft(np.fft.fft(np.abs(left_n)) * np.conj(np.fft.fft(np.abs(right_n))))
    shift = int(np.argmax(np.abs(mag_xc)))
    aligned_right = np.roll(right_n, shift)
    overlap = np.vdot(aligned_right, left_n)
    if overlap != 0:
        aligned_right = aligned_right * np.exp(1j * np.angle(overlap))
    aligned_corr = float(np.abs(np.vdot(left_n, aligned_right)) / (np.linalg.norm(left_n) * np.linalg.norm(aligned_right))) if n else float("nan")
    left_values, scaled_right = left_n, aligned_right
    residual = left_values - scaled_right

    pair_dir = output_dir / _safe_name(row["pair_id"]) / row["variant"] / _safe_name(row["series"])
    pair_dir.mkdir(parents=True, exist_ok=True)
    index = int(float(row["index"]))
    path = pair_dir / f"{index:02d}_{row['variant']}_{_safe_name(row['pair_id'])}.png"

    fig, axes = plt.subplots(4, 1, figsize=(14, 10), sharex=True, constrained_layout=True)
    left_label = row["left_arm_id"]
    right_label = row["right_arm_id"]
    title = (
        f"{row['series']}-{index:02d} {row['variant'].upper()}  "
        f"{left_label} vs {right_label}  (each max-normalised; right aligned freq+phase)  "
        f"raw corr={parse_float(row['comparison_complex_correlation']):.3f}  "
        f"aligned corr={aligned_corr:.3f}"
    )
    fig.suptitle(title)

    axes[0].plot(ppm, left_values.real, linewidth=0.9, label=left_label)
    axes[0].plot(ppm, scaled_right.real, linewidth=0.9, label=f"{right_label} (aligned)")
    axes[0].set_ylabel("Real (norm)")
    axes[0].legend(loc="upper right")

    axes[1].plot(ppm, left_values.imag, linewidth=0.9, label=left_label)
    axes[1].plot(ppm, scaled_right.imag, linewidth=0.9, label=f"{right_label} (aligned)")
    axes[1].set_ylabel("Imag (norm)")

    axes[2].plot(ppm, abs(left_values), linewidth=0.9, label=left_label)
    axes[2].plot(ppm, abs(scaled_right), linewidth=0.9, label=f"{right_label} (aligned)")
    axes[2].set_ylabel("Magnitude (norm)")

    axes[3].plot(ppm, residual.real, linewidth=0.8, label="real residual")
    axes[3].plot(ppm, residual.imag, linewidth=0.8, label="imag residual", alpha=0.75)
    axes[3].axhline(0.0, color="black", linewidth=0.5)
    axes[3].set_ylabel("Difference")
    axes[3].set_xlabel("ppm")
    axes[3].legend(loc="upper right")

    for axis in axes:
        axis.grid(True, linewidth=0.3, alpha=0.35)
        axis.set_xlim(4.5, 0.0)

    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    return path


def plot_pairwise_spectra(
    detail_csv: Path,
    output_dir: Path,
    *,
    pairs: set[str] | None = None,
    variants: set[str] | None = None,
    series: set[str] | None = None,
    limit: int = 0,
    dpi: int = 220,
) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = _load_rows(detail_csv, pairs, variants, series)
    if limit > 0:
        rows = rows[:limit]
    manifest_rows: list[dict[str, str]] = []
    for row in rows:
        path = _plot_row(row, output_dir, dpi=dpi)
        if path is None:
            continue
        manifest_rows.append({
            "pair_id": row["pair_id"],
            "series": row["series"],
            "index": row["index"],
            "variant": row["variant"],
            "plot": str(path),
            "comparison_relative_residual_after_scale": row.get("comparison_relative_residual_after_scale", ""),
            "comparison_complex_correlation": row.get("comparison_complex_correlation", ""),
        })

    manifest = output_dir / "plot_manifest.csv"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "pair_id",
                "series",
                "index",
                "variant",
                "plot",
                "comparison_relative_residual_after_scale",
                "comparison_complex_correlation",
            ],
        )
        writer.writeheader()
        writer.writerows(manifest_rows)
    return output_dir


def plot_concentration_errors(
    results_dir: Path,
    output_dir: Path,
    *,
    arms: tuple[str, ...] = ("archived-raw", "dicom-none", "scanner-none"),
    dpi: int = 150,
) -> list[Path]:
    """Visualise the primary metric: max-normalised concentration MAE (mean +/- std).

    Produces per-metabolite MAE bar charts (all 5 metabolites, per reference arm, with
    std error bars) for DIFF and OFF, and a per-series GABA MAE chart to show which series
    are hard. Reads the exported ``metabolite_mae_across_series.csv`` and
    ``metabolite_mae_stats.csv``.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output_dir.mkdir(parents=True, exist_ok=True)
    # Core 5 first, then the gel-only extras (mI/Tau, OFF-basis only) where they have data.
    metabolite_order = ["Cr", "GABA", "Gln", "Glu", "NAA", "mI", "Tau"]
    written: list[Path] = []

    across_path = results_dir / "metabolite_mae_across_series.csv"
    if across_path.is_file():
        across = list(csv.DictReader(across_path.open()))
        for variant in ("diff", "off"):
            rows = [r for r in across if r["variant"] == variant and r["arm_id"] in arms]
            present_arms = [a for a in arms if any(r["arm_id"] == a for r in rows)]
            if not present_arms:
                continue
            # Per-variant metabolite set: DIFF has the core 5; OFF also scores gel mI/Tau.
            metabolites = [m for m in metabolite_order if any(r["metabolite"] == m for r in rows)]
            fig, ax = plt.subplots(figsize=(8.5, 4.5))
            width = 0.8 / max(len(present_arms), 1)
            positions = list(range(len(metabolites)))
            for i, arm in enumerate(present_arms):
                vals, errs = [], []
                for metab in metabolites:
                    rr = next((r for r in rows if r["arm_id"] == arm and r["metabolite"] == metab), None)
                    vals.append(float(rr["pooled_mae"]) if rr and rr["pooled_mae"] not in ("", None) else 0.0)
                    errs.append(float(rr["pooled_std"]) if rr and rr["pooled_std"] not in ("", None) else 0.0)
                ax.bar([p + i * width for p in positions], vals, width, yerr=errs, capsize=3, label=arm)
            ax.set_xticks([p + width * (len(present_arms) - 1) / 2 for p in positions])
            ax.set_xticklabels(metabolites)
            ax.set_ylabel("max-normalised concentration MAE")
            ax.set_title(f"Per-metabolite concentration MAE ({variant}) - pooled mean +/- std")
            ax.legend(fontsize=8)
            fig.tight_layout()
            path = output_dir / f"mae_by_metabolite_{variant}.png"
            fig.savefig(path, dpi=dpi)
            plt.close(fig)
            written.append(path)

    # Overall MAE per arm (mean over metabolites) + overall MAE per series, both variants.
    if across_path.is_file():
        across = list(csv.DictReader(across_path.open()))
        for variant in ("diff", "off"):
            rows = [r for r in across if r["variant"] == variant and r["arm_id"] in arms]
            present_arms = [a for a in arms if any(r["arm_id"] == a for r in rows)]
            if not present_arms:
                continue
            fig, ax = plt.subplots(figsize=(6.5, 4.0))
            vals, errs = [], []
            for arm in present_arms:
                per = [float(r["pooled_mae"]) for r in rows if r["arm_id"] == arm and r["pooled_mae"] not in ("", None)]
                stds = [float(r["pooled_std"]) for r in rows if r["arm_id"] == arm and r["pooled_std"] not in ("", None)]
                vals.append(sum(per) / len(per) if per else 0.0)
                errs.append(sum(stds) / len(stds) if stds else 0.0)
            ax.bar(range(len(present_arms)), vals, yerr=errs, capsize=4)
            ax.set_xticks(range(len(present_arms)))
            ax.set_xticklabels(present_arms, rotation=15, ha="right")
            ax.set_ylabel("overall concentration MAE (mean over metabolites)")
            ax.set_title(f"Overall concentration MAE ({variant}) - mean +/- mean-std")
            fig.tight_layout()
            path = output_dir / f"mae_overall_{variant}.png"
            fig.savefig(path, dpi=dpi)
            plt.close(fig)
            written.append(path)

    stats_path = results_dir / "metabolite_mae_stats.csv"
    if stats_path.is_file():
        all_stats = list(csv.DictReader(stats_path.open()))
        # Per-series overall MAE (mean over metabolites), DIFF, reference arms.
        for variant in ("diff", "off"):
            vstats = [r for r in all_stats if r["variant"] == variant and r["arm_id"] in arms]
            series = sorted({r["series"] for r in vstats})
            present_arms = [a for a in arms if any(r["arm_id"] == a for r in vstats)]
            if not series or not present_arms:
                continue
            fig, ax = plt.subplots(figsize=(max(8.0, 0.5 * len(series)), 4.5))
            width = 0.8 / max(len(present_arms), 1)
            positions = list(range(len(series)))
            for i, arm in enumerate(present_arms):
                vals = []
                for s in series:
                    per = [float(r["mae"]) for r in vstats
                           if r["arm_id"] == arm and r["series"] == s and r["mae"] not in ("", None)]
                    vals.append(sum(per) / len(per) if per else 0.0)
                ax.bar([p + i * width for p in positions], vals, width, label=arm)
            ax.set_xticks([p + width * (len(present_arms) - 1) / 2 for p in positions])
            ax.set_xticklabels(series, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel("overall concentration MAE (mean over metabolites)")
            ax.set_title(f"Per-series overall concentration MAE ({variant})")
            ax.legend(fontsize=8)
            fig.tight_layout()
            path = output_dir / f"mae_by_series_overall_{variant}.png"
            fig.savefig(path, dpi=dpi)
            plt.close(fig)
            written.append(path)

        stats = [r for r in all_stats
                 if r["metabolite"] == "GABA" and r["variant"] == "diff" and r["arm_id"] in arms]
        series = sorted({r["series"] for r in stats})
        present_arms = [a for a in arms if any(r["arm_id"] == a for r in stats)]
        if series and present_arms:
            fig, ax = plt.subplots(figsize=(max(8.0, 0.5 * len(series)), 4.5))
            width = 0.8 / max(len(present_arms), 1)
            positions = list(range(len(series)))
            for i, arm in enumerate(present_arms):
                vals, errs = [], []
                for s in series:
                    rr = next((r for r in stats if r["arm_id"] == arm and r["series"] == s), None)
                    vals.append(float(rr["mae"]) if rr and rr["mae"] not in ("", None) else 0.0)
                    errs.append(float(rr["std"]) if rr and rr["std"] not in ("", None) else 0.0)
                ax.bar([p + i * width for p in positions], vals, width, yerr=errs, capsize=2, label=arm)
            ax.set_xticks([p + width * (len(present_arms) - 1) / 2 for p in positions])
            ax.set_xticklabels(series, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel("DIFF GABA MAE (max-normalised)")
            ax.set_title("Per-series DIFF GABA concentration MAE - mean +/- std")
            ax.legend(fontsize=8)
            fig.tight_layout()
            path = output_dir / "gaba_mae_by_series.png"
            fig.savefig(path, dpi=dpi)
            plt.close(fig)
            written.append(path)
    return written
