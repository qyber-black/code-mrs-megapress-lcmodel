#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.dicom_raw import export_spectra, load_sample_spectra
from mrs_megapress_lcmodel.inventory import scanner_dat_inventory
from mrs_megapress_lcmodel.scanner_dat import (
    RAW_TRANSFORMS,
    coil_weights_from_svd,
    coil_weights_from_water,
    combine_coils,
    read_twix_data,
    select_edit_state_counter,
    transform_fid,
)
from scripts.compare_twix_dicom_raw import best_representation_fit


CROP_MODES = ("direct", "head", "center", "tail")


def _crop_to_reference(candidate: np.ndarray, reference_points: int, mode: str) -> np.ndarray:
    if mode == "direct" or len(candidate) == reference_points:
        return candidate
    if len(candidate) < reference_points:
        return candidate
    if mode == "head":
        return candidate[:reference_points]
    if mode == "tail":
        return candidate[-reference_points:]
    if mode == "center":
        start = (len(candidate) - reference_points) // 2
        return candidate[start : start + reference_points]
    raise ValueError(f"Unknown crop mode: {mode}")


def _weight_options(
    edit_data: np.ndarray,
    water_data: np.ndarray | None,
    off_mask: np.ndarray,
    on_mask: np.ndarray,
) -> dict[str, np.ndarray]:
    options = {
        "svd-all": coil_weights_from_svd(edit_data),
        "svd-off": coil_weights_from_svd(edit_data[:, :, off_mask]),
        "svd-on": coil_weights_from_svd(edit_data[:, :, on_mask]),
    }
    if water_data is not None and water_data.shape[1] == edit_data.shape[1]:
        try:
            options["water"] = coil_weights_from_water(water_data)
        except RuntimeError:
            pass
    return options


def _scanner_spectra(
    edit_dat: Path,
    water_reference: Path | None,
    *,
    remove_oversampling: bool,
    raw_data_correct: bool,
    raw_transform: str,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, object]]:
    edit_data, edit_meta = read_twix_data(
        edit_dat,
        remove_oversampling=remove_oversampling,
        raw_data_correct=raw_data_correct,
    )
    counters = edit_meta.pop("_counters")
    counter_name, edit_counter = select_edit_state_counter(counters)
    off_mask = edit_counter == 1
    on_mask = edit_counter == 0
    if not np.any(off_mask) or not np.any(on_mask):
        raise RuntimeError(f"Missing OFF/ON edit states in {edit_dat}")

    water_data = None
    if water_reference and water_reference.is_file():
        water_data, _ = read_twix_data(
            water_reference,
            require_acquisition_metadata=False,
            remove_oversampling=remove_oversampling,
            raw_data_correct=raw_data_correct,
        )

    spectra_by_coil: dict[str, dict[str, np.ndarray]] = {}
    for coil_mode, weights in _weight_options(edit_data, water_data, off_mask, on_mask).items():
        combined = combine_coils(edit_data, weights)
        off = combined[:, off_mask].mean(axis=1)
        on = combined[:, on_mask].mean(axis=1)
        spectra_by_coil[coil_mode] = {
            "off": transform_fid(off, raw_transform),
            "diff": transform_fid(on - off, raw_transform),
        }
    return spectra_by_coil, counters, {
        **edit_meta,
        "edit_state_counter": counter_name,
        "remove_oversampling": int(remove_oversampling),
        "raw_data_correct": int(raw_data_correct),
    }


def diagnose_twix_export_grid(
    benchmark_root: Path,
    output_dir: Path,
    *,
    series_filter: set[str] | None = None,
    limit: int = 0,
    raw_transform: str = "conjugate",
    raw_data_correct_modes: tuple[bool, ...] = (False,),
) -> Path:
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown RAW transform: {raw_transform}")
    output_dir.mkdir(parents=True, exist_ok=True)
    inventory = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if series_filter:
        inventory = [row for row in inventory if row["series"] in series_filter]
    if limit > 0:
        inventory = inventory[:limit]

    rows: list[dict[str, str | int | float]] = []
    for row in inventory:
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        sample_path = benchmark_root / row["series"] / row["sequence_variant"] / row["sample"]
        if not sample_path.is_dir():
            continue
        try:
            dicom_spectra = load_sample_spectra(sample_path)
            targets, target_meta, _ = export_spectra(dicom_spectra, "none")
        except RuntimeError as exc:
            print(f"WARNING: skipping DICOM export for {row['series']}/{row['sample']}: {exc}", flush=True)
            continue

        for remove_oversampling in (True, False):
            for raw_data_correct in raw_data_correct_modes:
                try:
                    spectra_by_coil, _, meta = _scanner_spectra(
                        edit_dat,
                        water_reference if water_reference and water_reference.is_file() else None,
                        remove_oversampling=remove_oversampling,
                        raw_data_correct=raw_data_correct,
                        raw_transform=raw_transform,
                    )
                except RuntimeError as exc:
                    print(
                        f"WARNING: skipping {row['series']}/{row['sample']} "
                        f"removeOS={remove_oversampling} rawCorrect={raw_data_correct}: {exc}",
                        flush=True,
                    )
                    continue
                for coil_mode, spectra in spectra_by_coil.items():
                    for variant in ("off", "diff"):
                        target = np.asarray(targets[variant], dtype=np.complex128)
                        for crop_mode in CROP_MODES:
                            candidate = _crop_to_reference(spectra[variant], len(target), crop_mode)
                            fit = best_representation_fit(
                                np.asarray(candidate, dtype=np.complex128),
                                target,
                                float(meta.get("deltat", 0.0) or 0.0),
                            )
                            rows.append({
                                "series": row["series"],
                                "index": int(row["index"]) + 1,
                                "sample": row["sample"],
                                "sequence_variant": row["sequence_variant"],
                                "variant": variant,
                                "remove_oversampling": int(remove_oversampling),
                                "raw_data_correct": int(raw_data_correct),
                                "crop_mode": crop_mode,
                                "coil_mode": coil_mode,
                                "edit_state_counter": meta.get("edit_state_counter", ""),
                                "candidate_points": len(candidate),
                                "original_candidate_points": len(spectra[variant]),
                                "target_points": len(target),
                                "candidate_deltat": meta.get("deltat", ""),
                                "target_deltat": target_meta.get("deltat", ""),
                                "candidate_sample_rate": meta.get("sample_rate", ""),
                                "target_sample_rate": target_meta.get("sample_rate", ""),
                                "raw_transform": raw_transform,
                                **fit,
                            })

    detail_path = output_dir / "twix_export_grid_detail.csv"
    fieldnames = list(rows[0].keys()) if rows else [
        "series", "index", "sample", "sequence_variant", "variant", "remove_oversampling",
        "raw_data_correct", "crop_mode", "coil_mode", "edit_state_counter", "candidate_points",
        "original_candidate_points", "target_points", "candidate_deltat", "target_deltat",
        "candidate_sample_rate", "target_sample_rate", "raw_transform",
        "best_representation_residual", "best_representation_correlation",
        "best_representation_transform", "best_representation_frequency_shift_hz",
        "best_representation_point_shift", "best_representation_scale_real",
        "best_representation_scale_imag",
    ]
    with detail_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    best_rows: list[dict[str, str | int | float]] = []
    grouped: dict[tuple[str, int, str], list[dict[str, str | int | float]]] = {}
    for item in rows:
        grouped.setdefault((str(item["series"]), int(item["index"]), str(item["variant"])), []).append(item)
    for group in grouped.values():
        best_rows.append(min(group, key=lambda item: float(item["best_representation_residual"])))
    best_path = output_dir / "twix_export_grid_best.csv"
    with best_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(best_rows, key=lambda item: (str(item["series"]), int(item["index"]), str(item["variant"]))))
    return output_dir


def main() -> None:
    parser = argparse.ArgumentParser(description="Diagnose whether scanner-exported spectra use a different Twix readout grid.")
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--series", action="append", default=[], help="Limit to series ids, e.g. E6 E14")
    parser.add_argument("--limit", type=int, default=0, help="Limit scanner spectra after series filtering.")
    parser.add_argument("--raw-transform", choices=RAW_TRANSFORMS, default="conjugate")
    parser.add_argument(
        "--include-raw-data-correct",
        action="store_true",
        help="Also test mapVBVD raw-data-correction; disabled by default because it is slow and has not changed the grid diagnosis.",
    )
    args = parser.parse_args()

    paths = resolve_paths(benchmark_root=args.benchmark_root)
    series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
    output = diagnose_twix_export_grid(
        paths.benchmark_root,
        args.output,
        series_filter=series_filter,
        limit=args.limit,
        raw_transform=args.raw_transform,
        raw_data_correct_modes=(False, True) if args.include_raw_data_correct else (False,),
    )
    print(output / "twix_export_grid_best.csv")


if __name__ == "__main__":
    main()
