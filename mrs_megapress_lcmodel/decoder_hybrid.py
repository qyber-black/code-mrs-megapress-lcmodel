from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .basis import basis_for_variant
from .benchmark_matrix import BenchmarkArm, compare_ground_truth_matrix, export_benchmark_results
from .collect import collect_tables
from .concentrations import load_concentrations
from .controls import apply_control_overrides, control_options, write_control, write_raw
from .dicom_raw import export_spectra, load_sample_spectra, _alternate_sample_paths
from .inventory import load_benchmark_dicom_config, load_benchmark_series_config
from .lcmodel import run_jobs
from .series_info import resolve_series_preprocess
from .util import clean_name, sha256_file


HYBRID_ARMS = (
    BenchmarkArm("decoder-roundtrip", "decoder_hybrid", "roundtrip"),
    BenchmarkArm("decoder-denoised", "decoder_hybrid", "denoised"),
)

WINDOW_ARMS = (
    BenchmarkArm("dicom-window", "dicom", "window"),
    BenchmarkArm("decoder-roundtrip-window", "decoder_hybrid", "roundtrip-window"),
    BenchmarkArm("decoder-denoised-window", "decoder_hybrid", "denoised-window"),
)


def _complex_tensor(tensor: np.ndarray, datatypes: list[str], restore_factor: float) -> np.ndarray:
    dtype_index = {name: idx for idx, name in enumerate(datatypes)}
    if "real" in dtype_index and "imaginary" in dtype_index:
        out = tensor[dtype_index["real"], :] + 1j * tensor[dtype_index["imaginary"], :]
    elif "magnitude" in dtype_index and "phase" in dtype_index:
        phase = tensor[dtype_index["phase"], :]
        if np.min(phase) >= 0.0 and np.max(phase) <= 1.0:
            phase = (phase * 2.0 - 1.0) * np.pi
        out = tensor[dtype_index["magnitude"], :] * np.exp(1j * phase)
    else:
        raise RuntimeError(f"Decoder hybrid export needs real+imaginary or magnitude+phase channels; got {datatypes}")
    return out * restore_factor


def _variant_tensor(
    tensor: np.ndarray,
    acquisitions: list[str],
    datatypes: list[str],
    restore_factor: float,
    variant: str,
) -> tuple[np.ndarray, str]:
    if variant == "off":
        if "edit_off" not in acquisitions:
            raise RuntimeError(f"OFF needs edit_off acquisition; got {acquisitions}")
        return _complex_tensor(tensor[acquisitions.index("edit_off"), :, :], datatypes, restore_factor), "edit_off"
    if variant != "diff":
        raise RuntimeError(f"Unknown variant: {variant}")
    if "difference" in acquisitions:
        return _complex_tensor(tensor[acquisitions.index("difference"), :, :], datatypes, restore_factor), "difference"
    if "edit_on" not in acquisitions or "edit_off" not in acquisitions:
        raise RuntimeError(f"DIFF needs edit_on/edit_off or difference; got {acquisitions}")
    on = _complex_tensor(tensor[acquisitions.index("edit_on"), :, :], datatypes, restore_factor)
    off = _complex_tensor(tensor[acquisitions.index("edit_off"), :, :], datatypes, restore_factor)
    return on - off, "edit_on_minus_edit_off"


def _series_from_label(label: str, known_series: set[str]) -> tuple[str, str]:
    for series in sorted(known_series, key=len, reverse=True):
        prefix = f"{series}_"
        if label.startswith(prefix):
            return series, label[len(prefix):]
    raise RuntimeError(f"Cannot map decoder benchmark label to series/folder: {label}")


def _decoder_index(metadata: dict, arrays: np.lib.npyio.NpzFile, known_series: set[str]) -> dict[tuple[str, str, str], int]:
    labels = arrays["benchmark_labels"] if "benchmark_labels" in arrays.files else np.asarray(["dataset"] * arrays["original"].shape[0])
    ids = list(metadata.get("ids", []))
    index: dict[tuple[str, str, str], int] = {}
    for idx, raw_label in enumerate(labels):
        series, folder = _series_from_label(str(raw_label), known_series)
        sample_id = Path(str(ids[idx]).rstrip("/")).name if idx < len(ids) else str(idx)
        if series in sample_id:
            sample_id = sample_id.split(series, 1)[0]
        index[(series, folder, sample_id)] = idx
        if folder.startswith("MEGA_RAW_"):
            index[(series, folder.replace("MEGA_RAW_", "MEGA_", 1), sample_id)] = idx
        elif folder.startswith("MEGA_"):
            index[(series, folder.replace("MEGA_", "MEGA_RAW_", 1), sample_id)] = idx
    return index


def _full_ppm_grid(length: int, sample_rate: float, hzpppm: float, center_ppm: float) -> np.ndarray:
    return np.linspace(-1, 1, length) * sample_rate / 2.0 / hzpppm + center_ppm


def _model_ppm_grid(metadata: dict, width: int) -> np.ndarray:
    high = float(metadata["high_ppm"])
    low = float(metadata["low_ppm"])
    return np.linspace(high, low, width)


def _decoder_window_overrides(metadata: dict) -> tuple[list[tuple[str, float]], dict[str, float]]:
    high = abs(float(metadata["high_ppm"]))
    low = abs(float(metadata["low_ppm"]))
    ppmst = max(high, low)
    ppmend = min(high, low)
    return [("ppmst", ppmst), ("ppmend", ppmend)], {
        "fit_window_ppmst": ppmst,
        "fit_window_ppmend": ppmend,
    }


def _interp_complex(source_ppm: np.ndarray, source: np.ndarray, target_ppm: np.ndarray) -> np.ndarray:
    order = np.argsort(source_ppm)
    ppm_sorted = source_ppm[order]
    source_sorted = source[order]
    real = np.interp(target_ppm, ppm_sorted, source_sorted.real)
    imag = np.interp(target_ppm, ppm_sorted, source_sorted.imag)
    return real + 1j * imag


def _taper_weights(full_ppm: np.ndarray, high_ppm: float, low_ppm: float, edge_ppm: float) -> np.ndarray:
    lo, hi = sorted((low_ppm, high_ppm))
    weights = np.zeros_like(full_ppm, dtype=np.float64)
    inside = (full_ppm >= lo) & (full_ppm <= hi)
    weights[inside] = 1.0
    if edge_ppm <= 0:
        return weights
    lower_edge = inside & (full_ppm < lo + edge_ppm)
    upper_edge = inside & (full_ppm > hi - edge_ppm)
    weights[lower_edge] = 0.5 - 0.5 * np.cos(np.pi * (full_ppm[lower_edge] - lo) / edge_ppm)
    weights[upper_edge] = 0.5 - 0.5 * np.cos(np.pi * (hi - full_ppm[upper_edge]) / edge_ppm)
    return weights


def _replace_window(
    fid: np.ndarray,
    window_spectrum: np.ndarray,
    *,
    sample_rate: float,
    hzpppm: float,
    center_ppm: float,
    model_ppm: np.ndarray,
    high_ppm: float,
    low_ppm: float,
    taper_edge_ppm: float,
) -> tuple[np.ndarray, dict[str, float]]:
    full_fft = np.fft.fftshift(np.fft.fft(fid))
    full_ppm = _full_ppm_grid(len(full_fft), sample_rate, hzpppm, center_ppm)
    model_ppm = np.asarray(model_ppm, dtype=np.float64)
    window_low = min(-abs(high_ppm), -abs(low_ppm))
    window_high = max(-abs(high_ppm), -abs(low_ppm))

    # Older MRSNet exports used positive ppm values for spectra that correspond
    # to this repo's negative Siemens/LCModel axis. Newer exports can already
    # carry the negative axis. Pick the orientation that overlaps the target
    # replacement window instead of assuming one convention.
    candidates = (model_ppm, -model_ppm)
    overlaps = []
    for candidate in candidates:
        candidate_low = float(np.min(candidate))
        candidate_high = float(np.max(candidate))
        overlaps.append(max(0.0, min(candidate_high, window_high) - max(candidate_low, window_low)))
    target_model_ppm = candidates[int(np.argmax(overlaps))]
    replacement = _interp_complex(target_model_ppm, window_spectrum, full_ppm)
    weights = _taper_weights(full_ppm, window_high, window_low, taper_edge_ppm)
    hybrid_fft = full_fft * (1.0 - weights) + replacement * weights
    hybrid_fid = np.fft.ifft(np.fft.ifftshift(hybrid_fft))
    return hybrid_fid, {
        "hybrid_window_low_ppm": window_low,
        "hybrid_window_high_ppm": window_high,
        "hybrid_model_ppm_low": float(np.min(target_model_ppm)),
        "hybrid_model_ppm_high": float(np.max(target_model_ppm)),
        "hybrid_model_ppm_negated": bool(int(np.argmax(overlaps)) == 1),
        "hybrid_taper_edge_ppm": taper_edge_ppm,
        "hybrid_replaced_bins": int(np.count_nonzero(weights > 0)),
        "hybrid_full_bins": int(len(weights)),
    }


def prepare_decoder_hybrid_jobs(
    benchmark_root: Path,
    basis_root: Path,
    decoder_export: Path,
    metadata_path: Path,
    output: Path,
    *,
    variant: str = "both",
    control_profile: str = "megapress-archive-refined",
    preprocess: str = "none",
    key: str = "210387309",
    source: str = "both",
    taper_edge_ppm: float = 0.05,
    fit_window: str = "full",
    limit_series: int = 0,
    limit_spectra: int = 0,
) -> int:
    metadata = json.loads(metadata_path.read_text())
    arrays = np.load(decoder_export)
    variants = ["off", "diff"] if variant == "both" else [variant]
    sources = ["roundtrip", "denoised"] if source == "both" else [source]
    basis = {current: basis_for_variant(basis_root, current) for current in variants}
    datatypes = list(metadata["datatype"])
    acquisitions = list(metadata["acquisitions"])
    model_ppm = _model_ppm_grid(metadata, arrays["original"].shape[-1])
    control_overrides, fit_window_meta = (None, {"fit_window": "full"})
    if fit_window == "decoder":
        control_overrides, fit_window_meta = _decoder_window_overrides(metadata)
        fit_window_meta = {"fit_window": "decoder", **fit_window_meta}
    elif fit_window != "full":
        raise ValueError(f"Unknown fit window: {fit_window}")

    series_config = load_benchmark_series_config(benchmark_root).ready
    series_items = list(load_benchmark_dicom_config(benchmark_root).ready.items())
    known_series = set(series_config) | {series for series, _ in series_items}
    decoder_by_key = _decoder_index(metadata, arrays, known_series)
    if limit_series > 0:
        series_items = series_items[:limit_series]

    output.mkdir(parents=True, exist_ok=True)
    written = 0
    for series_id, dicom_folder in series_items:
        folder = benchmark_root / series_id / dicom_folder
        series_info = series_config.get(series_id)
        effective_preprocess = preprocess
        if series_info is not None:
            effective_preprocess = resolve_series_preprocess(series_info, "dicom", preprocess)
        samples = sorted(path for path in folder.iterdir() if path.is_dir())
        if limit_spectra > 0:
            samples = samples[:limit_spectra]
        for idx, sample_path in enumerate(samples):
            load_errors: list[str] = []
            try:
                for candidate_path in _alternate_sample_paths(folder, sample_path.name):
                    try:
                        spectra = load_sample_spectra(candidate_path)
                        sample_path = candidate_path
                        break
                    except RuntimeError as exc:
                        load_errors.append(f"{candidate_path}: {exc}")
                else:
                    raise RuntimeError("; ".join(load_errors))
            except RuntimeError as exc:
                print(f"WARNING: skipping decoder hybrid for {series_id}/{sample_path.name}: {exc}", flush=True)
                continue
            decoder_idx = decoder_by_key.get((series_id, sample_path.parent.name, sample_path.name))
            if decoder_idx is None:
                print(
                    "WARNING: skipping decoder hybrid for "
                    f"{series_id}/{sample_path.parent.name}/{sample_path.name}: no decoder export row",
                    flush=True,
                )
                continue
            exported, preprocess_meta, acquisition_sources = export_spectra(spectra, effective_preprocess)
            restore = float(arrays["spectral_norm_factors"][decoder_idx])
            concentrations = load_concentrations(benchmark_root, series_id, sample_path.name)
            for current_variant in variants:
                full_fid = exported[current_variant]
                reference = spectra["edit_off"]
                if fit_window == "decoder":
                    arm_id = "dicom-window"
                    out_dir = output / "arms" / arm_id / series_id / sample_path.parent.name / f"{idx:04d}_{clean_name(sample_path.name)}" / current_variant
                    out_dir.mkdir(parents=True, exist_ok=True)
                    write_raw(out_dir / "data.raw", full_fid, f"{series_id}:{sample_path.name}:dicom-window:{current_variant}")
                    write_control(
                        out_dir / "control.file",
                        basis[current_variant],
                        len(full_fid),
                        float(preprocess_meta["deltat"]),
                        float(preprocess_meta["hzpppm"]),
                        key,
                        control_profile,
                        current_variant,
                        control_overrides=control_overrides,
                    )
                    effective_options = apply_control_overrides(
                        control_options(control_profile, current_variant, hzpppm=float(preprocess_meta["hzpppm"])),
                        control_overrides,
                    )
                    (out_dir / "meta.json").write_text(json.dumps({
                        "series": series_id,
                        "sequence_variant": sample_path.parent.name,
                        "index": idx,
                        "sample": sample_path.name,
                        "id": sample_path.name,
                        "source": "dicom",
                        "input_source": "dicom",
                        "preprocess_profile": "window",
                        "variant": current_variant,
                        "acquisition_source": acquisition_sources[current_variant],
                        "dicom_folder": str(sample_path),
                        "basis": str(basis[current_variant]),
                        "basis_sha256": sha256_file(basis[current_variant]),
                        "control_profile": control_profile,
                        "control_options": effective_options,
                        "control_sha256": sha256_file(out_dir / "control.file"),
                        "raw_sha256": sha256_file(out_dir / "data.raw"),
                        "nunfil": len(full_fid),
                        "concentrations": concentrations,
                        **preprocess_meta,
                        **fit_window_meta,
                    }, indent=2, sort_keys=True))
                    written += 1
                for current_source in sources:
                    tensor_name = "original" if current_source == "roundtrip" else "decoded"
                    window, decoder_acquisition = _variant_tensor(
                        arrays[tensor_name][decoder_idx, :, :, :],
                        acquisitions,
                        datatypes,
                        restore,
                        current_variant,
                    )
                    hybrid_fid, hybrid_meta = _replace_window(
                        full_fid,
                        window,
                        sample_rate=float(preprocess_meta["sample_rate"]),
                        hzpppm=float(preprocess_meta["hzpppm"]),
                        center_ppm=reference.center_ppm,
                        model_ppm=model_ppm,
                        high_ppm=float(metadata["high_ppm"]),
                        low_ppm=float(metadata["low_ppm"]),
                        taper_edge_ppm=taper_edge_ppm,
                    )
                    if fit_window == "decoder":
                        arm_id = "decoder-roundtrip-window" if current_source == "roundtrip" else "decoder-denoised-window"
                        preprocess_profile = "roundtrip-window" if current_source == "roundtrip" else "denoised-window"
                    else:
                        arm_id = "decoder-roundtrip" if current_source == "roundtrip" else "decoder-denoised"
                        preprocess_profile = current_source
                    out_dir = output / "arms" / arm_id / series_id / sample_path.parent.name / f"{idx:04d}_{clean_name(sample_path.name)}" / current_variant
                    out_dir.mkdir(parents=True, exist_ok=True)
                    write_raw(out_dir / "data.raw", hybrid_fid, f"{series_id}:{sample_path.name}:{current_source}:{current_variant}")
                    write_control(
                        out_dir / "control.file",
                        basis[current_variant],
                        len(hybrid_fid),
                        float(preprocess_meta["deltat"]),
                        float(preprocess_meta["hzpppm"]),
                        key,
                        control_profile,
                        current_variant,
                        control_overrides=control_overrides,
                    )
                    effective_options = apply_control_overrides(
                        control_options(control_profile, current_variant, hzpppm=float(preprocess_meta["hzpppm"])),
                        control_overrides,
                    )
                    (out_dir / "meta.json").write_text(json.dumps({
                        "series": series_id,
                        "sequence_variant": sample_path.parent.name,
                        "index": idx,
                        "sample": sample_path.name,
                        "id": sample_path.name,
                        "source": current_source,
                        "input_source": "decoder_hybrid",
                        "preprocess_profile": preprocess_profile,
                        "variant": current_variant,
                        "acquisition_source": f"{acquisition_sources[current_variant]}+decoder_{decoder_acquisition}",
                        "dicom_folder": str(sample_path),
                        "basis": str(basis[current_variant]),
                        "basis_sha256": sha256_file(basis[current_variant]),
                        "control_profile": control_profile,
                        "control_options": effective_options,
                        "control_sha256": sha256_file(out_dir / "control.file"),
                        "raw_sha256": sha256_file(out_dir / "data.raw"),
                        "nunfil": len(hybrid_fid),
                        "concentrations": concentrations,
                        "decoder_export": str(decoder_export),
                        "decoder_metadata": str(metadata_path),
                        "decoder_index": decoder_idx,
                        "decoder_source": tensor_name,
                        "spectral_norm_factor": restore,
                        **preprocess_meta,
                        **fit_window_meta,
                        **hybrid_meta,
                    }, indent=2, sort_keys=True))
                    written += 1
    return written


def run_decoder_hybrid(
    run_root: Path,
    *,
    benchmark_root: Path,
    basis_root: Path,
    decoder_export: Path,
    metadata_path: Path,
    lcmodel_binary: Path,
    result_dir: Path | None = None,
    control_profile: str = "megapress-archive-refined",
    key: str = "210387309",
    variant: str = "both",
    source: str = "both",
    limit_series: int = 0,
    limit_spectra: int = 0,
    fit_window: str = "full",
    force: bool = False,
) -> Path:
    run_root.mkdir(parents=True, exist_ok=True)
    written = prepare_decoder_hybrid_jobs(
        benchmark_root,
        basis_root,
        decoder_export,
        metadata_path,
        run_root,
        variant=variant,
        control_profile=control_profile,
        key=key,
        source=source,
        limit_series=limit_series,
        limit_spectra=limit_spectra,
        fit_window=fit_window,
    )
    arms = []
    candidate_arms = WINDOW_ARMS if fit_window == "decoder" else HYBRID_ARMS
    for arm in candidate_arms:
        arm_dir = run_root / "arms" / arm.arm_id
        if arm_dir.is_dir():
            run_jobs(arm_dir, lcmodel_binary, force=force)
            collect_tables(arm_dir)
            arms.append(arm)
    manifest = {
        "control_profile": control_profile,
        "benchmark_root": str(benchmark_root),
        "decoder_export": str(decoder_export),
        "decoder_metadata": str(metadata_path),
        "fit_window": fit_window,
        "jobs_written": written,
        "arms": [
            {
                "arm_id": arm.arm_id,
                "input_source": arm.input_source,
                "preprocess_profile": arm.preprocess_profile,
                "output": str(run_root / "arms" / arm.arm_id),
                "long_csv": str(run_root / "arms" / arm.arm_id / "lcmodel_quantification_long.csv"),
                "status": "ok",
            }
            for arm in arms
        ],
    }
    (run_root / "benchmark_matrix_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))
    compare_ground_truth_matrix(benchmark_root, run_root, run_root / "ground-truth-comparison", arms)
    if result_dir is not None:
        export_benchmark_results(benchmark_root, run_root, result_dir, run_root.name, arms)
        if fit_window == "decoder":
            from .decoder_diagnostics import diagnose_decoder_window_roundtrip

            diagnose_decoder_window_roundtrip(
                run_root,
                decoder_export,
                metadata_path,
                result_dir / "decoder_window_roundtrip_diagnostics.csv",
            )
    return run_root
