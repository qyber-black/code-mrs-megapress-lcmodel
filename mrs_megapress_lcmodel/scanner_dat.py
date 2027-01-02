from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .basis import basis_for_variant
from .controls import control_options, write_control, write_raw, write_water_raw
from .inventory import load_benchmark_series_config, scanner_dat_inventory, write_csv
from .series_info import resolve_series_preprocess
from .preprocess import (
    PREPROCESS_PROFILES,
    StateAlignment,
    align_state,
    apply_frequency_phase,
    canonical_preprocess,
    hlsvd_water_removal,
    naa_on_to_off,
    process_edit_transients,
    reference_shift_naa,
    weighted_average,
)
from .series_info import Stage1Config, resolve_stage1_config
from .util import clean_name, sha256_file


RAW_TRANSFORMS = ("identity", "conjugate", "negate", "negate-conjugate")
DEFAULT_SCANNER_RAW_SCALE = 3e8
RAW_SCALE_MODES = ("fixed", "sample-max")
SCANNER_RECONSTRUCTION_PROFILES = (
    "water-combine",
    "phasecor-combine",
    "rawcorrect-combine",
    "noise-whitened-svd",
    "phasecor-rawcorrect",
    "pair-aligned-average",
    "diffnaa-combine",
    "phasecor-eco",
    "phasecor-eco-paired",
)
TWIX_COUNTER_NAMES = ("Ave", "Eco", "Set", "Ide", "Lin", "Par", "Sli", "Phs", "Rep", "Seg", "Ida", "Idb", "Idc", "Idd")

from .concentrations import load_concentrations


def prepare_scanner_dat_manifest(benchmark_root: Path, output: Path) -> Path:
    output.mkdir(parents=True, exist_ok=True)
    rows = scanner_dat_inventory(benchmark_root)
    write_csv(output / "scanner_dat_inventory.csv", rows)
    manifest = {
        "status": "inventory_ready_conversion_pending",
        "source": "Siemens scanner .dat files",
        "benchmark_root": str(benchmark_root),
        "jobs": rows,
        "conversion_requirement": (
            "Convert edit_dat files with FID-A/mapVBVD or an equivalent Siemens Twix "
            "MEGAPRESS pipeline before writing LCModel OFF/DIFF RAW files. This workflow "
            "intentionally does not substitute archived LCModel RAW files for scanner data."
        ),
    }
    path = output / "scanner_dat_manifest.json"
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True))
    return path


def twix_measurement(path: Path, object_index: int = -1):
    try:
        import mapvbvd
    except ModuleNotFoundError as exc:
        raise SystemExit(
            "The scanner .dat converter requires the pure-Python mapvbvd package. "
            "Install requirements.txt in the active environment."
        ) from exc

    try:
        obj = mapvbvd.mapVBVD(str(path), quiet=True)
    except IndexError as exc:
        raise RuntimeError(
            f"mapVBVD failed to read {path.name} (file may be truncated or unreadable): {exc}"
        ) from exc
    if isinstance(obj, list):
        if not obj:
            raise RuntimeError(
                f"mapVBVD returned no usable Twix objects for {path.name} "
                f"(file may be truncated or unreadable)"
            )
        obj = obj[object_index]
    return obj


def _profile_flags(reconstruction_profile: str) -> tuple[bool, bool]:
    raw_data_correct = reconstruction_profile in {
        "rawcorrect-combine", "phasecor-rawcorrect", "pair-aligned-average", "phasecor-eco", "phasecor-eco-paired",
    }
    include_auxiliary = reconstruction_profile in {
        "phasecor-combine", "noise-whitened-svd", "phasecor-rawcorrect", "pair-aligned-average",
        "phasecor-eco", "phasecor-eco-paired",
    }
    return raw_data_correct, include_auxiliary


def twix_header_value(meas, *keys: str, default=None):
    current = meas
    for key in keys:
        if hasattr(current, "get"):
            current = current.get(key, default)
        else:
            current = getattr(current, key, default)
        if current is default:
            return default
    return current


def first_positive_header_value(meas, paths: list[tuple[str, ...]]) -> float:
    for path in paths:
        value = twix_header_value(meas, *path, default=0.0) or 0.0
        if isinstance(value, str):
            parts = value.replace(",", " ").split()
            value = parts[0] if parts else 0.0
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if value > 0:
            return value
    return 0.0


def acquisition_counter(image, name: str) -> np.ndarray:
    return np.asarray(getattr(image, name)).ravel().astype(int)


def twix_layout_metadata(image) -> dict[str, object]:
    metadata: dict[str, object] = {}
    for name in ("fullSize", "dataSize", "sqzSize"):
        if hasattr(image, name):
            metadata[f"twix_{name}"] = [int(value) for value in np.asarray(getattr(image, name)).ravel()]
    if hasattr(image, "sqzDims"):
        metadata["twix_sqzDims"] = [str(value) for value in getattr(image, "sqzDims")]
    for name in ("NCol", "NCha", "NAcq", "NLin", "NPar", "NSli", "NAve", "NPhs", "NEco", "NRep", "NSet", "NSeg", "NIde"):
        if hasattr(image, name):
            try:
                metadata[f"twix_{name}"] = int(float(getattr(image, name)))
            except (TypeError, ValueError):
                metadata[f"twix_{name}"] = str(getattr(image, name))
    return metadata


def samples_before_echo(image, sequence: str, acquired_points: int, points: int) -> int:
    """Samples of the data (``points`` long) that lie before the echo.

    The header holds the count in acquired samples, in a place that depends on the sequence
    (as FID-A's io_loadspec_twix reads it): the CMRR sequences (eja_svs_*, svs_slaserVOI_dkd*)
    in the fifth ICE parameter, the WIP sequences svs_edit_529 and svs_edit_859 and svs_se in
    the first cut-off, the others in the first free parameter.
    """
    if "eja_svs_" in sequence or "svs_slaserVOI_dkd" in sequence:
        name, column = "iceParam", 4
    elif "edit_529" in sequence or "edit_859" in sequence or "svs_se" in sequence:
        name, column = "cutOff", 0
    else:
        name, column = "freeParam", 0
    values = getattr(image, name, None)
    if values is None:
        return 0
    counts = np.unique(np.asarray(values)[:, column].astype(int))
    if len(counts) != 1:
        raise RuntimeError(f"the acquisitions differ in their samples before the echo: {counts.tolist()}")
    before = int(counts[0]) * points / acquired_points if acquired_points else float(counts[0])
    if before < 0 or before != int(before) or before >= points:
        raise RuntimeError(f"{int(counts[0])} samples before the echo of {acquired_points} do not fit {points} samples")
    return int(before)


def _twix_array(meas, data_type: str, *, remove_oversampling: bool | None = None, raw_data_correct: bool | None = None) -> np.ndarray | None:
    try:
        image = meas[data_type]
    except KeyError:
        return None
    if remove_oversampling is not None and hasattr(image, "flagRemoveOS"):
        image.flagRemoveOS = bool(remove_oversampling)
    if raw_data_correct is not None and hasattr(image, "flagDoRawDataCorrect"):
        image.flagDoRawDataCorrect = bool(raw_data_correct)
    if getattr(image, "NAcq", 0) == 0:
        return None
    data = np.asarray(image.unsorted())
    if data.ndim != 3:
        return None
    nonfinite_values = int(np.size(data) - np.count_nonzero(np.isfinite(data)))
    if nonfinite_values:
        data = np.nan_to_num(data, copy=True)
    return data


def read_twix_data(
    path: Path,
    require_acquisition_metadata: bool = True,
    *,
    remove_oversampling: bool | None = None,
    raw_data_correct: bool = False,
    include_auxiliary: bool = False,
    twix_object_index: int = -1,
) -> tuple[np.ndarray, dict]:
    meas = twix_measurement(path, object_index=twix_object_index)
    image = meas["image"]
    if remove_oversampling is not None and hasattr(image, "flagRemoveOS"):
        image.flagRemoveOS = bool(remove_oversampling)
    if hasattr(image, "flagDoRawDataCorrect"):
        image.flagDoRawDataCorrect = bool(raw_data_correct)
    data = np.asarray(image.unsorted())
    if data.ndim != 3:
        raise RuntimeError(f"Expected Twix data shaped as (points, coils, acquisitions), got {data.shape} for {path}")
    nonfinite_values = int(np.size(data) - np.count_nonzero(np.isfinite(data)))
    if nonfinite_values:
        data = np.nan_to_num(data, copy=True)
    acquired_points = int(np.asarray(image.fullSize).ravel()[0])
    exported_points = int(np.asarray(image.dataSize).ravel()[0])
    # A sequence may start to record before the echo (eja_svs_mpress of WAND: 26 of the acquired
    # samples); the signal that is kept starts at the echo.
    sequence = str(twix_header_value(meas["hdr"], "Config", "SequenceFileName", default=""))
    before_echo = samples_before_echo(image, sequence, acquired_points, data.shape[0])
    data = data[before_echo:]
    dwell_ns = first_positive_header_value(meas["hdr"], [
        ("Config", "DwellTime"),
        ("Meas", "DwellTime"),
        ("Config", "DwellTimeSig"),
        ("Meas", "DwellTimeSig"),
        ("Meas", "alDwellTime"),
        ("Phoenix", ("sRXSPEC", "alDwellTime", "0")),
        ("MeasYaps", ("sRXSPEC", "alDwellTime", "0")),
    ])
    if dwell_ns <= 0 and require_acquisition_metadata:
        raise RuntimeError(f"No positive Twix DwellTime found in {path}")
    oversampling_factor = acquired_points / exported_points if exported_points else 1.0
    dwell = dwell_ns * 1e-9 * oversampling_factor if dwell_ns > 0 else 0.0
    frequency_hz = first_positive_header_value(meas["hdr"], [
        ("Dicom", "lFrequency"),
        ("Meas", "lFrequency"),
        ("Config", "Frequency"),
        ("Meas", "Frequency"),
        ("Phoenix", ("sTXSPEC", "asNucleusInfo", "0", "lFrequency")),
        ("MeasYaps", ("sTXSPEC", "asNucleusInfo", "0", "lFrequency")),
    ])
    if frequency_hz <= 0 and require_acquisition_metadata:
        raise RuntimeError(f"No positive Twix frequency found in {path}")
    counters = {
        name: acquisition_counter(image, name)
        for name in TWIX_COUNTER_NAMES
        if hasattr(image, name)
    }
    metadata = {
        **twix_layout_metadata(image),
        "sequence": sequence,
        "acquired_points": acquired_points,
        "samples_before_echo_removed": before_echo,
        "exported_points": exported_points,
        "oversampling_removed": bool(getattr(image, "removeOS", False)),
        "oversampling_factor": oversampling_factor,
        "twix_remove_oversampling_requested": remove_oversampling if remove_oversampling is not None else "",
        "twix_raw_data_correct_requested": bool(raw_data_correct),
        "dwell_ns_header": dwell_ns,
        "deltat": dwell,
        "sample_rate": 1.0 / dwell if dwell > 0 else 0.0,
        "hzpppm": frequency_hz / 1e6 if frequency_hz > 0 else 0.0,
        "coils": int(data.shape[1]),
        "acquisitions": int(data.shape[2]),
        "nonfinite_values_replaced": nonfinite_values,
        "counter_unique": {name: sorted(set(values.tolist())) for name, values in counters.items()},
        "_counters": counters,
    }
    if include_auxiliary:
        auxiliary: dict[str, np.ndarray] = {}
        for data_type in ("phasecor", "noise", "refscan", "refscanPC"):
            aux = _twix_array(
                meas,
                data_type,
                remove_oversampling=remove_oversampling,
                raw_data_correct=raw_data_correct,
            )
            if aux is not None:
                if data_type != "noise" and aux.shape[0] == data.shape[0] + before_echo:
                    aux = aux[before_echo:]  # combined with the data point by point
                auxiliary[data_type] = aux
                metadata[f"{data_type}_points"] = int(aux.shape[0])
                metadata[f"{data_type}_coils"] = int(aux.shape[1])
                metadata[f"{data_type}_acquisitions"] = int(aux.shape[2])
        metadata["_auxiliary"] = auxiliary
    return data, metadata


def select_edit_state_counter(
    counters: dict[str, np.ndarray],
    preferred: tuple[str, ...] = ("Ide", "Eco"),
    *,
    counter_name: str | None = None,
) -> tuple[str, np.ndarray]:
    if counter_name:
        values = counters.get(counter_name)
        if values is not None and len(set(values.tolist())) >= 2:
            return counter_name, values
    for name in preferred:
        values = counters.get(name)
        if values is not None and len(set(values.tolist())) >= 2:
            return name, values
    for name, values in counters.items():
        unique = set(values.tolist())
        if len(unique) == 2:
            return name, values
    available = {name: sorted(set(values.tolist())) for name, values in counters.items()}
    raise RuntimeError(f"No two-state Twix edit counter found; available counters: {available}")


def coil_weights_from_water(water_data: np.ndarray, point_index: int = 0) -> np.ndarray:
    water_average = water_data.mean(axis=2)
    signal = water_average[point_index, :]
    amplitudes = np.abs(signal)
    if not np.any(amplitudes):
        raise RuntimeError("Cannot derive coil weights from a zero water-reference signal")
    amplitudes = amplitudes / np.linalg.norm(amplitudes)
    phases = np.exp(-1j * np.angle(signal))
    return amplitudes * phases


def coil_weights_from_svd(data: np.ndarray) -> np.ndarray:
    matrix = np.moveaxis(data[: min(128, data.shape[0]), :, :], 1, -1).reshape(-1, data.shape[1])
    _, _, vh = np.linalg.svd(matrix, full_matrices=False)
    weights = np.conjugate(vh[0])
    norm = np.linalg.norm(weights)
    if norm == 0:
        raise RuntimeError("Cannot derive SVD coil weights from a zero signal")
    return weights / norm


def coil_weights_from_noise_whitened_svd(data: np.ndarray, noise_data: np.ndarray | None) -> np.ndarray:
    if noise_data is None or noise_data.shape[1] != data.shape[1]:
        return coil_weights_from_svd(data)
    noise = np.moveaxis(noise_data, 1, -1).reshape(-1, noise_data.shape[1])
    noise = noise[np.isfinite(noise).all(axis=1)]
    if noise.shape[0] <= noise.shape[1]:
        return coil_weights_from_svd(data)
    covariance = (noise.conj().T @ noise) / max(noise.shape[0] - 1, 1)
    try:
        values, vectors = np.linalg.eigh(covariance)
    except np.linalg.LinAlgError:
        return coil_weights_from_svd(data)
    values = np.maximum(values, np.max(values) * 1e-8)
    whitening = vectors @ np.diag(1.0 / np.sqrt(values)) @ vectors.conj().T
    whitened = np.einsum("pca,bc->pba", data, whitening.conj())
    whitened_weights = coil_weights_from_svd(whitened)
    weights = whitening.conj().T @ whitened_weights
    norm = np.linalg.norm(weights)
    if norm == 0:
        return coil_weights_from_svd(data)
    return weights / norm


def combine_coils(data: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return np.sum(data * weights[None, :, None], axis=1)


def combine_coils_phasecor(data: np.ndarray, phasecor_data: np.ndarray) -> np.ndarray:
    if phasecor_data.shape[1] != data.shape[1]:
        raise RuntimeError("Phasecor data do not have the same number of coils as edit data")
    npoints = min(data.shape[0], phasecor_data.shape[0])
    if npoints != data.shape[0]:
        data = data[:npoints, :, :]
    phase_reference = phasecor_data[:npoints, :, :].mean(axis=2)
    scale = np.linalg.norm(phase_reference, axis=1)
    scale[scale == 0] = 1.0
    weights = np.conjugate(phase_reference) / scale[:, None]
    return np.sum(data * weights[:, :, None], axis=1)


def combine_coils_phasecor_per_acquisition(data: np.ndarray, phasecor_data: np.ndarray) -> np.ndarray:
    if phasecor_data.shape[1] != data.shape[1]:
        raise RuntimeError("Phasecor data do not have the same number of coils as edit data")
    npoints = min(data.shape[0], phasecor_data.shape[0])
    nacq = min(data.shape[2], phasecor_data.shape[2])
    if nacq == 0:
        raise RuntimeError("Phasecor data contain no acquisitions")
    data = data[:npoints, :, :nacq]
    phasecor = phasecor_data[:npoints, :, :nacq]
    scale = np.linalg.norm(phasecor, axis=1)
    scale[scale == 0] = 1.0
    weights = np.conjugate(phasecor) / scale[:, None, :]
    return np.sum(data * weights, axis=1)


def expand_phasecor_to_edit_acquisitions(
    phasecor_data: np.ndarray,
    edit_counters: dict[str, np.ndarray],
    *,
    n_edit_acquisitions: int,
    block_counter: str = "Set",
) -> np.ndarray | None:
    n_pc = int(phasecor_data.shape[2])
    if n_pc == n_edit_acquisitions:
        return phasecor_data
    block = edit_counters.get(block_counter)
    if block is None or len(block) != n_edit_acquisitions:
        return None
    unique_blocks = sorted({int(value) for value in block.tolist()})
    if not unique_blocks:
        return None
    if len(unique_blocks) == n_pc:
        block_to_pc = {value: index for index, value in enumerate(unique_blocks)}
    elif len(unique_blocks) > n_pc:
        block_to_pc = {value: index % n_pc for index, value in enumerate(unique_blocks)}
    else:
        return None
    indices = np.array([block_to_pc[int(value)] for value in block], dtype=int)
    return phasecor_data[:, :, indices]


def transform_fid(fid: np.ndarray, transform: str) -> np.ndarray:
    if transform == "identity":
        return fid
    if transform == "conjugate":
        return np.conjugate(fid)
    if transform == "negate":
        return -fid
    if transform == "negate-conjugate":
        return -np.conjugate(fid)
    raise ValueError(f"Unknown scanner RAW transform: {transform}")


def scale_spectra(
    spectra: dict[str, np.ndarray],
    raw_scale: float,
    raw_scale_mode: str,
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    if raw_scale_mode not in RAW_SCALE_MODES:
        raise ValueError(f"Unknown scanner RAW scale mode: {raw_scale_mode}")
    if raw_scale_mode == "fixed":
        effective_scale = float(raw_scale)
        reference_max = ""
    else:
        reference_max = max((float(np.max(np.abs(fid))) for fid in spectra.values() if len(fid)), default=0.0)
        effective_scale = float(raw_scale) / reference_max if reference_max > 0 else float(raw_scale)
    return (
        {name: fid * effective_scale for name, fid in spectra.items()},
        {
            "raw_scale": float(raw_scale),
            "raw_scale_mode": raw_scale_mode,
            "raw_scale_effective": effective_scale,
            "raw_scale_reference_max_magnitude": reference_max,
        },
    )


def coil_weights_diff_naa(
    data: np.ndarray,
    off_mask: np.ndarray,
    on_mask: np.ndarray,
) -> np.ndarray:
    off_mean = data[:, :, off_mask].mean(axis=2)
    on_mean = data[:, :, on_mask].mean(axis=2)
    diff = on_mean - off_mean
    peak_index = int(np.argmax(np.abs(diff[:, 0]))) if diff.shape[1] else 0
    signal = diff[peak_index, :]
    amplitudes = np.abs(signal)
    if not np.any(amplitudes):
        return coil_weights_from_svd(data)
    amplitudes = amplitudes / np.linalg.norm(amplitudes)
    phases = np.exp(-1j * np.angle(signal))
    return amplitudes * phases


def coil_weights_hall(data: np.ndarray) -> np.ndarray:
    return coil_weights_from_svd(data)


def coil_weights_hybrid(
    edit_data: np.ndarray,
    water_data: np.ndarray | None,
    off_mask: np.ndarray,
    on_mask: np.ndarray,
) -> tuple[np.ndarray, str, bool]:
    if water_data is not None and water_data.shape[1] == edit_data.shape[1]:
        try:
            return coil_weights_from_water(water_data), "water", False
        except RuntimeError:
            pass
    off_only = edit_data[:, :, off_mask]
    if off_only.size == 0:
        return coil_weights_from_svd(edit_data), "svd", True
    return coil_weights_from_svd(off_only), "svd_edit_off", True


def select_pair_counter(counters: dict[str, np.ndarray], edit_counter_name: str, edit_counter: np.ndarray, off_value: int, on_value: int) -> tuple[str, np.ndarray] | tuple[str, None]:
    for name in ("Set", "Ave", "Rep", "Phs"):
        values = counters.get(name)
        if values is None or name == edit_counter_name or len(values) != len(edit_counter):
            continue
        unique_values = sorted(set(values.tolist()))
        if len(unique_values) <= 1:
            continue
        complete_pairs = 0
        for value in unique_values:
            pair_mask = values == value
            pair_states = set(edit_counter[pair_mask].tolist())
            if off_value in pair_states and on_value in pair_states:
                complete_pairs += 1
        if complete_pairs >= max(1, len(unique_values) // 2):
            return name, values
    return "", None


def paired_edit_transients(
    combined: np.ndarray,
    counters: dict[str, np.ndarray],
    edit_counter_name: str,
    edit_counter: np.ndarray,
    off_value: int,
    on_value: int,
) -> tuple[np.ndarray, np.ndarray, dict[str, object]]:
    pair_counter_name, pair_counter = select_pair_counter(counters, edit_counter_name, edit_counter, off_value, on_value)
    if pair_counter is None:
        off_mask = edit_counter == off_value
        on_mask = edit_counter == on_value
        return combined[:, off_mask], combined[:, on_mask], {
            "scan_pair_counter": "",
            "scan_complete_pairs": 0,
            "scan_pairing_fallback": True,
        }

    off_transients: list[np.ndarray] = []
    on_transients: list[np.ndarray] = []
    for value in sorted(set(pair_counter.tolist())):
        pair_mask = pair_counter == value
        off_idx = np.flatnonzero(pair_mask & (edit_counter == off_value))
        on_idx = np.flatnonzero(pair_mask & (edit_counter == on_value))
        if len(off_idx) == 0 or len(on_idx) == 0:
            continue
        off_transients.append(combined[:, off_idx].mean(axis=1))
        on_transients.append(combined[:, on_idx].mean(axis=1))
    if not off_transients or not on_transients:
        off_mask = edit_counter == off_value
        on_mask = edit_counter == on_value
        return combined[:, off_mask], combined[:, on_mask], {
            "scan_pair_counter": pair_counter_name,
            "scan_complete_pairs": 0,
            "scan_pairing_fallback": True,
        }
    return np.column_stack(off_transients), np.column_stack(on_transients), {
        "scan_pair_counter": pair_counter_name,
        "scan_complete_pairs": len(off_transients),
        "scan_pairing_fallback": False,
    }


def _paired_alignment_weights(off_aligned: StateAlignment, on_aligned: StateAlignment) -> tuple[StateAlignment, StateAlignment, int]:
    if off_aligned.keep.shape != on_aligned.keep.shape:
        return off_aligned, on_aligned, 0
    keep = off_aligned.keep & on_aligned.keep
    if not np.any(keep):
        keep = np.ones_like(keep, dtype=bool)
    weights = 1.0 / np.maximum((off_aligned.residuals + on_aligned.residuals) / 2.0, 1e-6) ** 2
    weights[~keep] = 0.0
    if np.sum(weights) == 0:
        weights = keep.astype(float)
    weights = weights / np.sum(weights)
    rejected = int(len(keep) - np.sum(keep))
    return (
        StateAlignment(off_aligned.fids, off_aligned.shifts_hz, off_aligned.phases_deg, off_aligned.residuals, weights, keep),
        StateAlignment(on_aligned.fids, on_aligned.shifts_hz, on_aligned.phases_deg, on_aligned.residuals, weights, keep),
        rejected,
    )


def process_scan_preprocessed(
    combined: np.ndarray,
    counters: dict[str, np.ndarray],
    edit_counter_name: str,
    edit_counter: np.ndarray,
    off_value: int,
    on_value: int,
    dwell: float,
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    off_transients, on_transients, pair_meta = paired_edit_transients(
        combined,
        counters,
        edit_counter_name,
        edit_counter,
        off_value,
        on_value,
    )
    off_aligned = align_state(off_transients, dwell, iterations=3, reject=True, max_shift_hz=30.0)
    on_aligned = align_state(on_transients, dwell, iterations=3, reject=True, max_shift_hz=30.0)
    off_aligned, on_aligned, rejected_pairs = _paired_alignment_weights(off_aligned, on_aligned)
    off = weighted_average(off_aligned)
    on = weighted_average(on_aligned)
    diagnostics = {
        "preprocess_profile": "pair-aligned-average",
        "preprocess_effective_profile": "pair-aligned-average",
        "preprocess_sequence_variant": "",
        "scan_transient_alignment": True,
        "scan_pair_preserved": True,
        "scan_rejected_pairs": rejected_pairs,
        "scan_off_shift_median_hz": float(np.median(off_aligned.shifts_hz)),
        "scan_on_shift_median_hz": float(np.median(on_aligned.shifts_hz)),
        "scan_off_phase_median_deg": float(np.median(off_aligned.phases_deg)),
        "scan_on_phase_median_deg": float(np.median(on_aligned.phases_deg)),
        "scan_off_residual_median": float(np.median(off_aligned.residuals)),
        "scan_on_residual_median": float(np.median(on_aligned.residuals)),
        **pair_meta,
    }
    return {"off": off, "diff": on - off}, diagnostics


def process_stage1_paired(
    combined: np.ndarray,
    counters: dict[str, np.ndarray],
    edit_counter_name: str,
    edit_counter: np.ndarray,
    off_value: int,
    on_value: int,
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    off_transients, on_transients, pair_meta = paired_edit_transients(
        combined,
        counters,
        edit_counter_name,
        edit_counter,
        off_value,
        on_value,
    )
    off = off_transients.mean(axis=1) if off_transients.ndim > 1 else off_transients
    on = on_transients.mean(axis=1) if on_transients.ndim > 1 else on_transients
    diagnostics = {
        "stage1_pair_transients": True,
        **pair_meta,
    }
    return {"off": off, "diff": on - off}, diagnostics


def finalize_stage1_spectra(
    spectra: dict[str, np.ndarray],
    dwell: float,
    hzpppm: float,
    *,
    water_removal: bool,
    reference_off: bool,
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    """Apply residual-water removal and OFF frequency referencing to the final spectra.

    Referencing is derived from the OFF sub-spectrum (where NAA is the dominant
    singlet near 2.01 ppm) and the same frequency shift is applied to DIFF so the
    two stay on a common axis. Both operations are no-ops without valid timing
    metadata. Runs after coil combine / averaging / any stage-2 preprocessing.
    """
    meta: dict[str, object] = {
        "stage1_water_removed": False,
        "stage1_water_components_removed": 0,
        "stage1_reference_applied": False,
        "stage1_off_reference_shift_hz": 0.0,
    }
    off = spectra.get("off")
    diff = spectra.get("diff")
    if off is None:
        return spectra, meta
    if water_removal and dwell > 0 and hzpppm > 0:
        off, removed = hlsvd_water_removal(off, dwell, hzpppm)
        components = removed
        if diff is not None:
            diff, removed_diff = hlsvd_water_removal(diff, dwell, hzpppm)
            components = max(components, removed_diff)
        meta["stage1_water_removed"] = components > 0
        meta["stage1_water_components_removed"] = int(components)
    if reference_off and dwell > 0 and hzpppm > 0:
        off, shift_hz = reference_shift_naa(off, dwell, hzpppm, search_ppm=0.35)
        if diff is not None and shift_hz != 0.0:
            diff = apply_frequency_phase(diff, dwell, shift_hz, 0.0)
        meta["stage1_reference_applied"] = True
        meta["stage1_off_reference_shift_hz"] = float(shift_hz)
    out = dict(spectra)
    out["off"] = off
    if diff is not None:
        out["diff"] = diff
    return out, meta


def warn_if_states_are_exchanged(path: Path, naa_ratio: float) -> bool:
    """Say so if NAA is more than twice as high with editing on as off."""
    if not naa_ratio > 2.0:
        return False
    print(f"WARNING: {path}: NAA is {naa_ratio:.1f} times as high with editing on as off; "
          "check the edit_counter of the series", flush=True)
    return True


def convert_edit_dat(
    edit_dat: Path,
    water_reference_dat: Path | None,
    coil_combine: str = "water",
    edit_off_ide: int = 1,
    edit_on_ide: int = 0,
    preprocess: str = "none",
    reconstruction_profile: str = "water-combine",
    raw_scale: float = 1.0,
    raw_scale_mode: str = "fixed",
    raw_transform: str = "conjugate",
    sequence_variant: str = "",
    stage1: Stage1Config | None = None,
    edit_counter_name: str | None = None,
    twix_object_index: int = -1,
    sequence_family: str = "",
) -> tuple[dict[str, np.ndarray], dict]:
    pair_transients = False
    water_removal = True
    reference_off = True
    if stage1 is not None:
        reconstruction_profile = stage1.profile
        coil_combine = stage1.coil_combine
        edit_off_ide = stage1.edit_counter.off
        edit_on_ide = stage1.edit_counter.on
        edit_counter_name = stage1.edit_counter.name
        raw_transform = stage1.raw_transform
        raw_scale = stage1.raw_scale
        raw_scale_mode = stage1.raw_scale_mode
        twix_object_index = stage1.twix_object_index
        pair_transients = stage1.pair_transients or stage1.profile == "phasecor-eco-paired"
        water_removal = stage1.water_removal
        reference_off = stage1.reference_off
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown scanner RAW transform: {raw_transform}")
    if raw_scale_mode not in RAW_SCALE_MODES:
        raise ValueError(f"Unknown scanner RAW scale mode: {raw_scale_mode}")
    if reconstruction_profile not in SCANNER_RECONSTRUCTION_PROFILES:
        raise ValueError(f"Unknown scanner reconstruction profile: {reconstruction_profile}")
    raw_data_correct, include_auxiliary = _profile_flags(reconstruction_profile)
    if reconstruction_profile == "diffnaa-combine":
        include_auxiliary = False
    edit_data, edit_meta = read_twix_data(
        edit_dat,
        raw_data_correct=raw_data_correct,
        include_auxiliary=include_auxiliary,
        twix_object_index=twix_object_index,
    )
    auxiliary = edit_meta.pop("_auxiliary", {})
    water_meta = {}
    water_fid = None
    coil_combine_fallback = False
    counters = edit_meta.pop("_counters")
    counter_name, edit_counter = select_edit_state_counter(counters, counter_name=edit_counter_name)
    off_mask = edit_counter == edit_off_ide
    on_mask = edit_counter == edit_on_ide
    if not np.any(off_mask) or not np.any(on_mask):
        raise RuntimeError(
            f"Expected {counter_name} states {edit_off_ide}/{edit_on_ide} in {edit_dat}; "
            f"found {sorted(set(edit_counter.tolist()))}"
        )

    effective_coil_combine = "hybrid" if preprocess == "dat-water-svd-hybrid" else coil_combine
    water_data = None
    if water_reference_dat and water_reference_dat.is_file():
        water_data, water_meta = read_twix_data(
            water_reference_dat,
            require_acquisition_metadata=False,
            raw_data_correct=raw_data_correct,
            twix_object_index=twix_object_index,
        )

    phasecor_data = auxiliary.get("phasecor")
    noise_data = auxiliary.get("noise")
    pointwise_combined = None
    phasecor_mode = ""
    use_phasecor = effective_coil_combine == "phasecor" or reconstruction_profile in {
        "phasecor-combine", "phasecor-rawcorrect", "phasecor-eco", "phasecor-eco-paired",
    }
    if use_phasecor and phasecor_data is not None:
        try:
            if phasecor_data.shape[2] == edit_data.shape[2]:
                pointwise_combined = combine_coils_phasecor_per_acquisition(edit_data, phasecor_data)
                phasecor_mode = "per_acquisition"
                weight_source = "phasecor_pointwise"
                weights = np.ones(edit_data.shape[1], dtype=np.complex128)
            elif reconstruction_profile in {"phasecor-combine", "phasecor-rawcorrect"}:
                pointwise_combined = combine_coils_phasecor(edit_data, phasecor_data)
                phasecor_mode = "global_mean"
                weight_source = "phasecor_pointwise"
                weights = np.ones(edit_data.shape[1], dtype=np.complex128)
            else:
                expanded = expand_phasecor_to_edit_acquisitions(
                    phasecor_data,
                    counters,
                    n_edit_acquisitions=int(edit_data.shape[2]),
                )
                if expanded is not None and expanded.shape[2] == edit_data.shape[2]:
                    pointwise_combined = combine_coils_phasecor_per_acquisition(edit_data, expanded)
                    phasecor_mode = "broadcast_set"
                    weight_source = "phasecor_pointwise"
                    weights = np.ones(edit_data.shape[1], dtype=np.complex128)
                else:
                    phasecor_mode = "acquisition_count_mismatch"
        except RuntimeError:
            pointwise_combined = None
            phasecor_mode = ""

    if pointwise_combined is not None:
        combined = pointwise_combined
    elif reconstruction_profile in {"noise-whitened-svd", "pair-aligned-average"}:
        weights = coil_weights_from_noise_whitened_svd(edit_data, noise_data)
        weight_source = "noise_whitened_svd" if noise_data is not None and noise_data.shape[1] == edit_data.shape[1] else "svd"
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine == "diff_naa":
        weights = coil_weights_diff_naa(edit_data, off_mask, on_mask)
        weight_source = "diff_naa"
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine == "hall":
        weights = coil_weights_hall(edit_data)
        weight_source = "hall"
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine == "hybrid":
        weights, weight_source, coil_combine_fallback = coil_weights_hybrid(edit_data, water_data, off_mask, on_mask)
        if water_data is not None and water_data.shape[0] == edit_data.shape[0]:
            water_fid = combine_coils(water_data, weights).mean(axis=1)
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine == "water" and water_data is not None and water_data.shape[1] == edit_data.shape[1]:
        weights = coil_weights_from_water(water_data)
        if water_data.shape[0] == edit_data.shape[0]:
            water_fid = combine_coils(water_data, weights).mean(axis=1)
        weight_source = "water"
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine in {"water", "svd"}:
        weights = coil_weights_from_svd(edit_data)
        weight_source = "svd"
        coil_combine_fallback = effective_coil_combine == "water"
        combined = combine_coils(edit_data, weights)
    elif effective_coil_combine == "phasecor":
        weights = coil_weights_from_svd(edit_data)
        weight_source = "svd"
        coil_combine_fallback = True
        combined = combine_coils(edit_data, weights)
    else:
        raise ValueError(f"Unknown coil-combine method: {effective_coil_combine}")

    # Make a coil-combined water reference available for eddy-current correction
    # regardless of the edit-data coil-combine method. Previously water_fid was only
    # set on the water/hybrid branches, so the phasecor/svd/diff_naa profiles (the
    # per-series defaults) could never run Klose ECC even when a stage-2 profile
    # requested it. The water reference is combined on its own via Roemer weights.
    if water_fid is None and water_data is not None:
        if water_data.shape[1] == edit_data.shape[1] and water_data.shape[0] == edit_data.shape[0]:
            try:
                water_weights = coil_weights_from_water(water_data)
                water_fid = combine_coils(water_data, water_weights).mean(axis=1)
            except RuntimeError:
                water_fid = None

    # The steps below look for peaks at their chemical shifts, so they need the signal in the
    # convention of ppm_axis.
    combined = transform_fid(combined, raw_transform)
    if water_fid is not None:
        water_fid = transform_fid(water_fid, raw_transform)

    if reconstruction_profile == "pair-aligned-average":
        spectra, preprocessing_meta = process_scan_preprocessed(
            combined,
            counters,
            counter_name,
            edit_counter,
            edit_off_ide,
            edit_on_ide,
            float(edit_meta["deltat"]),
        )
        preprocessing_meta["preprocess_sequence_variant"] = sequence_variant
    elif pair_transients:
        off_transients, on_transients, pair_meta = paired_edit_transients(
            combined,
            counters,
            counter_name,
            edit_counter,
            edit_off_ide,
            edit_on_ide,
        )
        if preprocess == "none":
            off = off_transients.mean(axis=1) if off_transients.ndim > 1 else off_transients
            on = on_transients.mean(axis=1) if on_transients.ndim > 1 else on_transients
            spectra = {"off": off, "diff": on - off}
            preprocessing_meta = {
                **pair_meta,
                "stage1_pair_transients": True,
                "preprocess_profile": "none",
                "preprocess_effective_profile": "none",
                "preprocess_sequence_variant": sequence_variant,
            }
        else:
            spectra, stage2_meta = process_edit_transients(
                off_transients,
                on_transients,
                float(edit_meta["deltat"]),
                profile=preprocess,
                water_fid=water_fid,
                sequence_variant=sequence_variant,
                hzpppm=float(edit_meta.get("hzpppm", 0.0) or 0.0),
            )
            preprocessing_meta = {
                **pair_meta,
                **stage2_meta,
                "stage1_pair_transients": True,
                "preprocess_sequence_variant": sequence_variant,
            }
    else:
        spectra, preprocessing_meta = process_edit_transients(
            combined[:, off_mask],
            combined[:, on_mask],
            float(edit_meta["deltat"]),
            profile=preprocess,
            water_fid=water_fid,
            sequence_variant=sequence_variant,
            hzpppm=float(edit_meta.get("hzpppm", 0.0) or 0.0),
        )
    naa_ratio = naa_on_to_off(
        spectra["off"], spectra["off"] + spectra["diff"], float(edit_meta["deltat"]),
        float(edit_meta.get("hzpppm", 0.0) or 0.0),
    )
    warn_if_states_are_exchanged(edit_dat, naa_ratio)
    spectra, stage1_finalize_meta = finalize_stage1_spectra(
        spectra,
        float(edit_meta["deltat"]),
        float(edit_meta.get("hzpppm", 0.0) or 0.0),
        water_removal=water_removal,
        reference_off=reference_off,
    )
    spectra, scale_meta = scale_spectra(spectra, raw_scale, raw_scale_mode)
    # Water-unsuppressed reference for optional LCModel water scaling (FILH2O). Put it on
    # the SAME amplitude scale as the metabolite FIDs (same effective scale, no
    # water removal / referencing) and match the metabolite FID length. Kept under a "water"
    # key that callers may consume for data.h2o; it is not an edit variant.
    if water_fid is not None and "off" in spectra and len(spectra["off"]):
        water_out = water_fid
        target_len = len(spectra["off"])
        if len(water_out) >= target_len:
            water_out = water_out[:target_len]
        else:
            water_out = np.pad(water_out, (0, target_len - len(water_out)))
        spectra["water"] = water_out * float(scale_meta.get("raw_scale_effective", 1.0))
    metadata = {
        **edit_meta,
        "water_reference_available": bool(water_fid is not None),
        "sequence_family": sequence_family,
        "stage1_profile": reconstruction_profile,
        "stage1_twix_object_index": twix_object_index,
        "reconstruction_profile": reconstruction_profile,
        "reconstruction_raw_data_correct": raw_data_correct,
        "reconstruction_phasecor_available": phasecor_data is not None,
        "reconstruction_noise_available": noise_data is not None,
        "reconstruction_pointwise_coil_combine": pointwise_combined is not None,
        "coil_combine_phasecor_mode": phasecor_mode,
        "coil_combine": weight_source,
        "coil_combine_requested": effective_coil_combine if preprocess == "dat-water-svd-hybrid" else coil_combine,
        "coil_combine_fallback": coil_combine_fallback,
        "coil_weight_source": weight_source,
        "coil_weights_real": [float(value.real) for value in weights],
        "coil_weights_imag": [float(value.imag) for value in weights],
        "edit_state_counter": counter_name,
        "edit_naa_on_to_off": naa_ratio,
        "edit_off_ide": edit_off_ide,
        "edit_on_ide": edit_on_ide,
        "edit_off_averages": int(np.sum(off_mask)),
        "edit_on_averages": int(np.sum(on_mask)),
        "edit_nonfinite_values_replaced": edit_meta.get("nonfinite_values_replaced", 0),
        "water_nonfinite_values_replaced": water_meta.get("nonfinite_values_replaced", 0),
        "water_reference_sequence": water_meta.get("sequence", ""),
        "water_reference_usable_for_ecc": bool(water_fid is not None),
        "raw_transform": raw_transform,
        "stage1_water_removal_requested": bool(water_removal),
        "stage1_reference_off_requested": bool(reference_off),
        **stage1_finalize_meta,
        **scale_meta,
        **preprocessing_meta,
    }
    return spectra, metadata


def _resolve_row_stage1(
    series_info,
    *,
    reconstruction_profile: str,
    coil_combine: str,
    edit_off_ide: int,
    edit_on_ide: int,
    raw_scale: float,
    raw_scale_mode: str,
    raw_transform: str,
) -> Stage1Config:
    stage1 = series_info.stage1
    dev_override = (
        reconstruction_profile != "water-combine"
        or coil_combine != "water"
        or edit_off_ide != 1
        or edit_on_ide != 0
        or raw_scale != DEFAULT_SCANNER_RAW_SCALE
        or raw_scale_mode != "fixed"
        or raw_transform != "conjugate"
    )
    if not dev_override:
        return stage1
    return resolve_stage1_config(
        reconstruction_profile,
        {
            "twix_object_index": stage1.twix_object_index,
            "edit_counter": stage1.edit_counter.to_dict(),
            "coil_combine": coil_combine,
            "raw_transform": raw_transform,
            "raw_scale_mode": raw_scale_mode,
            "raw_scale": raw_scale,
        },
    )


def prepare_scanner_raw_jobs(
    benchmark_root: Path,
    basis_root: Path,
    output: Path,
    variant: str = "both",
    control_profile: str = "megapress-fit-phase",
    key: str = "210387309",
    coil_combine: str = "water",
    edit_off_ide: int = 1,
    edit_on_ide: int = 0,
    preprocess: str = "none",
    reconstruction_profile: str = "water-combine",
    raw_scale: float = DEFAULT_SCANNER_RAW_SCALE,
    raw_scale_mode: str = "fixed",
    raw_transform: str = "conjugate",
    limit: int = 0,
    series_filter: set[str] | None = None,
    stage1_override: Stage1Config | None = None,
    water_scaling: bool = False,
) -> int:
    preprocess = canonical_preprocess(preprocess)
    if preprocess not in PREPROCESS_PROFILES:
        raise ValueError(f"Unknown scanner preprocessing profile: {preprocess}")
    if reconstruction_profile not in SCANNER_RECONSTRUCTION_PROFILES:
        raise ValueError(f"Unknown scanner reconstruction profile: {reconstruction_profile}")
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown scanner RAW transform: {raw_transform}")
    if raw_scale_mode not in RAW_SCALE_MODES:
        raise ValueError(f"Unknown scanner RAW scale mode: {raw_scale_mode}")
    variants = ["off", "diff"] if variant == "both" else [variant]
    basis = {current: basis_for_variant(basis_root, current) for current in variants}
    series_config = load_benchmark_series_config(benchmark_root).ready
    rows = [row for row in scanner_dat_inventory(benchmark_root) if row["status"] == "ok"]
    if series_filter:
        rows = [row for row in rows if row["series"] in series_filter]
    if limit > 0:
        rows = rows[:limit]
    output.mkdir(parents=True, exist_ok=True)
    records = []
    written = 0
    for row in rows:
        edit_dat = Path(row["edit_dat"])
        water_reference = Path(row["water_reference_dat"]) if row.get("water_reference_dat") else None
        series_info = series_config[row["series"]]
        if stage1_override is not None:
            stage1 = stage1_override
        else:
            stage1 = _resolve_row_stage1(
                series_info,
                reconstruction_profile=reconstruction_profile,
                coil_combine=coil_combine,
                edit_off_ide=edit_off_ide,
                edit_on_ide=edit_on_ide,
                raw_scale=raw_scale,
                raw_scale_mode=raw_scale_mode,
                raw_transform=raw_transform,
            )
        # Resolve the preprocess profile per variant so OFF and DIFF can use
        # different stage-2 profiles (e.g. OFF -> dat-realign-full, DIFF -> none).
        # Unless "auto" is requested, as in the matrix and sweep arms,
        # both variants resolve to the same profile and a single reconstruction runs.
        variant_preprocess = {
            current: resolve_series_preprocess(series_info, "scanner_dat", preprocess, variant=current)
            for current in variants
        }
        profiles_needed: dict[str, list[str]] = {}
        for current, prof in variant_preprocess.items():
            profiles_needed.setdefault(prof, []).append(current)
        spectra_by_variant: dict[str, np.ndarray] = {}
        water_by_variant: dict[str, np.ndarray] = {}
        meta_by_variant: dict[str, dict] = {}
        failed = False
        for prof, prof_variants in profiles_needed.items():
            try:
                prof_spectra, prof_meta = convert_edit_dat(
                    edit_dat,
                    water_reference,
                    preprocess=prof,
                    sequence_variant=row["sequence_variant"],
                    stage1=stage1,
                    sequence_family=series_info.sequence_family,
                )
            except Exception as exc:
                print(
                    f"WARNING: skipping scanner .dat export for {row['series']}/{row['sample']} "
                    f"({edit_dat.name}): {exc}",
                    flush=True,
                )
                failed = True
                break
            if prof_meta.get("coil_combine_fallback"):
                print(
                    f"WARNING: coil_combine=water requested but SVD fallback used for "
                    f"{row['series']}/{row['sample']} ({edit_dat.name})",
                    flush=True,
                )
            for current in prof_variants:
                spectra_by_variant[current] = prof_spectra[current]
                meta_by_variant[current] = prof_meta
                if "water" in prof_spectra:
                    water_by_variant[current] = prof_spectra["water"]
        if failed:
            continue
        concentrations = load_concentrations(benchmark_root, row["series"], row["sample"])
        for current_variant in variants:
            fid = spectra_by_variant[current_variant]
            conversion_meta = meta_by_variant[current_variant]
            out_dir = output / row["series"] / row["sequence_variant"] / f"{int(row['index']):04d}_{clean_name(row['sample'])}" / current_variant
            out_dir.mkdir(parents=True, exist_ok=True)
            write_raw(out_dir / "data.raw", fid, f"{row['series']}:{row['sample']}:{current_variant}:scanner-dat")
            use_water = water_scaling and current_variant in water_by_variant
            if use_water:
                write_water_raw(
                    out_dir / "data.h2o",
                    water_by_variant[current_variant],
                    f"{row['series']}:{row['sample']}:water:scanner-dat",
                )
            write_control(
                out_dir / "control.file",
                basis[current_variant],
                len(fid),
                float(conversion_meta["deltat"]),
                float(conversion_meta["hzpppm"]),
                key,
                control_profile,
                current_variant,
                water_reference=use_water,
            )
            meta = {
                "series": row["series"],
                "sequence_variant": row["sequence_variant"],
                "index": int(row["index"]),
                "sample": row["sample"],
                "id": row["sample"],
                "source": "scanner_dat",
                "input_source": "scanner_dat",
                "preprocess_profile": conversion_meta.get("preprocess_profile", preprocess),
                "variant": current_variant,
                "basis": str(basis[current_variant]),
                "basis_sha256": sha256_file(basis[current_variant]),
                "control_profile": control_profile,
                "control_options": control_options(control_profile, current_variant),
                "control_sha256": sha256_file(out_dir / "control.file"),
                "raw_sha256": sha256_file(out_dir / "data.raw"),
                "edit_dat": str(edit_dat),
                "edit_dat_sha256": row["edit_dat_sha256"],
                "water_reference_dat": str(water_reference or ""),
                "water_reference_sha256": row.get("water_reference_sha256", ""),
                "nunfil": len(fid),
                "concentrations": concentrations,
                **conversion_meta,
            }
            (out_dir / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
            records.append(meta)
            written += 1
    (output / "scanner_raw_manifest.json").write_text(json.dumps(records, indent=2, sort_keys=True))
    return written
