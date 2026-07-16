from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from .decoder_hybrid import _full_ppm_grid, _interp_complex, _model_ppm_grid, _variant_tensor


WINDOW_ARMS = ("dicom-window", "decoder-roundtrip-window", "decoder-denoised-window")
SOURCE_TO_ARRAY = {
    "decoder-roundtrip-window": "original",
    "decoder-denoised-window": "decoded",
}


def _read_raw(path: Path) -> np.ndarray:
    values: list[complex] = []
    in_data = False
    with path.open() as handle:
        for line in handle:
            if line.strip() == "$END":
                in_data = True
                continue
            if not in_data:
                continue
            parts = line.split()
            if len(parts) >= 2:
                values.append(float(parts[0]) + 1j * float(parts[1]))
    return np.asarray(values, dtype=np.complex128)


def _fft_with_ppm(raw_path: Path, meta: dict) -> tuple[np.ndarray, np.ndarray]:
    fid = _read_raw(raw_path)
    spectrum = np.fft.fftshift(np.fft.fft(fid))
    ppm = _full_ppm_grid(
        len(spectrum),
        float(meta["sample_rate"]),
        float(meta["hzpppm"]),
        -4.7,
    )
    return spectrum, ppm


def _window_mask(ppm: np.ndarray, meta: dict) -> np.ndarray:
    low = float(meta["hybrid_window_low_ppm"])
    high = float(meta["hybrid_window_high_ppm"])
    return (ppm >= low) & (ppm <= high)


def _complex_scale_metrics(reference: np.ndarray, candidate: np.ndarray) -> dict[str, float]:
    reference_norm = float(np.linalg.norm(reference))
    candidate_norm = float(np.linalg.norm(candidate))
    if reference_norm == 0.0 or candidate_norm == 0.0:
        return {
            "complex_correlation": float("nan"),
            "relative_residual_after_scale": float("nan"),
            "candidate_norm_over_reference": float("nan"),
            "scale_abs": float("nan"),
            "scale_phase_rad": float("nan"),
        }
    scale = np.vdot(candidate, reference) / np.vdot(candidate, candidate)
    residual = float(np.linalg.norm(reference - scale * candidate) / reference_norm)
    corr = float(abs(np.vdot(reference, candidate)) / (reference_norm * candidate_norm))
    return {
        "complex_correlation": corr,
        "relative_residual_after_scale": residual,
        "candidate_norm_over_reference": candidate_norm / reference_norm,
        "scale_abs": float(abs(scale)),
        "scale_phase_rad": float(np.angle(scale)),
    }


def _tensor_window(
    arrays: np.lib.npyio.NpzFile,
    metadata: dict,
    meta: dict,
    source: str,
    target_ppm: np.ndarray,
) -> np.ndarray:
    datatypes = list(metadata["datatype"])
    acquisitions = list(metadata["acquisitions"])
    decoder_idx = int(meta["decoder_index"])
    restore = float(meta["spectral_norm_factor"])
    tensor_name = SOURCE_TO_ARRAY[source]
    spectrum, _ = _variant_tensor(
        arrays[tensor_name][decoder_idx, :, :, :],
        acquisitions,
        datatypes,
        restore,
        str(meta["variant"]),
    )
    model_ppm = _model_ppm_grid(metadata, arrays[tensor_name].shape[-1])
    if bool(meta.get("hybrid_model_ppm_negated", False)):
        model_ppm = -model_ppm
    return _interp_complex(model_ppm, spectrum, target_ppm)


def diagnose_decoder_window_roundtrip(
    run_root: Path,
    decoder_export: Path,
    metadata_path: Path,
    output: Path,
) -> Path:
    arrays = np.load(decoder_export)
    metadata = json.loads(metadata_path.read_text())
    rows: list[dict[str, object]] = []

    for source in ("decoder-roundtrip-window", "decoder-denoised-window"):
        for meta_path in sorted((run_root / "arms" / source).glob("*/*/*/*/meta.json")):
            rel = meta_path.relative_to(run_root / "arms" / source)
            dicom_meta_path = run_root / "arms" / "dicom-window" / rel
            if not dicom_meta_path.is_file():
                continue
            meta = json.loads(meta_path.read_text())
            dicom_meta = json.loads(dicom_meta_path.read_text())
            raw_spectrum, raw_ppm = _fft_with_ppm(meta_path.with_name("data.raw"), meta)
            dicom_spectrum, dicom_ppm = _fft_with_ppm(dicom_meta_path.with_name("data.raw"), dicom_meta)
            mask = _window_mask(raw_ppm, meta)
            target_ppm = raw_ppm[mask]
            raw_window = raw_spectrum[mask]
            dicom_window = _interp_complex(dicom_ppm, dicom_spectrum, target_ppm)
            tensor_window = _tensor_window(arrays, metadata, meta, source, target_ppm)

            tensor_metrics = _complex_scale_metrics(tensor_window, raw_window)
            dicom_metrics = _complex_scale_metrics(dicom_window, raw_window)
            rows.append({
                "source": source,
                "series": meta["series"],
                "sequence_variant": meta["sequence_variant"],
                "sample": meta["sample"],
                "index": meta["index"],
                "variant": meta["variant"],
                "decoder_index": meta["decoder_index"],
                "model_ppm_negated": meta.get("hybrid_model_ppm_negated", ""),
                "window_points": int(np.count_nonzero(mask)),
                **{f"tensor_{key}": value for key, value in tensor_metrics.items()},
                **{f"dicom_{key}": value for key, value in dicom_metrics.items()},
            })

    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "source",
        "series",
        "sequence_variant",
        "sample",
        "index",
        "variant",
        "decoder_index",
        "model_ppm_negated",
        "window_points",
        "tensor_complex_correlation",
        "tensor_relative_residual_after_scale",
        "tensor_candidate_norm_over_reference",
        "tensor_scale_abs",
        "tensor_scale_phase_rad",
        "dicom_complex_correlation",
        "dicom_relative_residual_after_scale",
        "dicom_candidate_norm_over_reference",
        "dicom_scale_abs",
        "dicom_scale_phase_rad",
    ]
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return output

