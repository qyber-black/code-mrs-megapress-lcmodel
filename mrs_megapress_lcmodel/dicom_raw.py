from __future__ import annotations

import json
import struct
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .basis import basis_for_variant
from .concentrations import load_concentrations
from .controls import control_options, write_control, write_raw
from .inventory import load_benchmark_dicom_config, load_benchmark_series_config
from .preprocess import DICOM_PREPROCESS_PROFILES, common_zero_order_phase, process_edit_transients, register_fid
from .series_info import resolve_series_preprocess
from .util import clean_name, sha256_file


SUPPORTED_SEQUENCE_NAMES = {"svs_edit", "svs_ed", "eja_svs_mpress", "eja_mpress", "megapress"}
TAG_SPECTROSCOPY_DATA = (0x7FE1, 0x1010)
TAG_CSA_IMAGE_HEADER_INFO = (0x0029, 0x1110)
TAG_PATIENT_ID = (0x0010, 0x0020)


@dataclass(frozen=True)
class DicomSpectrum:
    id: str
    acquisition: str
    fid: np.ndarray
    sample_rate: float
    omega: float
    center_ppm: float = -4.7

    def get_t(self) -> tuple[np.ndarray, np.ndarray]:
        return self.fid, np.arange(0, len(self.fid), 1) / self.sample_rate


def _scrub(item):
    if isinstance(item, bytes):
        zero = item.find(b"\x00")
        if zero != -1:
            item = item[:zero]
        return item.strip()
    return item


def _get_chunks(data: bytes, index: int, format_str: str) -> tuple[int, list]:
    format_str = "<" + format_str
    size = struct.calcsize(format_str)
    if index + size > len(data):
        raise ValueError("broken Siemens CSA chunk")
    return size, [_scrub(item) for item in struct.unpack(format_str, data[index:index + size])]


def _parse_csa_header(data: bytes) -> dict[str, str | list[str]]:
    elements: dict[str, str | list[str]] = {}
    current = 0
    size, _ = _get_chunks(data, current, "4s4s")
    current += size
    size, chunks = _get_chunks(data, current, "L")
    current += size
    element_count = int(chunks[0])
    size, _ = _get_chunks(data, current, "4s")
    current += size

    for _ in range(element_count):
        size, chunks = _get_chunks(data, current, "64s4s4s4sL4s")
        current += size
        name = chunks[0].decode("utf-8")
        subelement_count = int(chunks[4])
        values: list[bytes] = []
        for _ in range(subelement_count):
            size, lengths = _get_chunks(data, current, "4L")
            current += size
            length = int(lengths[0])
            size, payload = _get_chunks(data, current, f"{length}s")
            current += size
            if payload[0]:
                values.append(payload[0])
            current += (4 - (length % 4)) % 4
        if not values:
            continue
        decoded = [value.decode("utf-8") for value in values]
        elements[name] = decoded[0] if len(decoded) == 1 else decoded
    return elements


def _read_dicom(path: Path):
    try:
        import pydicom
    except ModuleNotFoundError as exc:
        raise SystemExit(
            "DICOM input requires pydicom. Install requirements.txt in the active environment."
        ) from exc
    return pydicom.dcmread(str(path), stop_before_pixels=False)


def _acquisition_from_path(path: Path) -> str:
    upper = str(path).upper()
    if "EDIT_OFF" in upper:
        return "edit_off"
    if "EDIT_ON" in upper:
        return "edit_on"
    if "DIFF" in upper:
        return "difference"
    raise RuntimeError(
        f"Loaded MEGA-PRESS DICOM file but acquisition cannot be determined from path: {path}"
    )


def _water_removed_fid(
    fid: np.ndarray,
    sample_rate: float,
    omega: float,
    center_ppm: float = -4.7,
) -> np.ndarray:
    fft = np.fft.fftshift(np.fft.fft(fid))
    nu = np.linspace(-1, 1, len(fft)) * sample_rate / 2.0 / omega + center_ppm
    magnitude = np.abs(fft)
    cutoff = float(np.median(magnitude))
    peak_range = 0.75
    peak_candidates = np.where(np.abs(nu - -4.75) < peak_range)[0]
    if len(peak_candidates) == 0:
        return fid
    peak_idx = int(peak_candidates[np.argmax(magnitude[peak_candidates])])
    water_peak_loc = float(nu[peak_idx])
    under_mean = 0
    for idx in range(len(magnitude)):
        if water_peak_loc <= nu[idx] < water_peak_loc + peak_range / 2.0:
            if abs(fft[idx]) > cutoff:
                under_mean = 0
                fft[idx] = cutoff * np.exp(1j * np.angle(fft[idx]))
            elif nu[idx] > water_peak_loc:
                under_mean += 1
                if under_mean > 10:
                    break
    under_mean = 0
    for idx in reversed(range(len(magnitude))):
        if water_peak_loc - peak_range / 2.0 < nu[idx] <= water_peak_loc:
            if abs(fft[idx]) > cutoff:
                under_mean = 0
                fft[idx] = cutoff * np.exp(1j * np.angle(fft[idx]))
            else:
                under_mean += 1
                if under_mean > 10:
                    break
    return np.fft.ifft(np.fft.ifftshift(fft))


def load_dicom_spectrum(path: Path) -> DicomSpectrum:
    dicom = _read_dicom(path)
    if TAG_SPECTROSCOPY_DATA not in dicom:
        raise RuntimeError(f"Missing Siemens spectroscopy data tag in {path}")
    if TAG_CSA_IMAGE_HEADER_INFO not in dicom:
        raise RuntimeError(f"Missing Siemens CSA image header tag in {path}")
    csa = _parse_csa_header(dicom[TAG_CSA_IMAGE_HEADER_INFO].value)
    sequence_name = str(csa.get("SequenceName", ""))
    if sequence_name not in SUPPORTED_SEQUENCE_NAMES:
        raise RuntimeError(f"{path} - unrecognised DICOM pulse sequence: {sequence_name}")
    raw_data = dicom[TAG_SPECTROSCOPY_DATA].value
    values = struct.unpack(f"<{len(raw_data) // 4}f", raw_data)
    fid = np.asarray(
        [complex(values[idx], values[idx + 1]) for idx in range(0, len(values), 2)],
        dtype=np.complex128,
    )
    omega = float(csa["ImagingFrequency"])
    dt = float(csa["RealDwellTime"]) * 1e-9
    center_ppm = -4.7
    fid = _water_removed_fid(fid, 1.0 / dt, omega, center_ppm=center_ppm)
    patient_id = str(dicom[TAG_PATIENT_ID].value) if TAG_PATIENT_ID in dicom else ""
    return DicomSpectrum(
        id=patient_id or path.parent.name,
        acquisition=_acquisition_from_path(path),
        fid=fid,
        sample_rate=1.0 / dt,
        omega=omega,
        center_ppm=center_ppm,
    )


def load_csv_spectrum(path: Path) -> DicomSpectrum:
    fields: dict[str, list[str]] = {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        version = next(reader, None)
        if not version or version[0].strip() != "WriteSpec2asc-v2":
            raise RuntimeError(f"Unsupported scanner CSV format in {path}")
        for row in reader:
            if not row:
                continue
            fields[row[0].strip()] = row[1:]

    try:
        spectrum_id = fields["ID"][0].strip()
        sequence_name = fields["Pulse_sequence"][0].strip().lower()
        omega = float(fields["Transmitter_frequency"][0]) / 1e6
        sample_rate = float(fields["Sampling_frequency"][0])
        center_ppm = -float(fields["Center_ppm"][0])
        expected_samples = int(fields["Samples"][0])
        real = np.asarray([float(value) for value in fields["FID_real"]], dtype=np.float64)
        imag = np.asarray([float(value) for value in fields["FID_imag"]], dtype=np.float64)
    except KeyError as exc:
        raise RuntimeError(f"Missing scanner CSV field {exc.args[0]!r} in {path}") from exc
    except (TypeError, ValueError) as exc:
        raise RuntimeError(f"Invalid scanner CSV metadata in {path}: {exc}") from exc

    if sequence_name not in SUPPORTED_SEQUENCE_NAMES:
        raise RuntimeError(f"{path} - unrecognised scanner CSV pulse sequence: {sequence_name}")
    if len(real) != len(imag):
        raise RuntimeError(f"Scanner CSV real/imag lengths differ in {path}: {len(real)} != {len(imag)}")
    if len(real) != expected_samples:
        raise RuntimeError(f"Scanner CSV sample count mismatch in {path}: {len(real)} != {expected_samples}")
    if "t" in fields and len(fields["t"]) >= 2:
        dt = float(fields["t"][1]) - float(fields["t"][0])
        if not np.isclose(dt, 1.0 / sample_rate, rtol=1e-4, atol=1e-10):
            raise RuntimeError(f"Scanner CSV time step disagrees with sampling frequency in {path}")

    fid = real - 1j * imag
    fid = _water_removed_fid(fid.astype(np.complex128), sample_rate, omega, center_ppm=center_ppm)
    return DicomSpectrum(
        id=spectrum_id or path.parent.name,
        acquisition=_acquisition_from_path(path),
        fid=fid,
        sample_rate=sample_rate,
        omega=omega,
        center_ppm=center_ppm,
    )


def load_sample_spectra(sample_path: Path) -> dict[str, DicomSpectrum]:
    spectra: dict[str, DicomSpectrum] = {}
    candidates = (
        sorted(sample_path.glob("*.IMA"))
        + sorted(sample_path.glob("*.ima"))
        + sorted(sample_path.glob("*.DCM"))
        + sorted(sample_path.glob("*.dcm"))
        + sorted(sample_path.glob("*.CSV"))
        + sorted(sample_path.glob("*.csv"))
    )
    if not candidates:
        raise RuntimeError(f"No DICOM/IMA/DCM/CSV scanner-export spectra found in {sample_path}")
    for path in candidates:
        spec = load_csv_spectrum(path) if path.suffix.lower() == ".csv" else load_dicom_spectrum(path)
        spectra[spec.acquisition] = spec
    if "edit_off" not in spectra:
        raise RuntimeError(f"Missing edit_off spectrum in {sample_path}; found {sorted(spectra)}")
    return spectra


def _alternate_sample_paths(folder: Path, sample: str) -> list[Path]:
    paths = [folder / sample]
    name = folder.name
    if name.startswith("MEGA_RAW_"):
        alternate = folder.parent / name.replace("MEGA_RAW_", "MEGA_", 1) / sample
    elif name.startswith("MEGA_"):
        alternate = folder.parent / name.replace("MEGA_", "MEGA_RAW_", 1) / sample
    else:
        alternate = folder.parent / f"MEGA_RAW_{name}" / sample
    if alternate != paths[0] and alternate.is_dir():
        paths.append(alternate)
    return paths


def _fid_for_variant(spectra: dict[str, DicomSpectrum], variant: str) -> tuple[np.ndarray, str]:
    if variant == "off":
        return spectra["edit_off"].fid, "edit_off"
    if variant != "diff":
        raise RuntimeError(f"Unknown variant: {variant}")
    if "difference" in spectra:
        return spectra["difference"].fid, "difference"
    if "edit_on" not in spectra:
        raise RuntimeError(f"DIFF needs difference or edit_on/edit_off; available acquisitions: {sorted(spectra)}")
    return spectra["edit_on"].fid - spectra["edit_off"].fid, "edit_on_minus_edit_off"


def export_spectra(
    spectra: dict[str, DicomSpectrum],
    profile: str,
) -> tuple[dict[str, np.ndarray], dict[str, object], dict[str, str]]:
    diagnostics: dict[str, object] = {"preprocess_profile": profile}
    work = {key: value for key, value in spectra.items()}

    if profile == "b0-correct":
        diagnostics["b0_correct_applied"] = False
        diagnostics["b0_correct_note"] = "native DICOM arm keeps scanner-exported FIDs unchanged"

    if profile == "on-to-off-align":
        if "edit_on" not in work:
            raise RuntimeError("on-to-off-align requires edit_on and edit_off IMA files")
        off_fid = work["edit_off"].fid
        on_fid = work["edit_on"].fid
        dwell = 1.0 / work["edit_off"].sample_rate
        on_aligned, shift_hz, phase_deg, residual = register_fid(on_fid, off_fid, dwell, max_shift_hz=15.0)
        off_aligned, on_aligned, common_phase = common_zero_order_phase(off_fid, on_aligned)
        diagnostics.update({
            "preprocess_final_on_to_off_shift_hz": shift_hz,
            "preprocess_final_on_to_off_phase_deg": phase_deg,
            "preprocess_final_on_to_off_residual": residual,
            "preprocess_common_phase_deg": common_phase,
        })
        exported = {
            "off": off_aligned,
            "diff": on_aligned - off_aligned,
        }
        acquisition_sources = {
            "off": "edit_off_aligned",
            "diff": "edit_on_minus_edit_off_aligned",
        }
    elif profile == "dicom-realign-full":
        if "edit_on" not in work:
            raise RuntimeError("dicom-realign-full requires edit_on and edit_off spectra")
        dwell = 1.0 / work["edit_off"].sample_rate
        hzpppm = work["edit_off"].omega
        off_col = work["edit_off"].fid[:, None]
        on_col = work["edit_on"].fid[:, None]
        exported, preprocess_meta = process_edit_transients(
            off_col,
            on_col,
            dwell,
            profile="dicom-realign-full",
            hzpppm=hzpppm,
        )
        diagnostics.update(preprocess_meta)
        acquisition_sources = {
            "off": "edit_off_realign_full",
            "diff": "edit_on_minus_edit_off_realign_full",
        }
    else:
        exported = {}
        acquisition_sources = {}
        for current_variant in ("off", "diff"):
            fid, acquisition_source = _fid_for_variant(work, current_variant)
            exported[current_variant] = fid
            acquisition_sources[current_variant] = acquisition_source

    reference = work["edit_off"]
    meta_timing = {
        "sample_rate": reference.sample_rate,
        "deltat": 1.0 / reference.sample_rate,
        "hzpppm": reference.omega,
    }
    return exported, {**diagnostics, **meta_timing}, acquisition_sources


def prepare_dicom_jobs(
    benchmark_root: Path,
    basis_root: Path,
    output: Path,
    variant: str = "both",
    control_profile: str = "megapress-archive-refined",
    preprocess: str = "none",
    key: str = "210387309",
    limit_series: int = 0,
    limit_spectra: int = 0,
    series_filter: set[str] | None = None,
) -> int:
    if preprocess not in DICOM_PREPROCESS_PROFILES:
        raise ValueError(f"Unknown DICOM preprocessing profile: {preprocess}")

    variants = ["off", "diff"] if variant == "both" else [variant]
    basis = {current: basis_for_variant(basis_root, current) for current in variants}
    series_config = load_benchmark_series_config(benchmark_root).ready
    series_items = list(load_benchmark_dicom_config(benchmark_root).ready.items())
    if series_filter:
        series_items = [(series_id, folder) for series_id, folder in series_items if series_id in series_filter]
    if limit_series > 0:
        series_items = series_items[:limit_series]
    output.mkdir(parents=True, exist_ok=True)
    written = 0
    for series_id, dicom_folder in series_items:
        folder = benchmark_root / series_id / dicom_folder
        series_info = series_config.get(series_id)
        profiles = {
            current: preprocess if series_info is None
            else resolve_series_preprocess(series_info, "dicom", preprocess, variant=current)
            for current in variants
        }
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
                print(f"WARNING: skipping DICOM export for {series_id}/{sample_path.name}: {exc}", flush=True)
                continue
            by_profile = {profile: export_spectra(spectra, profile) for profile in set(profiles.values())}
            sample = sample_path.name
            concentrations = load_concentrations(benchmark_root, series_id, sample)
            for current_variant in variants:
                exported, preprocess_meta, acquisition_sources = by_profile[profiles[current_variant]]
                fid = exported[current_variant]
                actual_dicom_folder = sample_path.parent.name
                out_dir = output / series_id / actual_dicom_folder / f"{idx:04d}_{clean_name(sample)}" / current_variant
                out_dir.mkdir(parents=True, exist_ok=True)
                write_raw(out_dir / "data.raw", fid, f"{series_id}:{sample}:{current_variant}:dicom")
                write_control(
                    out_dir / "control.file",
                    basis[current_variant],
                    len(fid),
                    float(preprocess_meta["deltat"]),
                    float(preprocess_meta["hzpppm"]),
                    key,
                    control_profile,
                    current_variant,
                )
                meta = {
                    "series": series_id,
                    "sequence_variant": actual_dicom_folder,
                    "index": idx,
                    "sample": sample,
                    "id": sample,
                    "source": "dicom",
                    "input_source": "dicom",
                    "variant": current_variant,
                    "acquisition_source": acquisition_sources[current_variant],
                    "dicom_folder": str(sample_path),
                    "basis": str(basis[current_variant]),
                    "basis_sha256": sha256_file(basis[current_variant]),
                    "control_profile": control_profile,
                    "control_options": control_options(control_profile, current_variant),
                    "control_sha256": sha256_file(out_dir / "control.file"),
                    "raw_sha256": sha256_file(out_dir / "data.raw"),
                    "nunfil": len(fid),
                    "concentrations": concentrations,
                    **preprocess_meta,
                }
                (out_dir / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
                written += 1
    return written
