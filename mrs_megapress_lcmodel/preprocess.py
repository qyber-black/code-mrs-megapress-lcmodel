from __future__ import annotations

from dataclasses import dataclass

import numpy as np


PREPROCESS_PROFILES = (
    "none",
    "basic-align",
    "phantom-megapress",
    "phantom-megapress-no-ecc",
    "dat-b0-correct",
    "dat-off-only-align",
    "dat-water-svd-hybrid",
    "dat-combi-ws",
    "dat-phantom-cleanup",
    "dat-reference-invert",
    "dat-realign",
    "dat-realign-ecc",
    "dat-realign-editalign",
    "dat-realign-full",
    # OFF-optimised: robust within-state alignment + ECC + absolute NAA reference.
    "dat-off-reference",
    # DIFF-optimised: pair-preserving align-then-subtract for clean singlet cancellation.
    "dat-pair-diff",
    "dat-pair-diff-lb",
    # DIFF-friendly realign variant: joint (shared) referencing instead of independent
    # per-state NAA referencing, so ON and OFF stay aligned for subtraction.
    "dat-realign-jointref",
)

LEGACY_PREPROCESS_PROFILES = ("none", "basic-align", "phantom-megapress", "phantom-megapress-no-ecc")

DAT_PREPROCESS_PROFILES = (
    "none",
    "dat-b0-correct",
    "dat-off-only-align",
    "dat-water-svd-hybrid",
    "dat-combi-ws",
    "dat-phantom-cleanup",
    "dat-reference-invert",
    "dat-realign",
    "dat-realign-ecc",
    "dat-realign-editalign",
    "dat-realign-full",
    "dat-off-reference",
    "dat-pair-diff",
    "dat-pair-diff-lb",
    "dat-realign-jointref",
)

DICOM_PREPROCESS_PROFILES = (
    "none",
    "b0-correct",
    "on-to-off-align",
    "dicom-realign-full",
)

# Backward-compatible aliases: old (osprey/lwfit) preprocess name -> descriptive name.
PREPROCESS_PROFILE_ALIASES = {
    "dat-osprey-register": "dat-realign",
    "dat-osprey-ecc": "dat-realign-ecc",
    "dat-osprey-align": "dat-realign-editalign",
    "dat-osprey-full": "dat-realign-full",
    "dat-osprey-joint": "dat-realign-jointref",
    "dicom-osprey-full": "dicom-realign-full",
    "dat-lwfit-minimal": "dat-reference-invert",
    "dat-megapress-cleanup": "dat-phantom-cleanup",
}


def canonical_preprocess(profile: str) -> str:
    return PREPROCESS_PROFILE_ALIASES.get(profile, profile)


NAA_REFERENCE_PPM = 2.01
WATER_REFERENCE_PPM = 4.7


@dataclass(frozen=True)
class StateAlignment:
    fids: np.ndarray
    shifts_hz: np.ndarray
    phases_deg: np.ndarray
    residuals: np.ndarray
    weights: np.ndarray
    keep: np.ndarray


def time_axis(points: int, dwell: float) -> np.ndarray:
    return np.arange(points, dtype=float) * float(dwell)


def apply_frequency_phase(fid: np.ndarray, dwell: float, shift_hz: float, phase_deg: float) -> np.ndarray:
    t = time_axis(len(fid), dwell)
    return fid * np.exp(1j * 2.0 * np.pi * shift_hz * t) * np.exp(1j * np.deg2rad(phase_deg))


def ppm_axis(points: int, dwell: float, hzpppm: float, center_ppm: float = WATER_REFERENCE_PPM) -> np.ndarray:
    if dwell <= 0 or hzpppm <= 0:
        return np.linspace(center_ppm, center_ppm - 1.0, points)
    frequency_hz = np.fft.fftshift(np.fft.fftfreq(points, d=dwell))
    return center_ppm - frequency_hz / hzpppm


def _fit_points(points: int, dwell: float, max_time: float = 0.12) -> int:
    if dwell <= 0:
        return min(points, 192)
    return max(32, min(points, 256, int(max_time / dwell)))


def _normalise(fid: np.ndarray) -> np.ndarray:
    scale = np.linalg.norm(fid)
    if scale == 0:
        return fid
    return fid / scale


def _optimal_phase_deg(candidate: np.ndarray, target: np.ndarray) -> float:
    overlap = np.vdot(candidate, target)
    if overlap == 0:
        return 0.0
    return float(np.rad2deg(np.angle(overlap)))


def register_fid(
    fid: np.ndarray,
    target: np.ndarray,
    dwell: float,
    max_shift_hz: float = 20.0,
    coarse_step_hz: float = 1.0,
    fine_step_hz: float = 0.1,
) -> tuple[np.ndarray, float, float, float]:
    nfit = _fit_points(len(fid), dwell)
    target_fit = _normalise(target[:nfit])
    fid_fit = _normalise(fid[:nfit])
    best_shift = 0.0
    best_phase = 0.0
    best_residual = float("inf")

    def evaluate(shifts: np.ndarray) -> None:
        nonlocal best_shift, best_phase, best_residual
        for shift in shifts:
            shifted = apply_frequency_phase(fid_fit, dwell, float(shift), 0.0)
            phase = _optimal_phase_deg(shifted, target_fit)
            corrected = shifted * np.exp(1j * np.deg2rad(phase))
            residual = float(np.linalg.norm(corrected - target_fit) / max(np.linalg.norm(target_fit), 1e-12))
            if residual < best_residual:
                best_shift = float(shift)
                best_phase = phase
                best_residual = residual

    evaluate(np.arange(-max_shift_hz, max_shift_hz + coarse_step_hz / 2.0, coarse_step_hz))
    fine_start = max(-max_shift_hz, best_shift - coarse_step_hz)
    fine_stop = min(max_shift_hz, best_shift + coarse_step_hz)
    evaluate(np.arange(fine_start, fine_stop + fine_step_hz / 2.0, fine_step_hz))
    corrected = apply_frequency_phase(fid, dwell, best_shift, best_phase)
    return corrected, best_shift, best_phase, best_residual


def _initial_reference(transients: np.ndarray) -> np.ndarray:
    real = np.median(transients.real, axis=1)
    imag = np.median(transients.imag, axis=1)
    reference = real + 1j * imag
    if np.linalg.norm(reference) == 0:
        reference = transients.mean(axis=1)
    return reference


def _robust_keep(values: np.ndarray, limit: float) -> np.ndarray:
    median = np.median(values)
    mad = np.median(np.abs(values - median))
    scale = 1.4826 * mad
    if scale == 0:
        return np.ones(values.shape, dtype=bool)
    return values <= median + limit * scale


def align_state(
    transients: np.ndarray,
    dwell: float,
    iterations: int = 2,
    reject: bool = False,
    max_shift_hz: float = 20.0,
) -> StateAlignment:
    if transients.ndim != 2:
        raise ValueError(f"Expected transients shaped points x averages, got {transients.shape}")
    if transients.shape[1] == 0:
        raise ValueError("Cannot align an empty transient matrix")
    if transients.shape[1] == 1:
        one = np.ones(1, dtype=float)
        keep = np.ones(1, dtype=bool)
        return StateAlignment(transients.copy(), np.zeros(1), np.zeros(1), np.zeros(1), one, keep)

    reference = _initial_reference(transients)
    corrected = transients.copy()
    shifts = np.zeros(transients.shape[1], dtype=float)
    phases = np.zeros(transients.shape[1], dtype=float)
    residuals = np.zeros(transients.shape[1], dtype=float)

    for _ in range(iterations):
        for idx in range(transients.shape[1]):
            corrected[:, idx], shifts[idx], phases[idx], residuals[idx] = register_fid(
                transients[:, idx], reference, dwell, max_shift_hz=max_shift_hz
            )
        reference = corrected.mean(axis=1)

    keep = np.ones(transients.shape[1], dtype=bool)
    if reject and transients.shape[1] >= 8:
        keep &= _robust_keep(residuals, 4.0)
        keep &= np.abs(shifts - np.median(shifts)) <= 25.0
        keep &= np.abs(phases - np.median(phases)) <= 120.0
        if not np.any(keep):
            keep[:] = True

    weights = 1.0 / np.maximum(residuals, 1e-6) ** 2
    weights[~keep] = 0.0
    if np.sum(weights) == 0:
        weights = keep.astype(float)
    weights = weights / np.sum(weights)
    return StateAlignment(corrected, shifts, phases, residuals, weights, keep)


def align_state_robust(transients: np.ndarray, dwell: float) -> StateAlignment:
    return align_state(transients, dwell, iterations=3, reject=True, max_shift_hz=25.0)


def weighted_average(aligned: StateAlignment) -> np.ndarray:
    return np.sum(aligned.fids * aligned.weights[None, :], axis=1)


def apply_klose_ecc(transients: np.ndarray, water_fid: np.ndarray | None) -> tuple[np.ndarray, bool]:
    if water_fid is None or len(water_fid) != transients.shape[0] or np.linalg.norm(water_fid) == 0:
        return transients, False
    phase = np.unwrap(np.angle(water_fid))
    return transients * np.exp(-1j * phase[:, None]), True


def klose_ecc(transients: np.ndarray, water_fid: np.ndarray | None) -> tuple[np.ndarray, bool]:
    return apply_klose_ecc(transients, water_fid)


def common_zero_order_phase(off: np.ndarray, on: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    if len(off) == 0 or off[0] == 0:
        return off, on, 0.0
    phase = -float(np.rad2deg(np.angle(off[0])))
    factor = np.exp(1j * np.deg2rad(phase))
    return off * factor, on * factor, phase


def naa_on_to_off(off: np.ndarray, on: np.ndarray, dwell: float, hzpppm: float) -> float:
    """Height of NAA with editing on over that with editing off; NaN without an axis or a signal."""
    if hzpppm <= 0 or dwell <= 0:
        return float("nan")

    def height(state: np.ndarray) -> float:
        fid = state.mean(axis=1) if state.ndim > 1 else state
        mask = np.abs(ppm_axis(len(fid), dwell, hzpppm) - NAA_REFERENCE_PPM) <= 0.2
        return float(np.max(np.abs(np.fft.fftshift(np.fft.fft(fid)))[mask])) if np.any(mask) else 0.0

    off_height = height(off)
    return height(on) / off_height if off_height > 0 else float("nan")


def classify_on_off(
    off_transients: np.ndarray, on_transients: np.ndarray, dwell: float = 0.0, hzpppm: float = 0.0
) -> tuple[np.ndarray, np.ndarray, bool]:
    """Exchange the two states if NAA shows that their labels are wrong.

    The editing pulse at 1.9 ppm saturates NAA at 2.01 ppm, so NAA is strong with editing off.
    The labels are kept unless NAA is more than twice as strong in the state labelled on.
    """
    if naa_on_to_off(off_transients, on_transients, dwell, hzpppm) > 2.0:
        return on_transients, off_transients, True
    return off_transients, on_transients, False


def reference_shift_naa(
    fid: np.ndarray, dwell: float, hzpppm: float, search_ppm: float = 0.2
) -> tuple[np.ndarray, float]:
    if hzpppm <= 0 or dwell <= 0:
        return fid, 0.0
    spectrum = np.fft.fftshift(np.fft.fft(fid))
    ppm = ppm_axis(len(fid), dwell, hzpppm)
    mask = (ppm >= NAA_REFERENCE_PPM - search_ppm) & (ppm <= NAA_REFERENCE_PPM + search_ppm)
    if not np.any(mask):
        return fid, 0.0
    peak_index = int(np.argmax(np.abs(spectrum[mask])))
    selected = np.flatnonzero(mask)[peak_index]
    target_ppm = float(ppm[selected])
    shift_hz = (target_ppm - NAA_REFERENCE_PPM) * hzpppm
    return apply_frequency_phase(fid, dwell, shift_hz, 0.0), shift_hz


def invert_diff_if_needed(off: np.ndarray, diff: np.ndarray, dwell: float, hzpppm: float) -> tuple[np.ndarray, bool]:
    if hzpppm <= 0 or dwell <= 0:
        return diff, False
    spectrum = np.fft.fftshift(np.fft.fft(diff))
    ppm = ppm_axis(len(diff), dwell, hzpppm)
    mask = (ppm >= NAA_REFERENCE_PPM - 0.2) & (ppm <= NAA_REFERENCE_PPM + 0.2)
    if not np.any(mask):
        return diff, False
    # ON - OFF has NAA opposite to OFF, whatever the phase of the data.
    off_spectrum = np.fft.fftshift(np.fft.fft(off))
    if float(np.real(np.vdot(off_spectrum[mask], spectrum[mask]))) > 0:
        return -diff, True
    return diff, False


def edit_subspec_align_l2(off: np.ndarray, on: np.ndarray, dwell: float, hzpppm: float) -> tuple[np.ndarray, np.ndarray, float, float]:
    if hzpppm <= 0:
        on_aligned, shift, phase, _ = register_fid(on, off, dwell, max_shift_hz=15.0)
        return off, on_aligned, shift, phase
    ppm = ppm_axis(len(off), dwell, hzpppm)
    mask = (ppm >= 2.0) & (ppm <= 5.5)
    if not np.any(mask):
        on_aligned, shift, phase, _ = register_fid(on, off, dwell, max_shift_hz=15.0)
        return off, on_aligned, shift, phase
    best_shift, best_phase, best_residual = 0.0, 0.0, float("inf")
    target = np.fft.fftshift(np.fft.fft(off))[mask]
    for shift in np.arange(-20.0, 20.25, 0.5):
        band = np.fft.fftshift(np.fft.fft(apply_frequency_phase(on, dwell, float(shift), 0.0)))[mask]
        phase = _optimal_phase_deg(band, target)
        residual = float(np.linalg.norm(band * np.exp(1j * np.deg2rad(phase)) - target))
        if residual < best_residual:
            best_shift, best_phase, best_residual = float(shift), phase, residual
    on_aligned = apply_frequency_phase(on, dwell, best_shift, best_phase)
    return off, on_aligned, best_shift, best_phase


def hlsvd_water_removal(
    fid: np.ndarray,
    dwell: float,
    hzpppm: float,
    *,
    model_order: int = 20,
    fit_points: int = 512,
    water_ppm: float = WATER_REFERENCE_PPM,
    water_halfwidth_ppm: float = 0.4,
    center_ppm: float = WATER_REFERENCE_PPM,
) -> tuple[np.ndarray, int]:
    """Remove the residual-water resonance with a matrix-pencil HLSVD model.

    Models the FID as a sum of damped complex exponentials, keeps only the
    components whose frequency falls inside a band around the water peak, and
    subtracts them. Returns the cleaned FID and the number of removed components.
    Falls back to the input FID unchanged if the decomposition is ill-posed.

    The (cubic) pole estimation runs on the leading ``fit_points`` samples only -
    residual water is a strong, slowly-decaying resonance well captured by the
    early FID - while the estimated water model is subtracted across the full FID.
    This keeps the SVD small (a full-length SVD is ~30x slower and runs per
    spectrum during reconstruction).
    """
    n = len(fid)
    if dwell <= 0 or hzpppm <= 0 or n < 2 * model_order + 4:
        return fid, 0
    fit_n = min(n, max(fit_points, 2 * model_order + 4))
    segment = fid[:fit_n]
    pencil = fit_n // 2
    rows = fit_n - pencil + 1
    try:
        hankel = np.array([segment[i : i + pencil] for i in range(rows)])
        u, s, _ = np.linalg.svd(hankel, full_matrices=False)
        rank = int(np.count_nonzero(s > s[0] * 1e-6)) if s[0] > 0 else 0
        order = min(model_order, rank, u.shape[1] - 1)
        if order < 1:
            return fid, 0
        uk = u[:, :order]
        poles = np.linalg.eigvals(np.linalg.pinv(uk[:-1]) @ uk[1:])
        poles = poles[np.abs(poles) > 0]
        if poles.size == 0:
            return fid, 0
        # Reflect unstable (growing) poles inside the unit circle for a bounded basis.
        unstable = np.abs(poles) > 1.0
        poles[unstable] = poles[unstable] / np.abs(poles[unstable]) ** 2
        freqs_hz = np.angle(poles) / (2.0 * np.pi * dwell)
        component_ppm = center_ppm - freqs_hz / hzpppm
        water_mask = np.abs(component_ppm - water_ppm) <= water_halfwidth_ppm
        if not np.any(water_mask):
            return fid, 0
        # Estimate amplitudes over the full FID, then subtract the water model.
        t = np.arange(n)
        basis = poles[None, :] ** t[:, None]
        amplitudes, *_ = np.linalg.lstsq(basis, fid, rcond=None)
        water = basis[:, water_mask] @ amplitudes[water_mask]
        cleaned = fid - water
        if not np.all(np.isfinite(cleaned)):
            return fid, 0
        return cleaned, int(np.count_nonzero(water_mask))
    except np.linalg.LinAlgError:
        return fid, 0


def apodize(fid: np.ndarray, dwell: float, lb_hz: float) -> np.ndarray:
    """Exponential line-broadening (Lorentzian apodization) by ``lb_hz`` Hz."""
    if lb_hz <= 0 or dwell <= 0:
        return fid
    return fid * np.exp(-np.pi * lb_hz * time_axis(len(fid), dwell))


def spectral_register(
    fid: np.ndarray,
    target: np.ndarray,
    dwell: float,
    hzpppm: float,
    *,
    ppm_lo: float = 2.5,
    ppm_hi: float = 3.6,
    max_shift_hz: float = 20.0,
    coarse_step_hz: float = 0.5,
    fine_step_hz: float = 0.05,
) -> tuple[np.ndarray, float, float]:
    """Frequency-domain registration of ``fid`` onto ``target`` over a ppm band.

    Unlike the time-domain :func:`register_fid`, this minimises the residual in a
    chosen spectral window (default the Cr/GABA region 2.5-3.6 ppm), which is what
    matters for clean ON/OFF cancellation of the 3.0 ppm singlet. Returns the
    aligned FID with the best zero-order phase and the applied shift/phase.
    """
    if hzpppm <= 0 or dwell <= 0:
        aligned, shift, phase, _ = register_fid(fid, target, dwell, max_shift_hz=max_shift_hz)
        return aligned, shift, phase
    ppm = ppm_axis(len(fid), dwell, hzpppm)
    mask = (ppm >= ppm_lo) & (ppm <= ppm_hi)
    if not np.any(mask):
        aligned, shift, phase, _ = register_fid(fid, target, dwell, max_shift_hz=max_shift_hz)
        return aligned, shift, phase
    target_band = np.fft.fftshift(np.fft.fft(target))[mask]
    norm = np.linalg.norm(target_band) or 1.0
    best_shift, best_phase, best_residual = 0.0, 0.0, float("inf")

    def evaluate(shifts: np.ndarray) -> None:
        nonlocal best_shift, best_phase, best_residual
        for shift in shifts:
            shifted = apply_frequency_phase(fid, dwell, float(shift), 0.0)
            band = np.fft.fftshift(np.fft.fft(shifted))[mask]
            phase = _optimal_phase_deg(band, target_band)
            corrected = band * np.exp(1j * np.deg2rad(phase))
            residual = float(np.linalg.norm(corrected - target_band) / norm)
            if residual < best_residual:
                best_shift, best_phase, best_residual = float(shift), phase, residual

    evaluate(np.arange(-max_shift_hz, max_shift_hz + coarse_step_hz / 2.0, coarse_step_hz))
    evaluate(np.arange(best_shift - coarse_step_hz, best_shift + coarse_step_hz + fine_step_hz / 2.0, fine_step_hz))
    return apply_frequency_phase(fid, dwell, best_shift, best_phase), best_shift, best_phase


def process_paired_difference(
    off_transients: np.ndarray,
    on_transients: np.ndarray,
    dwell: float,
    hzpppm: float,
    *,
    water_fid: np.ndarray | None = None,
    apodize_hz: float = 0.0,
    align_ppm: tuple[float, float] = (2.5, 3.6),
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    """DIFF-optimised, pair-preserving reconstruction.

    Aligns each ON transient to its paired OFF transient over the cancellation band
    (default 2.5-3.6 ppm, spanning Cr/Cho/GABA), subtracts per pair, then robustly
    averages the per-pair differences. This cancels the big 3.0 ppm singlet that
    otherwise buries GABA, which averaging-then-aligning does not achieve. The OFF
    output is the robust within-state average; a single NAA reference is applied to
    OFF and the same shift to DIFF so the two share an axis without breaking
    cancellation.
    """
    off = off_transients if off_transients.ndim > 1 else off_transients[:, None]
    on = on_transients if on_transients.ndim > 1 else on_transients[:, None]

    ecc_applied = False
    if water_fid is not None:
        off, ecc_off = apply_klose_ecc(off, water_fid)
        on, ecc_on = apply_klose_ecc(on, water_fid)
        ecc_applied = bool(ecc_off and ecc_on)

    # Robustly align the OFF transients within-state for a clean OFF lineshape.
    off_state = align_state(off, dwell, iterations=3, reject=off.shape[1] >= 8)
    off_out = weighted_average(off_state)
    off_ref = off_out

    n_pairs = min(off_state.fids.shape[1], on.shape[1])
    diffs: list[np.ndarray] = []
    for i in range(n_pairs):
        off_i = off_state.fids[:, i]
        aligned_on, _shift, _phase = spectral_register(
            on[:, i], off_i, dwell, hzpppm, ppm_lo=align_ppm[0], ppm_hi=align_ppm[1]
        )
        diffs.append(aligned_on - off_i)

    diff_matrix = np.column_stack(diffs) if diffs else (on - off)
    energy = np.linalg.norm(diff_matrix, axis=0)
    if len(energy) >= 8:
        keep = _robust_keep(energy, 3.0)
    else:
        keep = np.ones(len(energy), dtype=bool)
    if not np.any(keep):
        keep[:] = True
    weights = keep.astype(float)
    weights = weights / np.sum(weights)
    diff = np.sum(diff_matrix * weights[None, :], axis=1)

    if apodize_hz > 0:
        off_out = apodize(off_out, dwell, apodize_hz)
        diff = apodize(diff, dwell, apodize_hz)

    off_out, naa_shift = reference_shift_naa(off_out, dwell, hzpppm, search_ppm=0.35)
    if naa_shift != 0.0:
        diff = apply_frequency_phase(diff, dwell, naa_shift, 0.0)

    diagnostics: dict[str, object] = {
        "preprocess_ecc_applied": ecc_applied,
        "preprocess_pair_preserved": True,
        "preprocess_paired_difference": True,
        "preprocess_pairs_used": int(n_pairs),
        "preprocess_pairs_rejected": int(np.sum(~keep)),
        "preprocess_apodize_hz": float(apodize_hz),
        "preprocess_naa_shift_hz": float(naa_shift),
        "preprocess_off_shift_median_hz": float(np.median(off_state.shifts_hz)),
        "preprocess_off_residual_median": float(np.median(off_state.residuals)),
    }
    return {"off": off_out, "diff": diff}, diagnostics


def _empty_preprocess_diagnostics() -> dict[str, object]:
    return {
        "preprocess_ecc_applied": False,
        "preprocess_off_rejected": 0,
        "preprocess_on_rejected": 0,
        "preprocess_pair_preserved": False,
        "preprocess_final_on_to_off_shift_hz": 0.0,
        "preprocess_final_on_to_off_phase_deg": 0.0,
        "preprocess_common_phase_deg": 0.0,
        "preprocess_on_off_swapped": False,
        "preprocess_diff_inverted": False,
        "preprocess_naa_shift_hz": 0.0,
    }


def _alignment_diagnostics(
    off_aligned: StateAlignment,
    on_aligned: StateAlignment,
    *,
    ecc_applied: bool,
    pair_preserved: bool,
    on_to_off_shift: float = 0.0,
    on_to_off_phase: float = 0.0,
    on_to_off_residual: float = 0.0,
    common_phase: float = 0.0,
    on_off_swapped: bool = False,
    diff_inverted: bool = False,
    naa_shift_hz: float = 0.0,
) -> dict[str, object]:
    return {
        "preprocess_ecc_applied": ecc_applied,
        "preprocess_off_rejected": int(np.sum(~off_aligned.keep)),
        "preprocess_on_rejected": int(np.sum(~on_aligned.keep)),
        "preprocess_pair_preserved": pair_preserved,
        "preprocess_final_on_to_off_shift_hz": on_to_off_shift,
        "preprocess_final_on_to_off_phase_deg": on_to_off_phase,
        "preprocess_final_on_to_off_residual": on_to_off_residual,
        "preprocess_common_phase_deg": common_phase,
        "preprocess_on_off_swapped": on_off_swapped,
        "preprocess_diff_inverted": diff_inverted,
        "preprocess_naa_shift_hz": naa_shift_hz,
        "preprocess_off_shift_median_hz": float(np.median(off_aligned.shifts_hz)),
        "preprocess_on_shift_median_hz": float(np.median(on_aligned.shifts_hz)),
        "preprocess_off_shift_mad_hz": float(np.median(np.abs(off_aligned.shifts_hz - np.median(off_aligned.shifts_hz)))),
        "preprocess_on_shift_mad_hz": float(np.median(np.abs(on_aligned.shifts_hz - np.median(on_aligned.shifts_hz)))),
        "preprocess_off_phase_median_deg": float(np.median(off_aligned.phases_deg)),
        "preprocess_on_phase_median_deg": float(np.median(on_aligned.phases_deg)),
        "preprocess_off_residual_median": float(np.median(off_aligned.residuals)),
        "preprocess_on_residual_median": float(np.median(on_aligned.residuals)),
    }


def _finalize_pair(
    off: np.ndarray,
    on: np.ndarray,
    off_aligned: StateAlignment,
    on_aligned: StateAlignment,
    *,
    dwell: float,
    hzpppm: float,
    ecc_applied: bool,
    pair_preserved: bool,
    on_off_swapped: bool = False,
    apply_naa_ref: bool = False,
    apply_invert: bool = False,
    apply_edit_align: bool = False,
    apply_joint_ref: bool = False,
) -> tuple[dict[str, np.ndarray], dict[str, object]]:
    if apply_edit_align:
        off, on, on_to_off_shift, on_to_off_phase = edit_subspec_align_l2(off, on, dwell, hzpppm)
        on_to_off_residual = 0.0
    else:
        on, on_to_off_shift, on_to_off_phase, on_to_off_residual = register_fid(on, off, dwell, max_shift_hz=15.0)
    off, on, common_phase = common_zero_order_phase(off, on)
    diff = on - off
    naa_shift_hz = 0.0
    if apply_naa_ref:
        # NAA is nulled with editing on, so both states take the shift of the edit-off state.
        off, naa_shift_hz = reference_shift_naa(off, dwell, hzpppm)
        on = apply_frequency_phase(on, dwell, naa_shift_hz, 0.0)
        diff = on - off
    elif apply_joint_ref:
        # Reference OFF absolutely and move DIFF by the same shift, so the ON/OFF
        # cancellation established above is preserved (DIFF is not re-derived from
        # independently shifted states).
        off, naa_shift_hz = reference_shift_naa(off, dwell, hzpppm, search_ppm=0.35)
        if naa_shift_hz != 0.0:
            diff = apply_frequency_phase(diff, dwell, naa_shift_hz, 0.0)
    diff_inverted = False
    if apply_invert:
        diff, diff_inverted = invert_diff_if_needed(off, diff, dwell, hzpppm)
    diagnostics = _alignment_diagnostics(
        off_aligned,
        on_aligned,
        ecc_applied=ecc_applied,
        pair_preserved=pair_preserved,
        on_to_off_shift=on_to_off_shift,
        on_to_off_phase=on_to_off_phase,
        on_to_off_residual=on_to_off_residual,
        common_phase=common_phase,
        on_off_swapped=on_off_swapped,
        diff_inverted=diff_inverted,
        naa_shift_hz=naa_shift_hz,
    )
    return {"off": off, "diff": diff}, diagnostics


def _profile_steps(profile: str) -> dict[str, bool]:
    return {
        "classify": profile in {"dat-realign-full", "dicom-realign-full"},
        "register": profile in {
            "dat-realign", "dat-realign-ecc", "dat-realign-editalign", "dat-realign-full", "dicom-realign-full",
            "dat-off-reference", "dat-realign-jointref",
        },
        "ecc": profile in {
            "dat-realign-ecc", "dat-realign-editalign", "dat-realign-full", "dicom-realign-full", "phantom-megapress",
            "dat-off-reference", "dat-realign-jointref",
        },
        "edit_align": profile in {"dat-realign-editalign", "dat-realign-full", "dicom-realign-full", "dat-realign-jointref"},
        # Referencing to NAA of the edit-off state, over +-0.2 ppm.
        "naa_ref": profile in {"dat-reference-invert", "dat-realign-full", "dicom-realign-full", "dat-off-reference"},
        # The same over +-0.35 ppm.
        "joint_ref": profile in {"dat-realign-jointref"},
        "invert": profile in {"dat-reference-invert", "dat-realign-full", "dicom-realign-full"},
        "phantom_reject": profile.startswith("phantom-megapress"),
    }


def process_edit_transients(
    off_transients: np.ndarray,
    on_transients: np.ndarray,
    dwell: float,
    profile: str = "none",
    water_fid: np.ndarray | None = None,
    sequence_variant: str = "",
    hzpppm: float = 0.0,
) -> tuple[dict[str, np.ndarray], dict]:
    profile = canonical_preprocess(profile)
    if profile not in PREPROCESS_PROFILES and profile not in DICOM_PREPROCESS_PROFILES:
        raise ValueError(f"Unknown scanner preprocessing profile: {profile}")

    effective_profile = profile
    if profile == "dat-combi-ws":
        effective_profile = "dat-b0-correct"
    if profile == "dat-phantom-cleanup":
        effective_profile = "phantom-megapress"

    off_work = off_transients.copy()
    on_work = on_transients.copy()
    diagnostics: dict[str, object] = {
        "preprocess_profile": profile,
        "preprocess_effective_profile": effective_profile,
        "preprocess_sequence_variant": sequence_variant,
    }

    if effective_profile == "none" or profile == "dat-water-svd-hybrid":
        off = off_work.mean(axis=1)
        on = on_work.mean(axis=1)
        diagnostics.update(_empty_preprocess_diagnostics())
        if profile == "dat-water-svd-hybrid":
            diagnostics["preprocess_coil_combine_mode"] = "hybrid"
        return {"off": off, "diff": on - off}, diagnostics

    if effective_profile == "dat-b0-correct":
        off_aligned = align_state(off_work, dwell, iterations=3, reject=False)
        on_aligned = align_state(on_work, dwell, iterations=3, reject=False)
        off = weighted_average(off_aligned)
        on = weighted_average(on_aligned)
        diagnostics.update(_alignment_diagnostics(off_aligned, on_aligned, ecc_applied=False, pair_preserved=False))
        diagnostics["preprocess_b0_correct_applied"] = True
        return {"off": off, "diff": on - off}, diagnostics

    if effective_profile == "dat-off-only-align":
        off_aligned = align_state(off_work, dwell, iterations=3, reject=False)
        off = weighted_average(off_aligned)
        on = on_work.mean(axis=1)
        on_stub = StateAlignment(
            on_work,
            np.zeros(on_work.shape[1]),
            np.zeros(on_work.shape[1]),
            np.zeros(on_work.shape[1]),
            np.ones(on_work.shape[1]),
            np.ones(on_work.shape[1], dtype=bool),
        )
        diagnostics.update(_alignment_diagnostics(off_aligned, on_stub, ecc_applied=False, pair_preserved=False))
        diagnostics["preprocess_off_only_align"] = True
        return {"off": off, "diff": on - off}, diagnostics

    if effective_profile in {"dat-pair-diff", "dat-pair-diff-lb"}:
        apodize_hz = 1.5 if effective_profile == "dat-pair-diff-lb" else 0.0
        spectra, pair_diag = process_paired_difference(
            off_work, on_work, dwell, hzpppm, water_fid=water_fid, apodize_hz=apodize_hz
        )
        diagnostics.update(pair_diag)
        return spectra, diagnostics

    steps = _profile_steps(effective_profile)
    on_off_swapped = False
    if steps["classify"]:
        off_work, on_work, on_off_swapped = classify_on_off(off_work, on_work, dwell, hzpppm)

    ecc_applied = False
    if steps["ecc"]:
        off_work, ecc_off = klose_ecc(off_work, water_fid)
        on_work, ecc_on = klose_ecc(on_work, water_fid)
        ecc_applied = bool(ecc_off and ecc_on)

    if steps["register"]:
        off_aligned = align_state_robust(off_work, dwell)
        on_aligned = align_state_robust(on_work, dwell)
    else:
        reject = steps["phantom_reject"]
        iterations = 2 if effective_profile == "basic-align" else 3
        off_aligned = align_state(off_work, dwell, iterations=iterations, reject=reject)
        on_aligned = align_state(on_work, dwell, iterations=iterations, reject=reject)

    pair_preserved = False
    if steps["phantom_reject"]:
        if off_aligned.keep.shape == on_aligned.keep.shape:
            pair_keep = off_aligned.keep & on_aligned.keep
            if np.any(pair_keep):
                pair_preserved = True
                off_weights = off_aligned.weights.copy()
                on_weights = on_aligned.weights.copy()
                off_weights[~pair_keep] = 0.0
                on_weights[~pair_keep] = 0.0
                off_weights = off_weights / np.sum(off_weights)
                on_weights = on_weights / np.sum(on_weights)
                off_aligned = StateAlignment(
                    off_aligned.fids, off_aligned.shifts_hz, off_aligned.phases_deg, off_aligned.residuals, off_weights, pair_keep
                )
                on_aligned = StateAlignment(
                    on_aligned.fids, on_aligned.shifts_hz, on_aligned.phases_deg, on_aligned.residuals, on_weights, pair_keep
                )

    off = weighted_average(off_aligned)
    on = weighted_average(on_aligned)
    spectra, step_diag = _finalize_pair(
        off,
        on,
        off_aligned,
        on_aligned,
        dwell=dwell,
        hzpppm=hzpppm,
        ecc_applied=ecc_applied,
        pair_preserved=pair_preserved,
        on_off_swapped=on_off_swapped,
        apply_naa_ref=steps["naa_ref"],
        apply_invert=steps["invert"],
        apply_edit_align=steps["edit_align"],
        apply_joint_ref=steps["joint_ref"],
    )
    diagnostics.update(step_diag)
    return spectra, diagnostics
