"""Big GABA in-vivo MEGA-PRESS quantification (Siemens-first).

Big GABA (`external/data-biggaba`) is a multi-vendor, multi-site in-vivo brain MRS
dataset (GE / Philips / Siemens, 3T). Unlike the phantom benchmark there is no
ground-truth concentration; evaluation is within-vendor / cross-site reproducibility
and agreement with published reference ranges (Mikkelsen 2017/2019). See
``docs/biggaba-scope.md`` for the full plan.

All three vendors are supported, each with its own reader feeding a shared,
vendor-agnostic MEGA tail (``_finish_reconstruction``): split the single **TE 68 ms
GABA+** acquisition into its two edit sub-spectra, robustly F&P-average each,
orient ON/OFF from the edited-difference sign so GABA/Glx are upright, Klose ECC,
residual-water sub-spectrum align, Cr(3.027) reference, difference, HLSVD water
removal, then LCModel RAW/control jobs with vendor-specific bases.

IMPORTANT: the edit ON/OFF sub-spectra are **interleaved inside the ``_68`` file**,
per vendor - the ``_68``/``_80`` file pair is TE 68 ms GABA+ vs TE 80 ms
**MM-suppressed** (a different experiment), NOT edit-off vs edit-on. The edit
dimension is:

* **Siemens** - Twix ``.dat`` (``mapvbvd``), edit on the ``Eco`` counter (0/1);
  separate ``_H2O`` water reference, Roemer combine; ``raw_transform='conjugate'``.
* **Philips** - SDAT/SPAR (``philips_sdat``, VAX-F floats), edit on row alternation
  (even/odd); already coil-combined, ``_ref`` water; ``raw_transform='conjugate'``.
* **GE** - P-file ``.7`` (``ge_pfile``, rev-24 header), edit on frame alternation
  (even/odd); raw multi-coil + internal water-reference frames, Roemer combine,
  resampled 5000->2000 Hz to the basis grid; ``raw_transform='identity'`` (P-files
  already match LCModel's sense).
"""

from __future__ import annotations

import csv
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .collect import parse_table
from .controls import write_control, write_raw, write_water_raw
from .lcmodel import sha256_file
from .preprocess import align_state_robust, apply_frequency_phase, ppm_axis
from .scanner_dat import (
    DEFAULT_SCANNER_RAW_SCALE,
    coil_weights_from_water,
    combine_coils,
    finalize_stage1_spectra,
    read_twix_data,
    scale_spectra,
    transform_fid,
)
from .util import clean_name, path_for_publish

# ---------------------------------------------------------------------------
# Dataset layout
# ---------------------------------------------------------------------------

VENDOR_BY_PREFIX = {"G": "GE", "P": "Philips", "S": "Siemens"}
ACQUISITIONS = ("megapress", "press")
# MEGA-PRESS acquisitions per subject: ``68`` is the TE 68 ms GABA+ experiment, ``80``
# the separate TE 80 ms MM-suppressed experiment; both hold the two edit sub-spectra.
EDIT_CONDITIONS = ("68", "80")

# --- Tissue-corrected water scaling (Osprey OspreyQuantify.m / Gasparovic 2006) ---
# MR-visible water concentration per compartment (mmol/kg) and 3T water T1/T2 (s).
TISSUE_WATER_CONC = {"GM": 43300.0, "WM": 36080.0, "CSF": 53840.0}
TISSUE_WATER_T1 = {"GM": 1.331, "WM": 0.832, "CSF": 3.817}
TISSUE_WATER_T2 = {"GM": 0.110, "WM": 0.0792, "CSF": 0.503}
# GABA relaxation at 3T (Puts/Edden); used for the edited-difference metabolite.
GABA_T1, GABA_T2 = 1.31, 0.088
# Creatine at 3T, the values of Gannet; used for unedited spectra.
CR_T1, CR_T2 = 1.35, 0.458 / 3
# Big GABA protocol timing (s): MEGA-PRESS and short-TE PRESS.
BIGGABA_TR, BIGGABA_TE, BIGGABA_PRESS_TE = 2.0, 0.068, 0.035


def metabolite_attenuation(t1: float, t2: float, *, tr: float = BIGGABA_TR, te: float = BIGGABA_TE) -> float:
    """Fraction of the signal left by relaxation."""
    return float((1.0 - np.exp(-tr / t1)) * np.exp(-te / t2))


def tissue_water_scaling(
    f_gm: float, f_wm: float, f_csf: float,
    *, tr: float = BIGGABA_TR, te: float = BIGGABA_TE,
    t1_metab: float = GABA_T1, t2_metab: float = GABA_T2,
    te_water: float | None = None,
) -> tuple[float, float, float]:
    """Tissue- and relaxation-corrected water-scaling factors for LCModel.

    Returns ``(wconc, atth2o, attmet)`` such that LCModel's water-scaled output
    ``(S_M/S_W) * wconc * atth2o / attmet`` is the tissue-corrected molal
    concentration (Gasparovic 2006 / Osprey). ``wconc`` is the voxel water
    concentration with the CSF metabolite-dilution correction; ``atth2o`` the
    water-concentration-weighted relaxation attenuation; ``attmet`` the metabolite
    relaxation attenuation. Pure WM reduces to ~35880 (the LCModel default).
    ``te_water`` is the echo time of the water reference when it differs from ``te``
    (a substituted TE 80 ms reference).
    """
    frac = {"GM": f_gm, "WM": f_wm, "CSF": f_csf}
    conc_numer = sum(frac[t] * TISSUE_WATER_CONC[t] for t in frac)
    if conc_numer <= 0:
        return BIGGABA_WATER_CONCENTRATION, 1.0, 1.0
    te_w = te if te_water is None else te_water
    relax_w = {t: (1.0 - np.exp(-tr / TISSUE_WATER_T1[t])) * np.exp(-te_w / TISSUE_WATER_T2[t]) for t in frac}
    atth2o = sum(frac[t] * TISSUE_WATER_CONC[t] * relax_w[t] for t in frac) / conc_numer
    wconc = conc_numer / (1.0 - f_csf) if f_csf < 1.0 else conc_numer
    attmet = metabolite_attenuation(t1_metab, t2_metab, tr=tr, te=te)
    return float(wconc), float(atth2o), float(attmet)


def load_tissue_fractions(root: Path) -> dict[tuple[str, str, str], tuple[float, float, float]]:
    """Load `voxel_tissue_fractions.csv` -> {(vendor, site, subjID): (fGM,fWM,fCSF)}.

    The CSV site column ("S1") is the Big GABA site without the acquisition suffix
    ("S1_MP"); callers look up with the bare site.
    """
    path = root / "voxel_tissue_fractions.csv"
    out: dict[tuple[str, str, str], tuple[float, float, float]] = {}
    if not path.is_file():
        return out
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            try:
                key = (row["vendor"], row["site"], row["subjID"])
                out[key] = (float(row["fGM"]), float(row["fWM"]), float(row["fCSF"]))
            except (KeyError, ValueError):
                continue
    return out


# In-vivo brain water-scaling reference. The benchmark uses pure-water proton
# concentration; in vivo the LCModel convention is WCONC ~= 35880 (pure tissue
# water, no relaxation correction). This is deliberately UNCALIBRATED - tissue
# fraction and T1/T2 attenuation are a follow-up (voxel_tissue_fractions.csv).
BIGGABA_WATER_CONCENTRATION = 35880.0

# Vendor -> LCModel bases. "kasier" (Kaiser-windowed) matches the benchmark's
# Siemens difference basis; keep it as the default for consistency across the repo.
BIGGABA_BASIS_TAG = "kasier"

# LCModel basis grid (BADELT 5e-4 -> 2000 Hz). Vendors acquired at a coarser
# spectral width (Siemens/Philips already match; GE at 5000 Hz is resampled).
BIGGABA_BASIS_DWELL = 5.0e-4
BIGGABA_BASIS_NPTS = 2048


def biggaba_basis(basis_root: Path, vendor: str, variant: str, tag: str = BIGGABA_BASIS_TAG) -> Path:
    """Resolve the vendor/variant LCModel basis file.

    Vendor names follow the on-disk basis filenames (note ``Phillips`` is the
    dataset's spelling of Philips).
    """
    if variant == "press":
        # Short-TE PRESS is unedited and not vendor-sensitive, so all three vendors use
        # the one official LCModel provided 3T PRESS TE=35 ms basis (Provencher; the
        # "recommended" non-`all` set - Cr/NAA/Glu/Gln/mI/GSH/GABA/Tau/... ). It lives in
        # the sibling ``press/`` tree (basis_root is ``lcmodel/megapress``).
        return basis_root.parent / "press" / "3t" / "press_te35_3t_v3.basis"
    vendor_basis = {"GE": "GE", "Philips": "Phillips", "Siemens": "Siemens"}[vendor]
    # The default Kaiser edit-off basis has no tag suffix; tagged bases (e.g. the
    # Osprey-MM set) carry the tag on both variants.
    off_suffix = "" if tag == BIGGABA_BASIS_TAG else f"_{tag}"
    if variant == "diff":
        name = f"MEGAPRESS_difference_{vendor_basis}_3T_{tag}.basis"
    elif variant == "off":
        name = f"MEGAPRESS_edit_off_{vendor_basis}_3T{off_suffix}.basis"
    else:
        raise ValueError(f"Unknown Big GABA variant: {variant}")
    return basis_root / name


@dataclass
class BigGabaSubject:
    vendor: str
    site: str  # e.g. "S1_MP"
    subject: str  # e.g. "S01"
    directory: Path
    files: dict[str, Path] = field(default_factory=dict)

    @property
    def label(self) -> str:
        return f"{self.site}/{self.subject}"


def discover_biggaba_subjects(
    root: Path,
    acquisition: str = "megapress",
    vendors: tuple[str, ...] = ("Siemens",),
) -> list[BigGabaSubject]:
    """Enumerate subject folders under ``<root>/<acquisition>``.

    Only subjects whose vendor is in ``vendors`` are returned. Files are indexed
    by a normalised key (``68``/``80`` metabolite, ``68_h2o``/``80_h2o`` water,
    plus Philips/GE variants) so vendor readers can pick what they need.
    """
    base = root / acquisition
    if not base.is_dir():
        raise SystemExit(f"Big GABA acquisition directory not found: {base}")
    subjects: list[BigGabaSubject] = []
    for site_dir in sorted(p for p in base.iterdir() if p.is_dir()):
        prefix = site_dir.name[:1]
        vendor = VENDOR_BY_PREFIX.get(prefix)
        if vendor is None or vendor not in vendors:
            continue
        for subj_dir in sorted(p for p in site_dir.iterdir() if p.is_dir()):
            files = _index_subject_files(subj_dir)
            if not files:
                continue
            subjects.append(
                BigGabaSubject(
                    vendor=vendor,
                    site=site_dir.name,
                    subject=subj_dir.name,
                    directory=subj_dir,
                    files=files,
                )
            )
    return subjects


# Matches both edited MEGA-PRESS (``_GABA_68``/``_GABA_80``) and short-TE PRESS
# (``_PRESS_35``) files. The condition maps to a key base: 68/80 for MEGA, ``press``
# for PRESS; ``_h2o`` (Siemens water), ``_act``/``_ref`` (Philips), and the extension
# suffix (Philips/GE) disambiguate the rest.
_FILE_KEY_RE = re.compile(
    r"_(GABA_68|GABA_80|PRESS_35)(_H2O)?(?:_(act|ref))?\.(dat|sdat|spar|7)$", re.IGNORECASE
)
_COND_KEY = {"gaba_68": "68", "gaba_80": "80", "press_35": "press"}


def _index_subject_files(subj_dir: Path) -> dict[str, Path]:
    files: dict[str, Path] = {}
    for path in sorted(subj_dir.iterdir()):
        match = _FILE_KEY_RE.search(path.name)
        if not match:
            continue
        cond, water, role, ext = match.groups()
        ext = ext.lower()
        key = _COND_KEY[cond.lower()]
        if water:
            key += "_h2o"
        if role:  # Philips act/ref
            key += f"_{role.lower()}"
        if ext in {"sdat", "spar", "7"}:
            key += f"_{ext}"
        files[key] = path
    return files


def _check_condition(condition: str) -> str:
    """Validate a MEGA-PRESS condition; the LCModel jobs use only ``68`` (TE 68 ms bases)."""
    condition = str(condition)
    if condition not in EDIT_CONDITIONS:
        raise ValueError(
            f"unknown Big GABA MEGA-PRESS condition {condition!r}; expected one of {EDIT_CONDITIONS}"
        )
    return condition


# A water reference must be far stronger than the water-suppressed metabolite data
# (about 100x in Big GABA). Some Siemens files are not (S6_MP S01-S06 TE 68 ms, about
# 1.5x): coil weights and Klose ECC from them turn the spectrum into noise.
WATER_REFERENCE_MIN_RATIO = 10.0


def _water_reference_ratio(water_data: np.ndarray, data: np.ndarray) -> float:
    """Peak raw magnitude of the water reference over that of the metabolite transients."""
    peak = float(np.abs(data).max())
    return float(np.abs(water_data).max()) / peak if peak > 0 else float("inf")


# ---------------------------------------------------------------------------
# Siemens reconstruction
# ---------------------------------------------------------------------------


def _noise_whitening_matrix(data: np.ndarray, noise_fraction: float = 0.25) -> np.ndarray:
    """Coil noise-whitening matrix from the noise-dominated tail of the FID.

    Big GABA processing estimates the coil noise covariance from the acquired
    multi-coil data (no separate noise scan is released), then decorrelates the
    coils for an optimal-SNR (GLS/whitened-Roemer) combination. Returns W with
    ``W Psi WH ~= I`` (W = L-1 from the Cholesky Psi = L LH); identity if the estimate
    is singular.
    """
    n_points = data.shape[0]
    tail = data[int((1.0 - noise_fraction) * n_points):, :, :]
    noise = tail.reshape(-1, data.shape[1])  # (samples, coils)
    if noise.shape[0] < data.shape[1]:
        return np.eye(data.shape[1], dtype=complex)
    psi = np.cov(noise.T)
    try:
        chol = np.linalg.cholesky(psi + 1e-12 * np.eye(psi.shape[0]))
        return np.linalg.inv(chol)
    except np.linalg.LinAlgError:
        return np.eye(data.shape[1], dtype=complex)


def _align_average(transients: np.ndarray, dwell: float, *, align: bool = True) -> tuple[np.ndarray, dict]:
    """Robust per-transient F&P registration + residual-weighted average.

    ``transients`` is ``(points, n)``. This must be applied *within* a single edit
    sub-spectrum: aligning across the ON/OFF dimension would phase-align the two
    conditions onto each other and turn their difference into a sum.
    """
    meta: dict[str, object] = {"transients": int(transients.shape[1])}
    if not align or transients.shape[1] <= 1:
        meta["transients_kept"] = int(transients.shape[1])
        return _normalise_global_phase(transients.mean(axis=1)), meta
    aligned = align_state_robust(transients, dwell)
    t = np.arange(transients.shape[0]) * dwell
    corrected = transients * np.exp(
        1j * (2.0 * np.pi * aligned.shifts_hz[None, :] * t[:, None]
              + np.deg2rad(aligned.phases_deg[None, :]))
    )
    meta["transients_kept"] = int(np.count_nonzero(aligned.keep))
    meta["mean_shift_hz"] = float(np.mean(aligned.shifts_hz))
    meta["mean_abs_phase_deg"] = float(np.mean(np.abs(aligned.phases_deg)))
    fid = np.sum(corrected * aligned.weights[None, :], axis=1)
    return _normalise_global_phase(fid), meta


def _normalise_global_phase(fid: np.ndarray) -> np.ndarray:
    """Rotate an averaged sub-spectrum so its first FID point is real-positive.

    FID[0] is dominated by (residual) water, which is identical in the edit-ON and
    edit-OFF sub-spectra, so this puts both on a common zero-order phase without
    touching the metabolite difference. It is what removes Philips' 180 deg row-storage
    convention (otherwise ON - OFF *adds* instead of cancelling Cr).
    """
    if fid.size == 0 or fid[0] == 0:
        return fid
    return fid * np.exp(-1j * np.angle(fid[0]))


def _twix_edit_counter(counters: dict, n_acquisitions: int) -> str:
    """Name of the Twix loop counter that carries the two MEGA edit states.

    WIP 529 (``svs_edit_529``) puts the edit state on ``Eco``; the Minnesota
    ``svs_edit_859*`` sequences put it on ``Ide``.
    """
    for name in ("Eco", "Ide"):
        values = np.asarray(counters.get(name, []))
        if values.size == n_acquisitions and len(np.unique(values)) == 2:
            return name
    found = {name: np.unique(np.asarray(counters.get(name, []))).tolist() for name in ("Eco", "Ide")}
    raise RuntimeError(
        f"expected a 2-state Eco or Ide edit counter over {n_acquisitions} acquisitions, got {found}"
    )


def _reconstruct_siemens_pair(
    edit_dat: Path, water_dat: Path, *, raw_data_correct: bool = False,
    noise_decorrelation: bool = False, alternative_water_dats: tuple[Path, ...] = (),
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Split one Siemens MEGA acquisition (TE 68 or 80 ms) into its two edit sub-spectra.

    The MEGA edit dimension is the Twix ``Eco`` counter (WIP 529) or ``Ide`` counter
    (Minnesota ``svs_edit_859*``), 2 states, interleaved, 160 averages each, *inside* ``S<id>_GABA_68.dat`` (or ``_80.dat``) - NOT the ``_68``/``_80``
    file pair (those are the TE 68 ms GABA+ and TE 80 ms MM-suppressed
    experiments). Returns ``(fid_a, fid_b, water_fid, meta)``.

    A water reference weaker than ``WATER_REFERENCE_MIN_RATIO`` times the metabolite
    data is replaced by the first usable one in ``alternative_water_dats`` (the same
    subject's other-TE reference, same session and coil); ``meta`` records which file
    was used. Without a usable reference the acquisition fails.
    """
    data, meta = read_twix_data(edit_dat, raw_data_correct=raw_data_correct)
    counters = meta.pop("_counters", {}) or {}
    ratios = []
    for candidate in (water_dat, *alternative_water_dats):
        water_data, _ = read_twix_data(
            candidate, require_acquisition_metadata=False, raw_data_correct=raw_data_correct
        )
        ratio = _water_reference_ratio(water_data, data)
        ratios.append(f"{candidate.name} {ratio:.1f}x")
        if ratio >= WATER_REFERENCE_MIN_RATIO:
            break
    else:
        raise RuntimeError(
            f"{edit_dat.name}: no usable water reference (signal over the metabolite data: "
            f"{', '.join(ratios)}; needs {WATER_REFERENCE_MIN_RATIO:g}x)"
        )
    meta["water_reference"] = candidate
    meta["water_reference_ratio"] = ratio
    meta["water_reference_substituted"] = candidate != water_dat
    meta["water_reference"] = candidate.name
    if noise_decorrelation:
        whiten = _noise_whitening_matrix(data)
        data = np.einsum("ij,pjk->pik", whiten, data)
        water_data = np.einsum("ij,pjk->pik", whiten, water_data)
    weights = coil_weights_from_water(water_data)
    combined = combine_coils(data, weights)  # (points, acquisitions)
    water_fid = combine_coils(water_data, weights).mean(axis=1)

    try:
        counter = _twix_edit_counter(counters, combined.shape[1])
    except RuntimeError as exc:
        raise RuntimeError(f"{edit_dat.name}: {exc}") from None
    eco = np.asarray(counters[counter])
    states = np.unique(eco)
    dwell = float(meta["deltat"])
    fid_a, meta_a = _align_average(combined[:, eco == states[0]], dwell)
    fid_b, _ = _align_average(combined[:, eco == states[1]], dwell)
    meta.update(meta_a)
    meta["edit_split"] = f"twix_{counter.lower()}"
    return fid_a, fid_b, water_fid, meta


def _zero_order_phase_from_peak(spectrum: np.ndarray, ppm: np.ndarray, lo: float, hi: float) -> float:
    """0-order phase (rad) that rotates the strongest peak in [lo,hi] to +real."""
    mask = (ppm >= lo) & (ppm <= hi)
    if not mask.any():
        return 0.0
    window = spectrum[mask]
    peak = window[int(np.argmax(np.abs(window)))]
    return float(-np.angle(peak))


def _reference_peak(
    fid: np.ndarray, dwell: float, hzpppm: float, target_ppm: float, search_ppm: float
) -> tuple[np.ndarray, float]:
    """Frequency-reference so the strongest peak near ``target_ppm`` sits exactly there.

    Osprey references MEGA data to the total-creatine singlet (3.027 ppm); doing so
    on the edit-off spectrum puts the whole cohort on a common axis right next to
    the GABA region. Returns the shifted FID and the applied shift (Hz).
    """
    if hzpppm <= 0 or dwell <= 0:
        return fid, 0.0
    ppm = ppm_axis(len(fid), dwell, hzpppm)
    mask = (ppm >= target_ppm - search_ppm) & (ppm <= target_ppm + search_ppm)
    if not mask.any():
        return fid, 0.0
    spectrum = np.abs(_spec(fid))
    idx = np.flatnonzero(mask)[int(np.argmax(spectrum[mask]))]
    shift_hz = (float(ppm[idx]) - target_ppm) * hzpppm
    return apply_frequency_phase(fid, dwell, shift_hz, 0.0), shift_hz


def _klose_ecc_single(fid: np.ndarray, water_fid: np.ndarray) -> np.ndarray:
    """Klose (1990) eddy-current correction on an averaged FID (Osprey op_eccKlose).

    Divides the FID by the phase of the water-unsuppressed reference. Applied to
    the averaged FID, not raw transients.
    """
    if water_fid is None or len(water_fid) != len(fid) or np.linalg.norm(water_fid) == 0:
        return fid
    return fid * np.exp(-1j * np.unwrap(np.angle(water_fid)))


def _spec(fid: np.ndarray) -> np.ndarray:
    return np.fft.fftshift(np.fft.fft(fid))


def _classify_off_on(
    fid_a: np.ndarray,
    fid_b: np.ndarray,
    dwell: float,
    hzpppm: float,
) -> tuple[bool, dict[str, float]]:
    """Assign edit-OFF / edit-ON from the NAA region (Osprey osp_onOffClassifyMEGA).

    The edit-OFF sub-spectrum carries the larger absolute NAA (2.01 ppm) real
    peak (the edit-ON pulse at 1.9 ppm partially perturbs it). Returns
    ``(a_is_off, metrics)``. Mirrors Osprey's ``max(|reA|-|reB|)`` vs
    ``max(|reB|-|reA|)`` test over 1.7-2.3 ppm.
    """
    ppm = ppm_axis(len(fid_a), dwell, hzpppm)
    mask = (ppm >= 1.7) & (ppm <= 2.3)
    re_a = np.abs(np.real(_spec(fid_a)))[mask]
    re_b = np.abs(np.real(_spec(fid_b)))[mask]
    diff_ab = float(np.max(re_a - re_b)) if mask.any() else 0.0
    diff_ba = float(np.max(re_b - re_a)) if mask.any() else 0.0
    a_is_off = diff_ab >= diff_ba
    return a_is_off, {"classify_diff_ab": diff_ab, "classify_diff_ba": diff_ba}


def _align_subspec_water(
    off: np.ndarray,
    on: np.ndarray,
    dwell: float,
    hzpppm: float,
    *,
    centre_ppm: float = 4.68,
    half_ppm: float = 0.22,
) -> tuple[np.ndarray, dict[str, float]]:
    """Align ON to OFF by minimising the residual-*water* subtraction artefact.

    Osprey's ``osp_editSubSpecAlign`` for GABA-edited MEGA: the residual water
    peak is the common signal in both sub-spectra, so frequency+phase adjusting ON
    to minimise ``real(OFF) - real(ON)`` over a narrow reference window removes the
    dominant subtraction artefact. When the residual water is unstable the water
    lock misaligns the metabolites, so Osprey falls back to the Choline singlet
    (3.2 ppm). We fit BOTH references and keep whichever leaves the smaller residual
    of the creatine CH2 singlet (3.92 ppm) in the difference: editing does not change
    it, and neither fit uses it. NAA cannot serve, since the editing pulse at 1.9 ppm
    saturates it. Each fit starts from the offset of the largest points in its window
    and from zero, as noise or the slope of the water can set the first. Run BEFORE
    water removal. Returns the aligned ON FID, fit params, and reference used.
    """
    ppm = ppm_axis(len(off), dwell, hzpppm)
    t = np.arange(len(on)) * dwell
    spec_off = _spec(off)
    spec_on = _spec(on)
    scale = float(np.max(np.abs(np.real(np.concatenate([spec_off, spec_on]))))) or 1.0
    check_win = (ppm >= 3.87) & (ppm <= 3.97)

    def _fit(centre: float, half: float) -> tuple[np.ndarray, float, float]:
        win = (ppm >= centre - half) & (ppm <= centre + half)
        if not win.any():
            return on, 0.0, 0.0
        target = np.real(spec_off)[win] / scale
        ppm_w = ppm[win]
        # A positive shift lowers the ppm of a peak.
        f0 = (float(ppm_w[np.argmax(np.abs(np.real(spec_on)[win]))])
              - float(ppm_w[np.argmax(np.abs(np.real(spec_off)[win]))])) * hzpppm

        def residual(params: np.ndarray) -> np.ndarray:
            shift_hz, phase_deg = params
            adj = on * np.exp(1j * (2.0 * np.pi * shift_hz * t + np.deg2rad(phase_deg)))
            return np.real(_spec(adj))[win] / scale - target

        fits = [least_squares(residual, x0=np.array([start, 0.0]), method="lm", max_nfev=200) for start in (f0, 0.0)]
        res = min(fits, key=lambda fit: fit.cost)
        shift_hz, phase_deg = float(res.x[0]), float(res.x[1])
        return on * np.exp(1j * (2.0 * np.pi * shift_hz * t + np.deg2rad(phase_deg))), shift_hz, phase_deg

    def _residual(aligned_on: np.ndarray) -> float:
        d = np.real(_spec(aligned_on - off))[check_win]
        return float(np.sum(d * d))

    candidates = [("water", centre_ppm, half_ppm), ("choline", 3.2, 0.09)]
    best = None
    for name, centre, half in candidates:
        aligned, shift_hz, phase_deg = _fit(centre, half)
        score = _residual(aligned)
        if best is None or score < best[0]:
            best = (score, name, aligned, shift_hz, phase_deg)
    _, reference, aligned, shift_hz, phase_deg = best
    return aligned, {
        "subspec_shift_hz": shift_hz,
        "subspec_phase_deg": phase_deg,
        "subspec_reference": reference,
    }


def _orient_edit_conditions(
    fid_a: np.ndarray,
    fid_b: np.ndarray,
    dwell: float,
    hzpppm: float,
) -> tuple[bool, dict[str, float]]:
    """Legacy GABA/Glx-sign orientation (retained for tests / fallback).

    Phase both spectra so NAA (2.01 ppm) is upright, then test whether ``a - b``
    has positive-real GABA (3.0) + Glx (3.75). Returns ``(a_is_on, metrics)``.
    """
    n = len(fid_a)
    ppm = ppm_axis(n, dwell, hzpppm)
    spec_a = np.fft.fftshift(np.fft.fft(fid_a))
    spec_b = np.fft.fftshift(np.fft.fft(fid_b))
    phase = _zero_order_phase_from_peak(spec_a + spec_b, ppm, 1.9, 2.1)
    diff = (spec_a - spec_b) * np.exp(1j * phase)
    edited = ((ppm >= 2.9) & (ppm <= 3.1)) | ((ppm >= 3.6) & (ppm <= 3.9))
    score = float(np.real(diff[edited]).sum())
    return score >= 0.0, {"orientation_score": score, "orientation_phase_rad": phase}


@dataclass
class BigGabaReconstruction:
    spectra: dict[str, np.ndarray]  # off, diff, water
    off_water: np.ndarray
    meta: dict


def reconstruct_siemens_subject(
    subject: BigGabaSubject,
    *,
    raw_transform: str = "conjugate",
    raw_scale: float = DEFAULT_SCANNER_RAW_SCALE,
    ecc: bool = True,
    subspec_align: bool = True,
    water_removal: bool = True,
    reference_off: bool = True,
    noise_decorrelation: bool = False,
    condition: str = "68",
) -> BigGabaReconstruction:
    """Full Siemens reconstruction following Osprey's MEGA processing order.

    Uses one acquisition, ``S<id>_GABA_<condition>.dat`` with its ``_H2O`` water
    reference: ``condition="68"`` (default) is the TE 68 ms GABA+ experiment,
    ``"80"`` the separate TE 80 ms MM-suppressed experiment. Within either file the
    two edit sub-spectra are interleaved on the Twix ``Eco`` counter. Each
    sub-spectrum is coil-combined and robustly F&P-averaged, then the shared MEGA
    tail applies Klose ECC, NAA-region OFF/ON classification, residual-water
    sub-spectrum alignment, Cr referencing, difference, HLSVD water removal.
    """
    condition = _check_condition(condition)
    files = subject.files
    for key in (condition, f"{condition}_h2o"):
        if key not in files:
            raise RuntimeError(f"{subject.label}: missing Siemens file for '{key}'")

    others = [c for c in EDIT_CONDITIONS if c != condition and f"{c}_h2o" in files]
    fid_a, fid_b, water, meta = _reconstruct_siemens_pair(
        files[condition], files[f"{condition}_h2o"], noise_decorrelation=noise_decorrelation,
        alternative_water_dats=tuple(files[f"{c}_h2o"] for c in others),
    )
    water_condition = condition
    if meta["water_reference_substituted"]:
        water_condition = next(c for c in others if files[f"{c}_h2o"].name == meta["water_reference"])
    return _finish_reconstruction(
        subject,
        fid_a=fid_a, water_a=water, meta_a=meta, path_a=files[condition],
        fid_b=fid_b, water_b=water, path_b=files[condition],
        raw_transform=raw_transform, raw_scale=raw_scale,
        ecc=ecc, subspec_align=subspec_align,
        water_removal=water_removal, reference_off=reference_off,
        extra_meta={
            "condition": condition,
            "water_reference": meta["water_reference"],
            "water_reference_ratio": meta["water_reference_ratio"],
            "water_reference_substituted": meta["water_reference_substituted"],
            "water_reference_te_s": int(water_condition) / 1000.0,
        },
        label_a=meta["edit_split"][5:] + "0", label_b=meta["edit_split"][5:] + "1",
    )


def _finish_reconstruction(
    subject: BigGabaSubject,
    *,
    fid_a: np.ndarray, water_a: np.ndarray, meta_a: dict, path_a: Path,
    fid_b: np.ndarray, water_b: np.ndarray, path_b: Path,
    raw_transform: str, raw_scale: float,
    ecc: bool, subspec_align: bool, water_removal: bool, reference_off: bool,
    extra_meta: dict | None = None,
    label_a: str = "A", label_b: str = "B",
) -> BigGabaReconstruction:
    """Vendor-agnostic MEGA tail shared by all three vendor paths.

    Takes the two already-averaged **edit sub-spectra** of a single TE 68 ms GABA+
    acquisition (split on the vendor's edit dimension) plus its water reference,
    then follows Osprey's order: Klose ECC on the averaged FIDs, NAA-region OFF/ON
    classification, residual-water sub-spectrum alignment, Cr(3.027) referencing,
    difference, HLSVD water removal and fixed scaling.
    """
    dwell = float(meta_a["deltat"])
    hzpppm = float(meta_a["hzpppm"])

    # LCModel-facing convention (matches the benchmark scanner path).
    fid_a = transform_fid(fid_a, raw_transform)
    fid_b = transform_fid(fid_b, raw_transform)
    water_a = transform_fid(water_a, raw_transform)
    water_b = transform_fid(water_b, raw_transform)

    # Klose ECC on the averaged FIDs (Osprey applies it here, not to transients).
    if ecc:
        fid_a = _klose_ecc_single(fid_a, water_a)
        fid_b = _klose_ecc_single(fid_b, water_b)

    # Classify edit-OFF / edit-ON from the NAA region (Osprey osp_onOffClassifyMEGA).
    a_is_off, classify = _classify_off_on(fid_a, fid_b, dwell, hzpppm)
    if a_is_off:
        off_fid, on_fid, off_water, on_water = fid_a, fid_b, water_a, water_b
        orientation = f"{label_a}=off,{label_b}=on"
        off_path, on_path = path_a, path_b
    else:
        off_fid, on_fid, off_water, on_water = fid_b, fid_a, water_b, water_a
        orientation = f"{label_b}=off,{label_a}=on"
        off_path, on_path = path_b, path_a

    # Align ON to OFF on the residual water peak to suppress subtraction artefacts
    # (Osprey osp_editSubSpecAlign), done before water removal.
    align_meta: dict[str, float] = {"subspec_shift_hz": 0.0, "subspec_phase_deg": 0.0}
    if subspec_align:
        on_fid, align_meta = _align_subspec_water(off_fid, on_fid, dwell, hzpppm)

    diff_fid = on_fid - off_fid

    # Frequency-reference OFF to the total-creatine singlet (3.027 ppm, Osprey's
    # primary target) and carry the shift to DIFF so the cohort shares an axis.
    ref_shift_hz = 0.0
    if reference_off:
        off_fid, ref_shift_hz = _reference_peak(off_fid, dwell, hzpppm, 3.027, 0.15)
        if ref_shift_hz != 0.0:
            diff_fid = apply_frequency_phase(diff_fid, dwell, ref_shift_hz, 0.0)

    # HLSVD residual-water removal (no additional referencing - done above).
    spectra = {"off": off_fid, "diff": diff_fid, "water": on_water}
    spectra, finalize_meta = finalize_stage1_spectra(
        spectra, dwell, hzpppm, water_removal=water_removal, reference_off=False
    )
    spectra, scale_meta = scale_spectra(spectra, raw_scale, "fixed")
    off_water_scaled = off_water * scale_meta["raw_scale_effective"]

    meta = {
        "vendor": subject.vendor,
        "site": subject.site,
        "subject": subject.subject,
        "deltat": dwell,
        "hzpppm": hzpppm,
        "nunfil": int(len(off_fid)),
        "raw_transform": raw_transform,
        "edit_orientation": orientation,
        "edit_dat_off": str(off_path),
        "edit_dat_on": str(on_path),
        "klose_ecc_applied": bool(ecc),
        "off_reference_shift_hz": float(ref_shift_hz),
        "coils": int(meta_a.get("coils", 0)),
        "acquisitions": int(meta_a.get("acquisitions", 0)),
        "transients": int(meta_a.get("transients", 0)),
        "transients_kept": int(meta_a.get("transients_kept", 0)),
        "mean_shift_hz": float(meta_a.get("mean_shift_hz", 0.0)),
        "mean_abs_phase_deg": float(meta_a.get("mean_abs_phase_deg", 0.0)),
        "sequence": meta_a.get("sequence", ""),
        **classify,
        **align_meta,
        **finalize_meta,
        **scale_meta,
        **(extra_meta or {}),
    }
    return BigGabaReconstruction(spectra=spectra, off_water=off_water_scaled, meta=meta)


# ---------------------------------------------------------------------------
# Philips reconstruction (SDAT/SPAR)
# ---------------------------------------------------------------------------


def _philips_water_average(ref: np.ndarray) -> np.ndarray:
    """Average the water-reference rows, dropping all-zero rows. ``ref`` is (samples, rows).

    The Big GABA Philips MEGA water ``.sdat`` stores signal in only half its rows (the
    other half are exactly zero); a naive mean over all rows halves the water amplitude
    and inflates the water-scaled concentrations ~2x. A no-op where every row has signal
    (e.g. the single-row PRESS reference).
    """
    nonzero = np.abs(ref).sum(axis=0) > 0
    return ref[:, nonzero].mean(axis=1) if nonzero.any() else ref.mean(axis=1)


def _reconstruct_philips_pair(
    act_sdat: Path, act_spar: Path, ref_sdat: Path, ref_spar: Path,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Split one Philips MEGA acquisition (TE 68 or 80 ms) into its two edit sub-spectra.

    Philips SDAT is already coil-combined. The MEGA edit dimension is the strict
    row alternation: consecutive rows differ by ~180 deg at FID[0], and the two
    interleaved groups (160 each) are the edit-ON/OFF sub-spectra. Summing all 320
    rows naively cancels Cr ~26x but NAA only ~8x - the editing signature - which is
    why the ON/OFF split must happen before averaging.
    """
    from .philips_sdat import load_philips_condition, read_sdat, read_spar

    transients, meta = load_philips_condition(act_sdat, act_spar)  # (samples, rows)
    ref = read_sdat(ref_sdat, read_spar(ref_spar)).T
    # Its constant phase is no eddy current, and is unrelated to that of the metabolites.
    water_fid = _normalise_global_phase(_philips_water_average(ref))

    n_rows = transients.shape[1]
    if n_rows < 2 or n_rows % 2:
        raise RuntimeError(f"{act_sdat.name}: expected an even number of rows, got {n_rows}")
    dwell = float(meta["deltat"])
    fid_a, meta_a = _align_average(transients[:, 0::2], dwell)
    fid_b, _ = _align_average(transients[:, 1::2], dwell)
    meta.update(meta_a)
    meta.update({"coils": 0, "transients": n_rows, "edit_split": "row_alternation"})
    return fid_a, fid_b, water_fid, meta


def reconstruct_philips_subject(
    subject: BigGabaSubject,
    *,
    raw_transform: str = "conjugate",
    raw_scale: float = DEFAULT_SCANNER_RAW_SCALE,
    ecc: bool = True,
    subspec_align: bool = True,
    water_removal: bool = True,
    reference_off: bool = True,
    condition: str = "68",
) -> BigGabaReconstruction:
    """Full Philips reconstruction (SDAT/SPAR) via the shared MEGA tail.

    ``condition`` selects the acquisition, as for :func:`reconstruct_siemens_subject`:
    ``"68"`` (TE 68 ms GABA+, default) or ``"80"`` (TE 80 ms MM-suppressed).
    """
    condition = _check_condition(condition)
    files = subject.files
    keys = [f"{condition}_{part}" for part in ("act_sdat", "act_spar", "ref_sdat", "ref_spar")]
    for key in keys:
        if key not in files:
            raise RuntimeError(f"{subject.label}: missing Philips file for '{key}'")

    fid_a, fid_b, water, meta = _reconstruct_philips_pair(*(files[key] for key in keys))
    return _finish_reconstruction(
        subject,
        fid_a=fid_a, water_a=water, meta_a=meta, path_a=files[keys[0]],
        fid_b=fid_b, water_b=water, path_b=files[keys[0]],
        raw_transform=raw_transform, raw_scale=raw_scale,
        ecc=ecc, subspec_align=subspec_align,
        water_removal=water_removal, reference_off=reference_off,
        extra_meta={"condition": condition},
        label_a="row_even", label_b="row_odd",
    )


# ---------------------------------------------------------------------------
# GE reconstruction (P-file)
# ---------------------------------------------------------------------------


def _reconstruct_ge_pair(pfile: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Split one GE MEGA P-file (TE 68 or 80 ms) into its two edit sub-spectra.

    GE P-files carry raw multi-coil data plus internal water-reference frames (so,
    like Siemens, coil weights are Roemer weights from the water reference - but the
    reference lives in the same file). The MEGA edit dimension is the **frame
    alternation**: even/odd metabolite frames are the ON/OFF sub-spectra (their
    difference cancels Cr ~15x while NAA survives - the editing signature).
    Both sub-spectra and the water are resampled onto the basis grid.
    """
    from .ge_pfile import load_ge_condition, resample_fid

    metab_data, water_data, meta = load_ge_condition(pfile)  # (points, coils, frames)
    weights = coil_weights_from_water(water_data)
    combined = combine_coils(metab_data, weights)  # (points, frames)
    water_fid = combine_coils(water_data, weights).mean(axis=1)

    n_frames = combined.shape[1]
    if n_frames < 2 or n_frames % 2:
        raise RuntimeError(f"{pfile.name}: expected an even number of metabolite frames, got {n_frames}")
    dwell = float(meta["deltat"])
    fid_a, meta_a = _align_average(combined[:, 0::2], dwell)
    fid_b, _ = _align_average(combined[:, 1::2], dwell)

    # GE acquires at 5000 Hz / 4096 pts; resample to the vendor basis grid
    # (2000 Hz / 2048 pts, BADELT 5e-4) so LCModel sees a matched dwell.
    if abs(dwell - BIGGABA_BASIS_DWELL) > 1e-9:
        rs = lambda f: resample_fid(f, dwell, BIGGABA_BASIS_DWELL, BIGGABA_BASIS_NPTS)  # noqa: E731
        fid_a, fid_b, water_fid = rs(fid_a), rs(fid_b), rs(water_fid)
        meta["deltat"] = BIGGABA_BASIS_DWELL
        meta["resampled_from_dwell"] = dwell
    meta.update(meta_a)
    meta.update({"transients": n_frames, "edit_split": "frame_alternation"})
    return fid_a, fid_b, water_fid, meta


def reconstruct_ge_subject(
    subject: BigGabaSubject,
    *,
    raw_transform: str = "identity",
    raw_scale: float = DEFAULT_SCANNER_RAW_SCALE,
    ecc: bool = True,
    subspec_align: bool = True,
    water_removal: bool = True,
    reference_off: bool = True,
    condition: str = "68",
) -> BigGabaReconstruction:
    """Full GE reconstruction (P-file) via the shared MEGA tail.

    ``condition`` selects the acquisition, as for :func:`reconstruct_siemens_subject`:
    ``"68"`` (TE 68 ms GABA+, default) or ``"80"`` (TE 80 ms MM-suppressed).

    Unlike the Siemens Twix path, GE P-file data already follows LCModel's
    spectral convention, so ``raw_transform`` defaults to ``"none"`` (conjugating
    would mirror the metabolites about the 4.7 ppm carrier, e.g. NAA 2.0 -> 7.4).
    """
    condition = _check_condition(condition)
    files = subject.files
    key = f"{condition}_7"
    if key not in files:
        raise RuntimeError(f"{subject.label}: missing GE P-file for '{key}'")

    fid_a, fid_b, water, meta = _reconstruct_ge_pair(files[key])
    return _finish_reconstruction(
        subject,
        fid_a=fid_a, water_a=water, meta_a=meta, path_a=files[key],
        fid_b=fid_b, water_b=water, path_b=files[key],
        raw_transform=raw_transform, raw_scale=raw_scale,
        ecc=ecc, subspec_align=subspec_align,
        water_removal=water_removal, reference_off=reference_off,
        extra_meta={"condition": condition},
        label_a="frame_even", label_b="frame_odd",
    )


# ---------------------------------------------------------------------------
# PRESS (short-TE, unedited) reconstruction - single spectrum, all three vendors
# ---------------------------------------------------------------------------


def _load_press_siemens(subject: BigGabaSubject) -> tuple[np.ndarray, np.ndarray, dict]:
    for key in ("press", "press_h2o"):
        if key not in subject.files:
            raise RuntimeError(f"{subject.label}: missing Siemens PRESS file for '{key}'")
    data, meta = read_twix_data(subject.files["press"])
    meta.pop("_counters", None)
    water_data, _ = read_twix_data(subject.files["press_h2o"], require_acquisition_metadata=False)
    weights = coil_weights_from_water(water_data)
    combined = combine_coils(data, weights)                          # (points, acquisitions)
    water_fid = combine_coils(water_data, weights).mean(axis=1)
    fid, avg_meta = _align_average(combined, float(meta["deltat"]))
    meta.update(avg_meta)
    meta["sequence"] = "Siemens PRESS"
    return fid, water_fid, meta


def _load_press_philips(subject: BigGabaSubject) -> tuple[np.ndarray, np.ndarray, dict]:
    from .philips_sdat import load_philips_condition, read_sdat, read_spar

    for key in ("press_act_sdat", "press_act_spar", "press_ref_sdat", "press_ref_spar"):
        if key not in subject.files:
            raise RuntimeError(f"{subject.label}: missing Philips PRESS file for '{key}'")
    transients, meta = load_philips_condition(subject.files["press_act_sdat"], subject.files["press_act_spar"])
    ref = read_sdat(subject.files["press_ref_sdat"], read_spar(subject.files["press_ref_spar"])).T
    water_fid = _philips_water_average(ref)
    fid, avg_meta = _align_average(transients, float(meta["deltat"]))
    meta.update(avg_meta)
    meta["sequence"] = "Philips PRESS"
    return _normalise_global_phase(fid), _normalise_global_phase(water_fid), meta


def _load_press_ge(subject: BigGabaSubject) -> tuple[np.ndarray, np.ndarray, dict]:
    from .ge_pfile import load_ge_condition, resample_fid

    if "press_7" not in subject.files:
        raise RuntimeError(f"{subject.label}: missing GE PRESS P-file 'press_7'")
    metab_data, water_data, meta = load_ge_condition(subject.files["press_7"])
    weights = coil_weights_from_water(water_data)
    combined = combine_coils(metab_data, weights)                   # (points, frames)
    water_fid = combine_coils(water_data, weights).mean(axis=1)
    dwell = float(meta["deltat"])
    fid, avg_meta = _align_average(combined, dwell)
    if abs(dwell - BIGGABA_BASIS_DWELL) > 1e-9:                     # resample to the basis grid
        rs = lambda f: resample_fid(f, dwell, BIGGABA_BASIS_DWELL, BIGGABA_BASIS_NPTS)  # noqa: E731
        fid, water_fid = rs(fid), rs(water_fid)
        meta["deltat"] = BIGGABA_BASIS_DWELL
        meta["resampled_from_dwell"] = dwell
    meta.update(avg_meta)
    meta["sequence"] = "GE PRESS"
    return fid, water_fid, meta


_PRESS_LOADERS = {
    "Siemens": (_load_press_siemens, "conjugate"),
    "Philips": (_load_press_philips, "conjugate"),
    "GE": (_load_press_ge, "identity"),
}


def reconstruct_press_subject(
    subject: BigGabaSubject,
    *,
    raw_transform: str | None = None,
    raw_scale: float = DEFAULT_SCANNER_RAW_SCALE,
    ecc: bool = True,
    water_removal: bool = True,
    reference: bool = True,
) -> BigGabaReconstruction:
    """Reconstruct one short-TE PRESS acquisition (unedited, single spectrum).

    Reuses the vendor loaders but drops the MEGA edit machinery: all transients are
    robustly F&P-averaged into a single spectrum, then Klose ECC, total-creatine
    (3.027 ppm) referencing and HLSVD residual-water removal. The single metabolite
    spectrum is exposed under the ``press`` key (with its water reference).
    """
    if subject.vendor not in _PRESS_LOADERS:
        raise RuntimeError(f"{subject.label}: PRESS not implemented for vendor {subject.vendor}")
    loader, default_transform = _PRESS_LOADERS[subject.vendor]
    fid, water, meta = loader(subject)
    transform = raw_transform if raw_transform is not None else default_transform
    dwell, hzpppm = float(meta["deltat"]), float(meta["hzpppm"])

    fid = transform_fid(fid, transform)
    water = transform_fid(water, transform)
    if ecc:
        fid = _klose_ecc_single(fid, water)
    ref_shift_hz = 0.0
    if reference:
        fid, ref_shift_hz = _reference_peak(fid, dwell, hzpppm, 3.027, 0.15)

    spectra = {"off": fid, "water": water}   # keyed 'off' so the shared tail water-removes it
    spectra, finalize_meta = finalize_stage1_spectra(
        spectra, dwell, hzpppm, water_removal=water_removal, reference_off=False
    )
    spectra, scale_meta = scale_spectra(spectra, raw_scale, "fixed")
    spectra = {"press": spectra["off"], "water": spectra["water"]}
    out_meta = {
        "vendor": subject.vendor, "site": subject.site, "subject": subject.subject,
        "deltat": dwell, "hzpppm": hzpppm, "nunfil": int(len(fid)),
        "raw_transform": transform, "sequence": meta.get("sequence", ""),
        "acquisition": "press", "off_reference_shift_hz": float(ref_shift_hz),
        "klose_ecc_applied": bool(ecc),
        "coils": int(meta.get("coils", 0)), "acquisitions": int(meta.get("acquisitions", 0)),
        "transients": int(meta.get("transients", 0)),
        "transients_kept": int(meta.get("transients_kept", 0)),
        **finalize_meta, **scale_meta,
    }
    return BigGabaReconstruction(spectra=spectra, off_water=spectra["water"], meta=out_meta)


# ---------------------------------------------------------------------------
# Job preparation
# ---------------------------------------------------------------------------


def refit_megapress_profile(
    source: Path, output: Path, profile: str, binary: Path,
    *, basis_root: Path | None = None, basis_tag: str | None = None,
) -> Path:
    """Re-fit an existing edited-MEGA-PRESS run's DIFF jobs with a different approach.

    The two edited-MEGA-PRESS "approaches" that change only the *difference* fit - the control
    profile (stiff baseline vs the MM3co variants) and the difference basis tag (kasier vs
    govindaraju) - are both settled here without re-reconstructing: the reconstruction and the
    edit-off fit are approach-independent. This copies the source run (the reconstructed RAW is
    small - the FID, not the raw twix), rewrites each diff control to ``profile`` (and, if
    ``basis_tag`` is given, to that vendor's difference basis), and re-runs LCModel on the diff
    jobs only (off is reused). Lets ``make quant`` produce the approach comparison cheaply.
    """
    import re as _re
    import shutil as _shutil

    from .lcmodel import run_jobs

    source, output, binary = source.resolve(), output.resolve(), binary.resolve()
    if basis_root is not None:
        basis_root = basis_root.resolve()
    if output.exists():
        _shutil.rmtree(output)
    _shutil.copytree(source, output)
    for job in sorted(output.glob("*/*/*/diff")):
        ctl = (job / "control.file").read_text()
        g = lambda k: _re.search(rf"^{k}=(.+)$", ctl, _re.M)  # noqa: E731
        use_water = bool(g("dows")) and (job / "data.h2o").is_file()
        if basis_root is not None and basis_tag is not None:
            vendor = job.parts[-4]  # <output>/<vendor>/<site>/<subject>/diff
            basis = biggaba_basis(basis_root, vendor, "diff", tag=basis_tag)
        else:
            basis = Path(g("filbas").group(1).strip().strip("'"))
        write_control(
            job / "control.file", basis,
            int(g("nunfil").group(1)), float(g("deltat").group(1)), float(g("hzpppm").group(1)),
            (g("key").group(1).strip() if g("key") else "210387309"), profile, "diff",
            water_reference=use_water,
            water_concentration=float(g("wconc").group(1)) if g("wconc") else BIGGABA_WATER_CONCENTRATION,
            water_attenuation=float(g("atth2o").group(1)) if g("atth2o") else 1.0,
            metabolite_attenuation=float(g("attmet").group(1)) if g("attmet") else 1.0,
        )
        (job / "out.table").unlink(missing_ok=True)
    run_jobs(output, binary, force=False)  # off jobs keep their out.table and are skipped
    collect_biggaba_results(output)
    return output


def prepare_biggaba_jobs(
    root: Path,
    basis_root: Path,
    output: Path,
    *,
    acquisition: str = "megapress",
    vendors: tuple[str, ...] = ("Siemens",),
    variant: str = "both",
    control_profile: str = "megapress-biggaba",
    key: str = "210387309",
    water_scaling: bool = True,
    tissue_correction: bool = True,
    noise_decorrelation: bool = False,
    basis_tag: str = BIGGABA_BASIS_TAG,
    water_concentration: float = BIGGABA_WATER_CONCENTRATION,
    limit: int = 0,
    subjects: list[BigGabaSubject] | None = None,
) -> int:
    """Write LCModel RAW/control jobs for Big GABA subjects.

    Implements all three MEGA-PRESS vendors (Siemens Twix, Philips SDAT/SPAR, GE
    P-file); other datasets are discovered but skipped with a warning. When
    ``tissue_correction`` and the tissue-fractions CSV are available, water scaling
    is tissue- and relaxation-corrected per subject (Gasparovic/Osprey); otherwise
    it falls back to the uncalibrated pure-WM ``water_concentration``.

    Pass ``subjects`` to quantify an externally-discovered cohort (e.g. WAND, which
    reuses the Siemens Twix path) instead of discovering under ``root``.
    """
    if acquisition == "press":
        variants = ["press"]  # unedited short-TE PRESS is a single spectrum
        # The MEGA controls have no 'press' variant; default to the PRESS control.
        if control_profile.startswith("megapress-biggaba"):
            control_profile = "press-biggaba"
    else:
        variants = ["off", "diff"] if variant == "both" else [variant]
    # LCModel runs in each job's cwd, so the basis path in the control file must be
    # absolute (a relative path would resolve against the job dir and fail: MYBASI).
    basis_root = basis_root.resolve()
    tissue_fractions = load_tissue_fractions(root) if tissue_correction else {}
    if subjects is None:
        subjects = discover_biggaba_subjects(root, acquisition=acquisition, vendors=vendors)
    if limit > 0:
        subjects = subjects[:limit]
    output.mkdir(parents=True, exist_ok=True)
    records: list[dict] = []
    written = 0
    for subject in subjects:
        if subject.vendor not in ("Siemens", "Philips", "GE"):
            print(f"WARNING: skipping {subject.label}: {subject.vendor} reader not implemented", flush=True)
            continue
        try:
            if acquisition == "press":  # short-TE PRESS: single unedited spectrum
                recon = reconstruct_press_subject(subject)
            elif subject.vendor == "Siemens":
                recon = reconstruct_siemens_subject(
                    subject,
                    noise_decorrelation=noise_decorrelation,
                )
            elif subject.vendor == "Philips":  # SDAT/SPAR; already coil-combined
                recon = reconstruct_philips_subject(subject)
            else:  # GE P-file; raw multi-coil + internal water-reference frames
                recon = reconstruct_ge_subject(subject)
        except Exception as exc:  # noqa: BLE001 - surface and continue
            print(f"WARNING: skipping {subject.label}: {exc}", flush=True)
            continue
        # Per-subject water scaling: tissue-corrected where fractions exist.
        site_key = re.sub(r"_(MP|P)$", "", subject.site)
        fractions = tissue_fractions.get((subject.vendor, site_key, subject.subject))
        if fractions is not None:
            if acquisition == "press":
                wconc, atth2o, attmet = tissue_water_scaling(
                    *fractions, te=BIGGABA_PRESS_TE, t1_metab=CR_T1, t2_metab=CR_T2
                )
            else:
                # Both edit variants take the factor of GABA, so that GABA+/Cr is the ratio of
                # the signals; biggaba_water_calibration corrects creatine for its own.
                wconc, atth2o, attmet = tissue_water_scaling(
                    *fractions, te_water=recon.meta.get("water_reference_te_s")
                )
            tissue_meta = {"tissue_corrected": True, "fGM": fractions[0], "fWM": fractions[1], "fCSF": fractions[2]}
        else:
            wconc, atth2o, attmet = water_concentration, 1.0, 1.0
            tissue_meta = {"tissue_corrected": False}
        for current in variants:
            fid = recon.spectra[current]
            water_fid = recon.spectra["water"] if current == "diff" else recon.off_water
            basis = biggaba_basis(basis_root, subject.vendor, current, tag=basis_tag)
            out_dir = (
                output
                / subject.vendor
                / subject.site
                / f"{clean_name(subject.subject)}"
                / current
            )
            out_dir.mkdir(parents=True, exist_ok=True)
            write_raw(out_dir / "data.raw", fid, f"{subject.label}:{current}:biggaba-siemens")
            use_water = water_scaling and water_fid is not None and len(water_fid) == len(fid)
            if use_water:
                write_water_raw(out_dir / "data.h2o", water_fid, f"{subject.label}:water:biggaba-siemens")
            write_control(
                out_dir / "control.file",
                basis,
                len(fid),
                float(recon.meta["deltat"]),
                float(recon.meta["hzpppm"]),
                key,
                control_profile,
                current,
                water_reference=use_water,
                water_concentration=wconc,
                water_attenuation=atth2o,
                metabolite_attenuation=attmet,
            )
            meta = {
                "dataset": "biggaba",
                "acquisition": acquisition,
                "series": subject.site,
                "site": subject.site,
                "subject": subject.subject,
                "id": subject.subject,
                "sample": subject.subject,
                "vendor": subject.vendor,
                "source": f"biggaba_{subject.vendor.lower()}",
                "input_source": f"biggaba_{subject.vendor.lower()}",
                "variant": current,
                "basis": path_for_publish(basis),
                "basis_sha256": sha256_file(basis),
                "basis_tag": basis_tag,
                "control_profile": control_profile,
                "water_referenced": bool(use_water),
                "water_concentration": wconc if use_water else "",
                "water_attenuation": atth2o if use_water else "",
                "metabolite_attenuation": attmet if use_water else "",
                "raw_sha256": sha256_file(out_dir / "data.raw"),
                "control_sha256": sha256_file(out_dir / "control.file"),
                **tissue_meta,
                **recon.meta,
            }
            (out_dir / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
            records.append(meta)
            written += 1
    (output / "biggaba_manifest.json").write_text(json.dumps(records, indent=2, sort_keys=True))
    return written


# ---------------------------------------------------------------------------
# Result collection and reproducibility reporting
# ---------------------------------------------------------------------------

# Per-subject QC: LCModel's own bound on GABA+ (CRLB) and a creatine reference. The fitted
# values themselves are not limited, since that would select subjects by the result.
GABA_SD_CEILING = 20

# Accepted healthy adult brain total creatine (Cr+PCr), mM, GM/WM mix. The water-scaled
# edit-off Cr differs between vendors, so each vendor's absolute scale is set to this value -
# see ``biggaba_water_calibration`` (creatine-referenced absolute quantification).
ACCEPTED_TISSUE_TCR = 8.0

# All-metabolite relative-concentration reporting (edit-off fit). Each OFF metabolite is
# reported relative to total creatine (LCModel's own ``ratio_cr``) and to NAA - the
# scale-invariant relative concentrations the repo cares about. The edit-off vendor basis
# is proton-normalised, so these medians are tissue-molar-consistent (e.g. NAA/tCr ~= 1.3,
# the physiological value) across all three vendors. Two complementary checks are reported:
# ``in_range`` (median within a physiological 3T literature band - a plausibility check,
# not a Big-GABA-official acceptance metric) and ``consistent`` (metab/Cr CV below
# ``CONSISTENCY_CV_MAX`` - the scale-invariant within-cohort reproducibility). Only GABA+/Cr
# has an official value; it is scored formally in ``biggaba_reference_match``.
METAB_SD_CEILING = 20  # per-metabolite CRLB gate for the relative-concentration summary
MAD_OUTLIER_K = 3.5    # robust outlier cut: drop |x - median| > k * 1.4826 * MAD
# Within-cohort reproducibility ceiling: published Big GABA metabolite CVs run ~10-20%;
# a metabolite whose relative concentration reproduces below this is flagged "consistent".
CONSISTENCY_CV_MAX = 25.0
# Display name -> edit-off out.table metabolite key.
BIGGABA_OFF_METABOLITES = {
    "NAA": "NAA",
    "Glu": "Glu",
    "Gln": "Gln",
    "mI": "mI",
    "GSH": "GSH",
}
# Order of the relative-concentration table (OFF metabolites then edited GABA+).
BIGGABA_RELATIVE_ORDER = ["NAA", "Glu", "Gln", "mI", "GSH", "GABA"]
# Physiological 3T brain metabolite/tCr plausibility bands (generous literature consensus,
# NOT Big-GABA-official). Confirmed by the full 3-vendor run: NAA/Cr ~1.3, Glu/Cr ~0.7-0.8,
# mI/Cr ~0.6-0.8, GSH/Cr ~0.17-0.27, Gln/Cr ~0.17-0.20 - all within these bands. GABA+/Cr
# has no band here (its raw edited-difference value carries the calibrated Gannet offset and
# is scored separately in biggaba_reference_match).
BIGGABA_METABOLITE_RANGES = {
    "NAA": (1.1, 1.7),
    "Glu": (0.55, 1.3),
    "Gln": (0.10, 0.50),
    "mI":  (0.40, 1.0),
    "GSH": (0.05, 0.35),
}

# Short-TE PRESS (unedited) reporting. The official LCModel PRESS basis has Cr and PCr
# separate (LCModel's ``ratio_cr`` references their sum = tCr, so metab/Cr = metab/tCr,
# as for the MEGA off basis), and myo-inositol is ``Ins``. Short-TE resolves the coupled
# metabolites better than the TE68 edit-off, so Glu/tCr runs higher (~1.0-1.5).
BIGGABA_PRESS_OFF_METABOLITES = {
    "NAA": "NAA", "Glu": "Glu", "Gln": "Gln", "mI": "Ins", "GSH": "GSH",
    "GABA": "GABA", "Tau": "Tau",
}
BIGGABA_PRESS_ORDER = ["NAA", "Glu", "Gln", "mI", "GSH", "Tau", "GABA"]
# Physiological 3T short-TE PRESS metab/tCr plausibility bands (literature; not official).
BIGGABA_PRESS_RANGES = {
    "NAA": (1.1, 1.7),
    "Glu": (0.8, 1.7),
    "Gln": (0.10, 0.55),
    "mI":  (0.40, 1.0),
    "GSH": (0.05, 0.35),
    "Tau": (0.02, 0.45),
    "GABA": (0.02, 0.35),
}

SUBJECT_FIELDS = [
    "vendor", "site", "subject",
    "gaba_water", "gaba_water_cal", "gaba_sd_percent", "gaba_cr",
    "glu_water", "gln_water", "naa_diff_water",
    "cr_off", "naa_off",
    "naa_cr", "glu_cr", "gln_cr", "mi_cr", "gsh_cr",
    "edit_orientation",
    "qc_pass", "qc_reason",
]


def _qc(gaba_sd: float, gaba_cr: float) -> tuple[bool, str]:
    """Per-subject QC verdict + reason for the first failed check."""
    if math.isnan(gaba_cr):
        return False, "no_fit"
    if gaba_sd > GABA_SD_CEILING:
        return False, f"crlb>{GABA_SD_CEILING}"
    return True, "pass"


def _creatine_relaxation(meta: dict) -> float:
    """Factor that turns edit-off creatine, scaled with the relaxation of GABA, into its own."""
    used = meta.get("metabolite_attenuation")
    if not meta.get("tissue_corrected") or not used:
        return 1.0
    return float(used) / metabolite_attenuation(CR_T1, CR_T2)


def _conc(rows: dict[str, dict], metabolite: str) -> tuple[float, int, float]:
    row = rows.get(metabolite)
    if not row:
        return math.nan, 999, math.nan
    return float(row["lcmodel_concentration"]), int(row["sd_percent"]), float(row["ratio_cr"])


def _sample_stats(values: list[float]) -> dict[str, float]:
    finite = [v for v in values if v is not None and not math.isnan(v)]
    n = len(finite)
    if n == 0:
        return {"n": 0, "mean": math.nan, "std": math.nan, "cv_percent": math.nan}
    mean = sum(finite) / n
    if n >= 2:
        var = sum((v - mean) ** 2 for v in finite) / (n - 1)
        std = math.sqrt(var)
    else:
        std = 0.0
    cv = 100.0 * std / mean if mean else math.nan
    return {"n": n, "mean": mean, "std": std, "cv_percent": cv}


def _robust_cv(values: list[float]) -> float:
    """1.4826 MAD over the median in percent, which a few extreme fits do not change."""
    median = float(np.median(values)) if values else math.nan
    if not median > 0:
        return math.nan
    return 100.0 * 1.4826 * float(np.median(np.abs(np.asarray(values) - median))) / median


def _robust_stats(values: list[float], *, outlier_k: float = MAD_OUTLIER_K) -> dict[str, float]:
    """Median/CV summary with MAD-based outlier rejection.

    Reports the median (robust centre) and the mean/SD/CV over the inliers. Outliers
    are points more than ``outlier_k`` scaled-MADs from the median (1.4826*MAD ~= sigma
    for a normal); with < 4 finite points no rejection is applied (MAD is not
    estimable). This is what stops a couple of wild per-metabolite fits from inflating
    a vendor's CV - the direct cause of the previously anomalous Siemens spread.
    """
    finite = [float(v) for v in values if v is not None and not math.isnan(v)]
    n0 = len(finite)
    if n0 == 0:
        return {"n": 0, "n_outliers": 0, "median": math.nan,
                "mean": math.nan, "std": math.nan, "cv_percent": math.nan}
    med = float(np.median(finite))
    inliers = finite
    if n0 >= 4:
        scaled = 1.4826 * float(np.median([abs(v - med) for v in finite]))
        if scaled > 0:
            inliers = [v for v in finite if abs(v - med) <= outlier_k * scaled]
    n = len(inliers)
    med_in = float(np.median(inliers))
    mean = sum(inliers) / n
    std = math.sqrt(sum((v - mean) ** 2 for v in inliers) / (n - 1)) if n >= 2 else 0.0
    cv = 100.0 * std / mean if mean else math.nan
    return {"n": n, "n_outliers": n0 - n, "median": med_in,
            "mean": mean, "std": std, "cv_percent": cv}


def _biggaba_metabolite_relative_rows(
    subject_rows: list[dict],
    order: list[str] | None = None,
    ranges: dict[str, tuple[float, float]] | None = None,
) -> list[dict]:
    """Per (vendor, metabolite) relative-concentration summary from a fit.

    For each metabolite in ``order`` (default ``BIGGABA_RELATIVE_ORDER``) and each vendor, pools the
    per-metabolite-QC-passing subjects (its own CRLB ``sd`` <= ``METAB_SD_CEILING``) and
    reports the robust median +/- CV of metabolite/Cr and metabolite/NAA (MAD outlier
    rejection, so a couple of wild fits no longer inflate a vendor's CV). Two judgment
    columns: ``in_range`` (metab/Cr median within its physiological literature band,
    ``BIGGABA_METABOLITE_RANGES`` - a plausibility check) and ``consistent`` (metab/Cr CV
    <= ``CONSISTENCY_CV_MAX``, the scale-invariant within-cohort reproducibility). GABA+/Cr
    carries no band (calibrated Gannet offset); it is scored in biggaba_reference_match.
    """
    order = order or BIGGABA_RELATIVE_ORDER
    ranges = ranges if ranges is not None else BIGGABA_METABOLITE_RANGES
    vendors = sorted({r["vendor"] for r in subject_rows})
    out_rows: list[dict] = []
    for vendor in vendors:
        members = [r for r in subject_rows if r["vendor"] == vendor]
        for disp in order:
            gated = [m["_metab"][disp] for m in members
                     if disp in m.get("_metab", {}) and m["_metab"][disp]["sd"] <= METAB_SD_CEILING]
            cr_stats = _robust_stats([g["cr"] for g in gated])
            naa_stats = _robust_stats([g["naa"] for g in gated])
            cr_cv = cr_stats["cv_percent"]
            lo, hi = ranges.get(disp, (math.nan, math.nan))
            med = cr_stats["median"]
            in_range = (
                "" if math.isnan(lo) or math.isnan(med)
                else ("yes" if lo <= med <= hi else "no")
            )
            consistent = (
                "" if cr_stats["n"] < 2 or math.isnan(cr_cv)
                else ("yes" if cr_cv <= CONSISTENCY_CV_MAX else "no")
            )
            out_rows.append({
                "vendor": vendor,
                "metabolite": disp,
                "n": cr_stats["n"],
                "n_outliers": cr_stats["n_outliers"],
                "cr_median": cr_stats["median"],
                "cr_cv_percent": cr_cv,
                "naa_median": naa_stats["median"],
                "naa_cv_percent": naa_stats["cv_percent"],
                "ref_lo": lo,
                "ref_hi": hi,
                "in_range": in_range,
                "consistent": consistent,
            })
    return out_rows


def biggaba_water_calibration(subject_rows: list[dict]) -> dict[str, dict]:
    """Per-vendor absolute water calibration anchored to physiological tissue tCr.

    The water-scaled edit-off Cr (``cr_off``) differs between vendors. One factor per vendor
    = ``ACCEPTED_TISSUE_TCR / median(cr_off)`` over QC-passing subjects, with creatine
    corrected for its own relaxation, is applied to GABA+/water. Returns ``{vendor: {n, cr_off_median, factor}}``.
    """
    by_vendor: dict[str, list[float]] = {}
    for r in subject_rows:
        cr = r.get("cr_off")
        gsd, gcr = r.get("gaba_sd_percent"), r.get("gaba_cr")
        if gsd is None or gcr is None or not _qc(gsd, gcr)[0]:
            continue
        if isinstance(cr, (int, float)) and cr == cr and cr > 0:
            by_vendor.setdefault(r["vendor"], []).append(float(cr) * r.get("_cr_relaxation", 1.0))
    out: dict[str, dict] = {}
    for vendor, crs in by_vendor.items():
        med = float(np.median(crs))
        out[vendor] = {"n": len(crs), "cr_off_median": med,
                       "factor": ACCEPTED_TISSUE_TCR / med if med > 0 else math.nan}
    return out


def collect_biggaba_results(input_root: Path, output: Path | None = None) -> Path:
    """Aggregate LCModel Big GABA jobs into per-subject and reproducibility CSVs.

    Emits ``biggaba_subject_results.csv`` (one row per subject: GABA+/water,
    GABA+/Cr, and QC metabolites) and ``biggaba_reproducibility.csv`` +
    ``biggaba_reproducibility.md`` (mean +/- std and CV of GABA+ per site and per
    vendor - the primary consistency metric, since there is no ground truth).

    GABA+/water is the water-scaled GABA from the edited-difference fit; GABA+/Cr
    divides it by total creatine from the co-registered edit-off fit (the standard
    Big GABA cross-spectrum reference).
    """
    input_root = Path(input_root)
    output = output or input_root
    manifest_path = input_root / "biggaba_manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else []
    by_subject: dict[tuple[str, str, str], dict[str, dict]] = {}
    for meta in manifest:
        job_dir = (
            input_root / meta["vendor"] / meta["site"] / clean_name(meta["subject"]) / meta["variant"]
        )
        table = job_dir / "out.table"
        rows = {r["metabolite"]: r for r in parse_table(table)} if table.is_file() else {}
        key = (meta["vendor"], meta["site"], meta["subject"])
        by_subject.setdefault(key, {})[meta["variant"]] = {"meta": meta, "rows": rows}

    subject_rows: list[dict] = []
    for (vendor, site, subject), variants in sorted(by_subject.items()):
        diff = variants.get("diff", {})
        off = variants.get("off", {})
        diff_rows = diff.get("rows", {})
        off_rows = off.get("rows", {})
        # GABA+ = GABA + co-edited MM3co. Under the mm3co control profile LCModel
        # emits the CHCOMB combination "GABA+MM30" (whose %SD is the GABA+ CRLB);
        # without it only "GABA" is present. Auto-detect so both profiles work.
        gaba_key = "GABA+MM30" if "GABA+MM30" in diff_rows else "GABA"
        gaba, gaba_sd, _ = _conc(diff_rows, gaba_key)
        glu, _, _ = _conc(diff_rows, "Glu")
        gln, _, _ = _conc(diff_rows, "Gln")
        naa_diff, _, _ = _conc(diff_rows, "NAA")
        cr_off, _, _ = _conc(off_rows, "Cr")
        naa_off, _, _ = _conc(off_rows, "NAA")
        naa_ok = bool(naa_off) and not math.isnan(naa_off) and naa_off != 0
        gaba_cr = gaba / cr_off if cr_off and not math.isnan(cr_off) and cr_off != 0 else math.nan
        gaba_naa = gaba / naa_off if naa_ok else math.nan
        qc_pass, qc_reason = _qc(gaba_sd, gaba_cr)

        # All-metabolite relative concentrations from the edit-off fit (scale-invariant):
        # metab/Cr is LCModel's own ratio_cr; metab/NAA is derived from concentrations.
        # Stored under the hidden "_metab" key (not in SUBJECT_FIELDS, so the CSV writer's
        # extrasaction="ignore" drops it) and consumed by _biggaba_metabolite_relative_rows.
        metab: dict[str, dict[str, float]] = {}
        for disp, key in BIGGABA_OFF_METABOLITES.items():
            conc, sd, ratio_cr = _conc(off_rows, key)
            metab[disp] = {
                "cr": ratio_cr,
                "naa": conc / naa_off if naa_ok else math.nan,
                "sd": sd,
            }
        # GABA+ is the edited-difference fit referenced to the edit-off Cr/NAA.
        metab["GABA"] = {"cr": gaba_cr, "naa": gaba_naa, "sd": gaba_sd}

        subject_rows.append({
            "vendor": vendor,
            "site": site,
            "subject": subject,
            "gaba_water": gaba,
            "gaba_sd_percent": gaba_sd,
            "gaba_cr": gaba_cr,
            "glu_water": glu,
            "gln_water": gln,
            "naa_diff_water": naa_diff,
            "cr_off": cr_off,
            "naa_off": naa_off,
            "naa_cr": metab["NAA"]["cr"],
            "glu_cr": metab["Glu"]["cr"],
            "gln_cr": metab["Gln"]["cr"],
            "mi_cr": metab["mI"]["cr"],
            "gsh_cr": metab["GSH"]["cr"],
            "edit_orientation": (diff.get("meta") or off.get("meta") or {}).get("edit_orientation", ""),
            "qc_pass": int(qc_pass),
            "qc_reason": qc_reason,
            "_metab": metab,
            "_cr_relaxation": _creatine_relaxation(off.get("meta") or {}),
        })

    # Per-vendor absolute water calibration (creatine-referenced to physiological tCr).
    water_cal = biggaba_water_calibration(subject_rows)
    for row in subject_rows:
        factor = water_cal.get(row["vendor"], {}).get("factor", math.nan)
        gw = row.get("gaba_water")
        row["gaba_water_cal"] = (gw * factor) if (isinstance(gw, (int, float)) and gw == gw
                                                  and factor == factor) else math.nan
    cal_csv = output / "biggaba_water_calibration.csv"
    with cal_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["vendor", "n", "cr_off_median", "factor", "accepted_tcr_mM"],
            extrasaction="ignore")
        writer.writeheader()
        for vendor, meta in sorted(water_cal.items()):
            writer.writerow({k: _fmt(v) for k, v in
                             {**{"vendor": vendor}, **meta, "accepted_tcr_mM": ACCEPTED_TISSUE_TCR}.items()})

    subject_csv = output / "biggaba_subject_results.csv"
    with subject_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=SUBJECT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        for row in subject_rows:
            writer.writerow({k: _fmt(v) for k, v in row.items()})

    # Reproducibility: pool the QC-passing subjects per site and per vendor
    # (Big GABA reports after excluding failed fits).
    def _repro_rows(group_key: str) -> list[dict]:
        groups: dict[str, list[dict]] = {}
        for row in subject_rows:
            groups.setdefault(row[group_key], []).append(row)
        out_rows = []
        for name, members in sorted(groups.items()):
            passed = [m for m in members if m["qc_pass"]]
            water_stats = _sample_stats([m["gaba_water"] for m in passed])
            cr_stats = _sample_stats([m["gaba_cr"] for m in passed])
            all_cr = [m["gaba_cr"] for m in members if not math.isnan(m["gaba_cr"])]
            out_rows.append({
                "grouping": group_key,
                "group": name,
                "vendor": members[0]["vendor"],
                "n_subjects": len(members),
                "n_qc_pass": len(passed),
                "qc_pass_fraction": (len(passed) / len(members)) if members else math.nan,
                "gaba_water_mean": water_stats["mean"],
                "gaba_water_std": water_stats["std"],
                "gaba_water_cv_percent": water_stats["cv_percent"],
                "gaba_cr_mean": cr_stats["mean"],
                "gaba_cr_std": cr_stats["std"],
                "gaba_cr_median": float(np.median([m["gaba_cr"] for m in passed])) if passed else math.nan,
                "gaba_cr_robust_cv_percent": _robust_cv([m["gaba_cr"] for m in passed]),
                "n_fits": len(all_cr),
                "gaba_cr_all_median": float(np.median(all_cr)) if all_cr else math.nan,
                "gaba_cr_cv_percent": cr_stats["cv_percent"],
            })
        return out_rows

    repro_rows = _repro_rows("site") + _repro_rows("vendor")
    repro_fields = [
        "grouping", "group", "vendor", "n_subjects", "n_qc_pass", "qc_pass_fraction",
        "gaba_water_mean", "gaba_water_std", "gaba_water_cv_percent",
        "gaba_cr_mean", "gaba_cr_std", "gaba_cr_cv_percent",
        "gaba_cr_median", "gaba_cr_robust_cv_percent", "n_fits", "gaba_cr_all_median",
    ]
    repro_csv = output / "biggaba_reproducibility.csv"
    with repro_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=repro_fields, extrasaction="ignore")
        writer.writeheader()
        for row in repro_rows:
            writer.writerow({k: _fmt(v) for k, v in row.items()})

    # All-metabolite relative concentrations (metab/Cr and metab/NAA, per vendor).
    metabolite_rows = _biggaba_metabolite_relative_rows(subject_rows)
    metabolite_fields = [
        "vendor", "metabolite", "n", "n_outliers",
        "cr_median", "cr_cv_percent", "naa_median", "naa_cv_percent",
        "ref_lo", "ref_hi", "in_range", "consistent",
    ]
    metabolite_csv = output / "biggaba_metabolite_relative.csv"
    with metabolite_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=metabolite_fields, extrasaction="ignore")
        writer.writeheader()
        for row in metabolite_rows:
            writer.writerow({k: _fmt(v) for k, v in row.items()})

    _write_biggaba_markdown(output / "biggaba_reproducibility.md", subject_rows, repro_rows,
                            metabolite_rows, water_cal)

    # Agreement with the published Big GABA reference values (relative GABA+/Cr).
    report = biggaba_reference_match(subject_rows)
    _write_biggaba_reference_report(output / "biggaba_reference_match.md", report)
    (output / "biggaba_reference_match.json").write_text(json.dumps(report, indent=2, default=_fmt))
    return subject_csv


def collect_press_results(input_root: Path, output: Path | None = None) -> Path:
    """Aggregate LCModel short-TE PRESS jobs into per-subject + per-vendor relative reports.

    PRESS is unedited (a single spectrum), so - unlike ``collect_biggaba_results`` - there
    is no GABA+ difference. We report the per-vendor **median +/- CV** of each metabolite
    relative to total creatine (and to NAA), gated per metabolite (CRLB <= ``METAB_SD_CEILING``)
    with MAD outlier rejection, plus a physiological-band ``in_range`` flag and a within-cohort
    ``consistent`` (CV) flag. A subject passes QC when its NAA fit is confident.
    Emits ``biggaba_press_subject_results.csv`` + ``biggaba_press_metabolite_relative.csv`` +
    ``biggaba_press_report.md``.
    """
    input_root = Path(input_root)
    output = output or input_root
    manifest_path = input_root / "biggaba_manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else []
    subject_rows: list[dict] = []
    for meta in manifest:
        if meta.get("variant") != "press":
            continue
        table = input_root / meta["vendor"] / meta["site"] / clean_name(meta["subject"]) / "press" / "out.table"
        rows = {r["metabolite"]: r for r in parse_table(table)} if table.is_file() else {}
        naa_conc, naa_sd, _ = _conc(rows, "NAA")
        naa_ok = bool(naa_conc) and not math.isnan(naa_conc) and naa_conc != 0
        metab: dict[str, dict[str, float]] = {}
        for disp, key in BIGGABA_PRESS_OFF_METABOLITES.items():
            conc, sd, ratio_cr = _conc(rows, key)  # ratio_cr references tCr (Cr+PCr)
            metab[disp] = {"cr": ratio_cr, "naa": conc / naa_conc if naa_ok else math.nan, "sd": sd}
        qc_pass = int(naa_sd <= METAB_SD_CEILING and not math.isnan(metab["NAA"]["cr"]))
        subject_rows.append({
            "vendor": meta["vendor"], "site": meta["site"], "subject": meta["subject"],
            "naa_sd_percent": naa_sd,
            "naa_cr": metab["NAA"]["cr"], "glu_cr": metab["Glu"]["cr"],
            "ins_cr": metab["mI"]["cr"], "gsh_cr": metab["GSH"]["cr"],
            "qc_pass": qc_pass, "_metab": metab,
        })

    fields = ["vendor", "site", "subject", "naa_sd_percent", "naa_cr", "glu_cr", "ins_cr", "gsh_cr", "qc_pass"]
    subject_csv = output / "biggaba_press_subject_results.csv"
    with subject_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in subject_rows:
            writer.writerow({k: _fmt(v) for k, v in row.items()})

    metabolite_rows = _biggaba_metabolite_relative_rows(subject_rows, BIGGABA_PRESS_ORDER, BIGGABA_PRESS_RANGES)
    mfields = ["vendor", "metabolite", "n", "n_outliers", "cr_median", "cr_cv_percent",
               "naa_median", "naa_cv_percent", "ref_lo", "ref_hi", "in_range", "consistent"]
    metab_csv = output / "biggaba_press_metabolite_relative.csv"
    with metab_csv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=mfields, extrasaction="ignore")
        writer.writeheader()
        for row in metabolite_rows:
            writer.writerow({k: _fmt(v) for k, v in row.items()})

    _write_press_report(output / "biggaba_press_report.md", subject_rows, metabolite_rows)
    return subject_csv


def _write_press_report(path: Path, subject_rows: list[dict], metabolite_rows: list[dict]) -> None:
    n = len(subject_rows)
    passed = sum(r["qc_pass"] for r in subject_rows)
    by_vendor: dict[str, list[int]] = {}
    for r in subject_rows:
        entry = by_vendor.setdefault(r["vendor"], [0, 0])
        entry[0] += 1
        entry[1] += r["qc_pass"]
    lines = [
        "# Big GABA - in-vivo short-TE PRESS (unedited) relative concentrations",
        "",
        "Single-spectrum PRESS (TE=35 ms) quantified with the official LCModel provided 3T PRESS "
        "basis. No GABA+ difference (unedited); per-vendor **median +/- CV** of each metabolite "
        f"relative to total creatine and to NAA, gated per metabolite (CRLB <= {METAB_SD_CEILING} "
        "%SD) with MAD outlier rejection. `in range` = median within a physiological 3T PRESS "
        "literature band; `consistent` = metab/Cr CV within the reproducibility ceiling. Short-TE "
        "resolves the coupled metabolites better than the TE68 edit-off (Glu/tCr runs higher). A "
        f"subject passes QC when its NAA fit is confident (CRLB <= {METAB_SD_CEILING} %SD).",
        "",
        f"Subjects: {n}, NAA-QC pass {passed}/{n}. Per vendor: "
        + ", ".join(f"{v} {p}/{t}" for v, (t, p) in sorted(by_vendor.items())) + ".",
        "",
        "| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in metabolite_rows:
        def cell(median, cv):
            if math.isnan(median):
                return "-"
            return f"{median:.3g} ({cv:.0f}%)" if not math.isnan(cv) else f"{median:.3g}"
        rng = {"yes": "[ok]", "no": "[x]", "": "-"}[r["in_range"]]
        cons = {"yes": "[ok]", "no": "[x]", "": "-"}[r["consistent"]]
        lines.append(
            f"| {r['vendor']} | {r['metabolite']} | {r['n']} | "
            f"{cell(r['cr_median'], r['cr_cv_percent'])} | "
            f"{cell(r['naa_median'], r['naa_cv_percent'])} | {rng} | {cons} |"
        )
    lines.append("")
    path.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# Agreement with the published Big GABA reference values
# ---------------------------------------------------------------------------

# Accepted cross-site/vendor Big GABA values (the community "ground truth" for an
# in-vivo cohort that has no per-subject truth). GABA+/tCr from Mikkelsen et al.,
# "Big GABA" (NeuroImage 2017), Table of vendor means; GABA+/water reproducibility
# (CV) from "Big GABA II" (NeuroImage 2019). GABA+/Cr is the RELATIVE metric we
# hold ourselves to (scale-invariant, so unaffected by absolute water-scaling).
BIGGABA_REFERENCE = {
    "citation": "Mikkelsen et al., Big GABA (NeuroImage 2017) & Big GABA II (2019)",
    "gaba_cr": {  # GABA+/tCr: mean, across-subject SD, cohort CV%
        "overall": {"mean": 0.116, "sd": 0.014, "cv": 12.0, "within_site_cv": 9.5},
        "GE": {"mean": 0.123, "sd": 0.014, "cv": 11.5},
        "Philips": {"mean": 0.111, "sd": 0.013, "cv": 11.6},
        "Siemens": {"mean": 0.116, "sd": 0.012, "cv": 10.7},
    },
    "gaba_water_cv": {"cohort": 17.0, "within_site": 10.0},  # Big GABA II
}

# After the single global calibration, a vendor's mean GABA+/Cr "matches" the
# accepted value when it lies within this many across-subject SDs of the published
# vendor mean - a real, falsifiable test of the per-vendor pattern.
BIGGABA_MATCH_TOLERANCE_SD = 2.0
# Minimum QC-passing subjects for a vendor to be scored (a per-vendor cohort mean
# from a handful of subjects is not a testable statistic; it is reported, not scored).
BIGGABA_MATCH_MIN_N = 8


def _relative_qc(gaba_sd: float, gaba_cr: float) -> bool:
    """QC for the reference comparison, the same as for the subjects."""
    return _qc(gaba_sd, gaba_cr)[0]


def biggaba_reference_match(subject_rows: list[dict]) -> dict:
    """Score our per-vendor GABA+/Cr against the published Big GABA values.

    The comparison is deliberately **scale-invariant** (the repo's max-normalised-MAE
    philosophy - "we care about relative concentrations"). An LCModel edited-difference
    fit reports GABA+/Cr on a different absolute scale from the published Gannet-based
    values (a well-known methodological offset - editing efficiency + reference model),
    so we estimate a SINGLE global calibration factor from the well-powered vendors and
    then judge the per-vendor *pattern* and reproducibility (CV):

    1. Pool GABA+/Cr per vendor over relative-QC subjects.
    2. ``calibration`` = subject-count-weighted mean of ``published/ours`` over vendors
       with >= ``BIGGABA_MATCH_MIN_N`` subjects (one number, reported).
    3. ``our_cal = our_mean x calibration``; a vendor MATCHES when ``our_cal`` is within
       ``BIGGABA_MATCH_TOLERANCE_SD`` published SDs of the published mean.
    4. Headline = max-normalised MAE of ``our_cal`` vs published across scored vendors.

    Vendors with fewer than ``BIGGABA_MATCH_MIN_N`` subjects are reported but not scored
    (a per-vendor mean from a handful of subjects is not a testable cohort statistic).
    """
    ref = BIGGABA_REFERENCE["gaba_cr"]
    ref_max = max(v["mean"] for k, v in ref.items() if k != "overall")
    by_vendor: dict[str, list[float]] = {}
    for row in subject_rows:
        try:
            gaba_sd = float(row["gaba_sd_percent"])
            gaba_cr = float(row["gaba_cr"])
        except (TypeError, ValueError):
            continue  # missing/blank fit
        if _relative_qc(gaba_sd, gaba_cr):
            by_vendor.setdefault(row["vendor"], []).append(gaba_cr)

    stats = {v: _sample_stats(vals) for v, vals in by_vendor.items() if v in ref}
    scored = {v: s for v, s in stats.items() if s["n"] >= BIGGABA_MATCH_MIN_N}

    # Single global calibration factor (subject-count-weighted) from scored vendors.
    if scored:
        num = sum(ref[v]["mean"] / stats[v]["mean"] * stats[v]["n"] for v in scored if stats[v]["mean"])
        den = sum(stats[v]["n"] for v in scored)
        calibration = num / den if den else math.nan
    else:
        calibration = math.nan

    rows: list[dict] = []
    abs_errors: list[float] = []
    for vendor in sorted(stats):
        s = stats[vendor]
        published = ref[vendor]
        is_scored = vendor in scored
        our_cal = s["mean"] * calibration if calibration == calibration else math.nan
        dev = our_cal - published["mean"]
        dev_sd = dev / published["sd"] if published["sd"] else math.nan
        passed = is_scored and abs(dev_sd) <= BIGGABA_MATCH_TOLERANCE_SD
        if is_scored:
            abs_errors.append(abs(dev))
        rows.append({
            "vendor": vendor, "n_qc": s["n"], "scored": is_scored,
            "our_raw_mean": s["mean"], "our_sd": s["std"], "our_cv": s["cv_percent"],
            "our_cal_mean": our_cal,
            "ref_mean": published["mean"], "ref_sd": published["sd"], "ref_cv": published["cv"],
            "dev_cal": dev, "dev_cal_sd": dev_sd,
            "dev_raw_pct": 100.0 * (s["mean"] - published["mean"]) / published["mean"],
            "pass": passed,
        })
    n_max_mae = (sum(abs_errors) / len(abs_errors) / ref_max) if abs_errors else math.nan
    scored_rows = [r for r in rows if r["scored"]]
    return {
        "rows": rows,
        "calibration_factor": calibration,
        "max_normalised_mae": n_max_mae,
        "n_vendors_scored": len(scored_rows),
        "n_vendors_pass": sum(1 for r in scored_rows if r["pass"]),
        # One vendor sets its own calibration factor and would always match.
        "overall_pass": all(r["pass"] for r in scored_rows) if len(scored_rows) > 1 else None,
    }


def reference_verdict(report: dict) -> str:
    """Verdict in words; fewer than two vendors cannot be tested after the calibration."""
    passed = report.get("overall_pass")
    return "not testable" if passed is None else ("PASS" if passed else "FAIL")


def _write_biggaba_reference_report(path: Path, report: dict) -> None:
    ref = BIGGABA_REFERENCE
    cal = report["calibration_factor"]
    cal_str = f"{cal:.3f} (i.e. our scale is ~{1.0/cal:.1f}x the published Gannet scale)" \
        if cal == cal else "n/a (no well-powered vendor)"
    lines = [
        "# Big GABA - agreement with the published reference values",
        "",
        f"Reference: **{ref['citation']}**. GABA+/Cr is the **relative** metric we hold "
        "ourselves to (a ratio of two LCModel fits - scale-invariant, so unaffected by the "
        "per-vendor absolute water scaling). An LCModel edited-difference fit reports GABA+/Cr "
        "on a different *absolute* scale from the published Gannet-based values (a known "
        "methodological offset), so - matching the repo's max-normalised-MAE philosophy - we "
        "remove a **single global calibration factor** and then test the per-vendor pattern and "
        "reproducibility (CV).",
        "",
        f"- **Global calibration factor:** {cal_str}",
        f"- **Max-normalised MAE (calibrated GABA+/Cr vs published vendor means): "
        f"{report['max_normalised_mae']:.3f}**",
        f"- Vendors matching: {report['n_vendors_pass']}/{report['n_vendors_scored']} scored  .  "
        f"**overall: {reference_verdict(report)}**",
        "",
        f"QC: CRLB <= {GABA_SD_CEILING} %SD, with no limit on the value of GABA+/Cr. "
        f"A vendor is *scored* only with >= {BIGGABA_MATCH_MIN_N} QC-passing subjects; after "
        f"calibration it *matches* within +/-{BIGGABA_MATCH_TOLERANCE_SD:g} published SD.",
        "",
        "| Vendor | n (QC) | our raw GABA+/Cr +/-SD (CV%) | calibrated | published +/-SD (CV%) | Deltacal (SD) | scored | match |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in report["rows"]:
        cal_mean = "-" if r["our_cal_mean"] != r["our_cal_mean"] else f"{r['our_cal_mean']:.3f}"
        dcal = "-" if r["dev_cal_sd"] != r["dev_cal_sd"] else f"{r['dev_cal_sd']:+.1f}"
        verdict = "[ok]" if r["pass"] else ("[x]" if r["scored"] else "-")
        lines.append(
            f"| {r['vendor']} | {r['n_qc']} | "
            f"{r['our_raw_mean']:.3f} +/- {r['our_sd']:.3f} ({r['our_cv']:.0f}%) | {cal_mean} | "
            f"{r['ref_mean']:.3f} +/- {r['ref_sd']:.3f} ({r['ref_cv']:.0f}%) | {dcal} | "
            f"{'yes' if r['scored'] else f'n<{BIGGABA_MATCH_MIN_N}'} | {verdict} |"
        )
    lines += [
        "",
        "The **CV column is the reproducibility metric** (scale-free) and should track the "
        f"published values directly. Published overall GABA+/Cr: {ref['gaba_cr']['overall']['mean']:.3f} "
        f"+/- {ref['gaba_cr']['overall']['sd']:.3f} (cohort CV {ref['gaba_cr']['overall']['cv']:.0f}%, "
        f"within-site {ref['gaba_cr']['overall']['within_site_cv']:.1f}%); GABA+/water reproducibility "
        f"(Big GABA II): cohort CV {ref['gaba_water_cv']['cohort']:.0f}%, within-site "
        f"{ref['gaba_water_cv']['within_site']:.0f}%.",
        "",
    ]
    path.write_text("\n".join(lines))


def _fmt(value: object) -> object:
    if isinstance(value, float):
        if math.isnan(value):
            return ""
        return f"{value:.6g}"
    return value


def _write_biggaba_markdown(
    path: Path,
    subject_rows: list[dict],
    repro_rows: list[dict],
    metabolite_rows: list[dict] | None = None,
    water_cal: dict[str, dict] | None = None,
) -> None:
    n = len(subject_rows)
    passed = sum(1 for r in subject_rows if r["qc_pass"])
    reasons: dict[str, int] = {}
    for r in subject_rows:
        if not r["qc_pass"]:
            reasons[r["qc_reason"]] = reasons.get(r["qc_reason"], 0) + 1
    reason_str = ", ".join(f"{k}: {v}" for k, v in sorted(reasons.items())) or "none"
    lines = [
        "# Big GABA - in-vivo MEGA-PRESS reproducibility",
        "",
        "GABA+/water is the water-scaled GABA from the edited-difference fit, "
        "tissue- and relaxation-corrected per subject where voxel tissue fractions "
        "are available (Gasparovic/Osprey; uncalibrated pure-WM WCONC otherwise). "
        "GABA+/Cr divides it by total creatine from the co-registered edit-off fit. "
        "Statistics pool the **QC-passing** subjects per group (Big GABA reports after "
        f"excluding failed fits): CRLB <= {GABA_SD_CEILING} %SD. The fitted values are not limited. "
        "The robust CV is 1.4826 MAD over the median. The last column has the median over all fits, whatever their CRLB.",
        "",
        f"Subjects: {n}, QC-pass {passed}/{n}. Exclusions - {reason_str}.",
        "",
        "## Per vendor / site (QC-passing GABA+ mean +/- std, CV%)",
        "",
        "| Grouping | Group | Vendor | n | QC-pass | GABA+/water mean+/-std (CV%) | GABA+/Cr mean+/-std (CV%) | GABA+/Cr median (robust CV%) | all fits: GABA+/Cr median (n) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in repro_rows:
        def cell(mean, std, cv):
            if math.isnan(mean):
                return "-"
            return f"{mean:.3g} +/- {std:.2g} ({cv:.0f}%)"
        lines.append(
            f"| {r['grouping']} | {r['group']} | {r['vendor']} | {r['n_subjects']} | "
            f"{r['n_qc_pass']}/{r['n_subjects']} | "
            f"{cell(r['gaba_water_mean'], r['gaba_water_std'], r['gaba_water_cv_percent'])} | "
            f"{cell(r['gaba_cr_mean'], r['gaba_cr_std'], r['gaba_cr_cv_percent'])} | "
            f"{r['gaba_cr_median']:.3g} ({r['gaba_cr_robust_cv_percent']:.0f}%) | {r['gaba_cr_all_median']:.3g} ({r['n_fits']}) |"
        )

    if metabolite_rows:
        lines += [
            "",
            "## All-metabolite relative concentrations (edit-off fit, per vendor)",
            "",
            "Robust **median +/- CV%** of each metabolite relative to total creatine and to "
            f"NAA, over subjects whose own fit is confident (CRLB <= {METAB_SD_CEILING} %SD), "
            "with MAD-based outlier rejection so a few wild fits do not inflate a vendor's CV. "
            "The edit-off basis is proton-normalised, so the medians are **tissue-molar** "
            "(NAA/Cr ~1.3, the physiological value). **`in range`** flags the metab/Cr median "
            "against a physiological 3T literature band (a plausibility check, not a "
            "Big-GABA-official metric); **`consistent`** flags metab/Cr CV <= "
            f"{CONSISTENCY_CV_MAX:g}% (the scale-invariant within-cohort reproducibility, "
            "tracking the published Big GABA ~10-20%). GABA+/Cr is scored formally in "
            "`biggaba_reference_match.md`.",
            "",
            "| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
        for r in metabolite_rows:
            def rcell(median, cv):
                if math.isnan(median):
                    return "-"
                return f"{median:.3g} ({cv:.0f}%)" if not math.isnan(cv) else f"{median:.3g}"
            rng = {"yes": "[ok]", "no": "[x]", "": "-"}[r["in_range"]]
            cons = {"yes": "[ok]", "no": "[x]", "": "-"}[r["consistent"]]
            lines.append(
                f"| {r['vendor']} | {r['metabolite']} | {r['n']} | "
                f"{rcell(r['cr_median'], r['cr_cv_percent'])} | "
                f"{rcell(r['naa_median'], r['naa_cv_percent'])} | {rng} | {cons} |"
            )

    if water_cal:
        lines += [
            "",
            "## Per-vendor absolute water calibration",
            "",
            "The water-scaled edit-off Cr differs between vendors. Each vendor's scale is therefore set so "
            f"that its median Cr, corrected for the relaxation of creatine, is {ACCEPTED_TISSUE_TCR:g} mM: "
            "**factor = accepted tCr / median(cr_off)**, applied to GABA+/water -> `gaba_water_cal` (mM). "
            "These values are referenced to creatine and say nothing about the water scale itself. GABA+/Cr "
            "is the ratio of the signals, without relaxation correction.",
            "",
            "| Vendor | n | median cr_off | factor | calibrated GABA+/water (median, mM) |",
            "| --- | --- | --- | --- | --- |",
        ]
        cal_med: dict[str, list[float]] = {}
        for r in subject_rows:
            gw = r.get("gaba_water_cal")
            if r["qc_pass"] and isinstance(gw, (int, float)) and gw == gw:
                cal_med.setdefault(r["vendor"], []).append(gw)
        for vendor, meta in sorted(water_cal.items()):
            med = f"{float(np.median(cal_med[vendor])):.2f}" if cal_med.get(vendor) else "-"
            factor = meta["factor"]
            lines.append(
                f"| {vendor} | {meta['n']} | {meta['cr_off_median']:.2f} | "
                f"{factor:.4g} | {med} |"
            )

    lines.append("")
    path.write_text("\n".join(lines))
