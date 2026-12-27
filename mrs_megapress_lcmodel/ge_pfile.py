"""GE P-file reader (``.7``) for Big GABA MEGA-PRESS.

GE stores raw, un-combined multi-coil data in a proprietary P-file whose header
layout is keyed by the ``rdbm.h`` revision number (a float at byte 0). The Big
GABA GE data span **revisions 24.0 and 16.0**; the byte offsets below were taken
from ``spec2nii``'s GE header struct (``spec2nii/GE/ge_hdr_fields.py``) and
validated against the dataset. Every field the reconstruction reads sits at the
**same offset in rev-16 and rev-24** (the revisions differ only in total header
size and the image sub-header offsets, which we never touch), so one offset table
serves both. We keep only the handful of fields the reconstruction needs, so the
reader stays self-contained (no spec2nii runtime dependency), matching the repo's
``mapvbvd``/custom-Philips approach.

The data reader is a faithful port of Gannet's ``GELoad.m`` (the reference GE
MEGA-PRESS loader), which is essential because the Big GABA GE sites have
**heterogeneous geometry** that a naive reader gets wrong:

  =========  ====  =====  ======  ========  =====  =====
  site       rev   coils  pts     sw (Hz)   nech   layout
  =========  ====  =====  ======  ========  =====  =====
  G1         24    32     4096    5000      1      single-echo
  G4         24    8      4096    5000      2      dual-echo
  G5/G7/G8   24    8/32   2048    2000      2      dual-echo
  G6         16    8      2048    2000      2      dual-echo
  =========  ====  =====  ======  ========  =====  =====

Frame accounting (per GELoad): ``dataframes = user4/nex`` (or ``user4/2`` in NFL
mode, image-header CV24 bit 4), ``refframes = user19``. Storage is
``[2, npoints, totalframes, nreceivers]`` (receiver outermost; ``totalframes =
nrows * nechoes`` with the echoes echo-major in the frame axis). For **dual-echo**
sites the two echoes are the two edit conditions, gathered echo-interleaved so
``0::2``/``1::2`` split ON/OFF (per Osprey ``io_loadspec_GE.m``). When
``dataframes + refframes != nframes`` a ``noadd`` phase-cycle sign flip
``(-1)^(x1-1)`` is applied across gathered frames before averaging, for one echo (the
PRESS files of G7 and G8) as for two. The internal
water-reference frames give the coil weights and water-scaling reference (no
separate water file for GE). Unlike Gannet we do **not** conjugate the final FID:
our LCModel vendor bases use the non-conjugated convention (``raw_transform=
'identity'``); conjugating mirrors the spectrum about 4.68 ppm and wrecks the fit.

Field offsets are identical for rev-16 and rev-24 (the revisions differ only in
total header size and image sub-header offsets, which we never touch), so one
offset table serves both. The reader stays self-contained (no spec2nii/Gannet
runtime dependency), matching the repo's ``mapvbvd``/custom-Philips approach.
Edit conditions are in separate files (``_68`` TE68 GABA+, ``_80`` TE80).
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import numpy as np

# Validated byte offsets (little-endian), identical for rev-16 and rev-24. See module docstring.
_OFF = {
    "revision": (0, "<f4"),
    "off_data": (1468, "<i4"),   # rhr_rdb_hdr_off_data (start of FID data)
    "nechoes": (70, "<i2"),      # rhr_rh_nechoes
    "navs": (72, "<i2"),         # rhr_rh_navs (nex)
    "nframes": (74, "<i2"),      # rhr_rh_nframes
    "point_size": (82, "<i2"),   # rhr_rh_point_size (2 -> int16, 4 -> int32/EDR)
    "da_xres": (102, "<i2"),     # points per frame (complex)
    "da_yres": (104, "<i2"),     # frames per coil (incl. baseline)
    "start_rcv": (200, "<i2"),   # rhr_rh_dab[0]_start_rcv
    "stop_rcv": (202, "<i2"),    # rhr_rh_dab[0]_stop_rcv
    "user0": (216, "<f4"),       # spectral width (Hz)
    "user4": (232, "<f4"),       # nex * dataframes
    "user19": (292, "<f4"),      # number of water-reference frames
    "nframes": (74, "<i2"),      # rhr_rh_nframes
    "ps_mps_freq": (424, "<i4"),  # Larmor*1e7 (Hz)
    "off_image": (1504, "<i4"),  # rhr_rdb_hdr_off_image (start of image sub-header)
}
# image sub-header float index (1-based) of rdb_hdr_user24 (CV24, NFL-mode flag),
# per Gannet GELoad.m: 116 for rev>=20, 68 for rev-16/14.
_IMAGE_USER24 = {24: 116, 16: 68}

SUPPORTED_REVISIONS = frozenset({16, 24})


def read_ge_header(raw: np.ndarray) -> dict:
    """Parse the GE P-file header fields we need (rev-16/rev-24) from a uint8 buffer.

    Field offsets are identical for rev-16 and rev-24. Frame accounting follows
    Gannet ``GELoad.m``: ``dataframes = user4/nex`` (or ``user4/2`` in NFL mode,
    signalled by bit 4 of the image-header CV24), ``refframes = user19``.
    """
    def val(name):
        offset, dtype = _OFF[name]
        return np.frombuffer(raw[offset:offset + np.dtype(dtype).itemsize], dtype)[0]

    revision = float(val("revision"))
    if int(revision) not in SUPPORTED_REVISIONS:
        raise ValueError(
            f"GE P-file revision {revision} not supported (only rev "
            f"{sorted(SUPPORTED_REVISIONS)}); add its header offsets from spec2nii/Gannet to ge_pfile.py"
        )
    nex = int(val("navs"))
    off_image = int(val("off_image"))
    # CV24 lives in the image sub-header; read gracefully (0 if the buffer is a
    # truncated header without the image block, as in unit tests).
    cv24 = 0.0
    iu24 = _IMAGE_USER24[int(revision)]
    cv_off = off_image + (iu24 - 1) * 4
    if 0 < off_image and cv_off + 4 <= len(raw):
        cv24 = float(np.frombuffer(raw[cv_off:cv_off + 4], "<f4")[0])
    user4 = float(val("user4"))
    dataframes = user4 / 2.0 if (int(cv24) & 16) else user4 / max(nex, 1)
    header = {
        "revision": revision,
        "off_data": int(val("off_data")),
        "nechoes": int(val("nechoes")),
        "nex": nex,
        "nframes": int(val("nframes")),
        "npoints": int(val("da_xres")),
        "nrows": int(val("da_yres")),
        "point_size": int(val("point_size")),
        "ncoils": int(val("stop_rcv")) - int(val("start_rcv")) + 1,
        "spectral_width": float(val("user0")),
        "cv24": cv24,
        "dataframes": int(round(dataframes)),
        "refframes": int(round(float(val("user19")))),
        "hzpppm": float(val("ps_mps_freq")) / 1.0e7,
    }
    return header


def read_ge_pfile(path: Path) -> tuple[np.ndarray, np.ndarray, dict]:
    """Read a GE P-file (faithful port of Gannet ``GELoad.m``).

    Returns ``(metab, water, header)`` where ``metab``/``water`` are complex arrays
    of shape ``(npoints, ncoils, frames)`` matching the coil-combine helpers'
    convention. All acquisition variants in the Big GABA GE cohort are handled:
    single-echo (nechoes=1) and dual-echo (nechoes=2, where the two edit conditions
    are the two echoes), each with the correct per-branch frame counts and the
    ``noadd`` phase-cycle sign flip. Data are conjugated as in GELoad (GE storage
    convention). The metabolite frames alternate edit ON/OFF (``0::2``/``1::2``),
    per Osprey ``io_loadspec_GE.m``.
    """
    raw = np.fromfile(path, dtype=np.uint8)
    h = read_ge_header(raw)
    npts, ncoil, nrows = h["npoints"], h["ncoils"], h["nrows"]
    nechoes = max(int(h["nechoes"]), 1)
    nex, nframes = h["nex"], h["nframes"]
    dataframes, refframes = h["dataframes"], h["refframes"]
    dtype = "<i4" if h["point_size"] == 4 else "<i2"

    totalframes = nrows * nechoes
    count = 2 * npts * totalframes * ncoil
    payload = np.frombuffer(raw[h["off_data"]:], dtype=dtype, count=count).astype(np.float64)
    # MATLAB reshape([2 npoints totalframes nreceivers]) (col-major) -> numpy (nrec, frame, point, ri)
    shape = payload.reshape(ncoil, totalframes, npts, 2)
    cplx = shape[..., 0] + 1j * shape[..., 1]        # (nrec, totalframes, npoints)

    if nechoes == 1:
        noadd = 0
        if (dataframes + refframes) != nframes:
            noadd = 1
            dataframes = dataframes * nex
            refframes = nframes - dataframes
        water = cplx[:, 1:refframes + 1, :]
        metab = cplx[:, refframes + 1:totalframes, :]
        # The sign alternates here too; an average without the flip is close to zero.
        water = water * ((-1.0) ** (noadd * np.arange(water.shape[1])))[None, :, None]
        metab = metab * ((-1.0) ** (noadd * np.arange(metab.shape[1])))[None, :, None]
    else:
        if (dataframes + refframes) != nframes:
            noadd = 1
            dataframes = dataframes * nex
            refframes = nframes - dataframes
        else:
            noadd = 0
        if totalframes != (dataframes + refframes + 1) * nechoes:
            raise RuntimeError(
                f"{Path(path).name}: totalframes {totalframes} != "
                f"(dataframes {dataframes} + refframes {refframes} + 1) * nechoes {nechoes}"
            )
        nrows_pe = totalframes // nechoes
        # ndgrid gather (df outer, echo inner) with the noadd phase-cycle sign flip.
        w_idx, w_sign, m_idx, m_sign = [], [], [], []
        for x1 in range(1, refframes + 1):
            for x2 in range(1, nechoes + 1):
                w_idx.append(nrows_pe * (x2 - 1) + x1)          # 1-based within (1 + ...)
                w_sign.append((-1.0) ** (noadd * (x1 - 1)))
        for x1 in range(1, dataframes + 1):
            for x2 in range(1, nechoes + 1):
                m_idx.append(refframes + nrows_pe * (x2 - 1) + x1)
                m_sign.append((-1.0) ** (noadd * (x1 - 1)))
        w_idx = np.array(w_idx)      # already 0-based (1 + idx -> idx is 0-based frame)
        m_idx = np.array(m_idx)
        water = cplx[:, w_idx, :] * np.array(w_sign)[None, :, None]
        metab = cplx[:, m_idx, :] * np.array(m_sign)[None, :, None]

    # NB: GELoad.m applies a final conj (Gannet's downstream convention), but our
    # LCModel path expects the non-conjugated FID (real + 1i*imag) - conjugating here
    # mirrors the spectrum about the 4.68 ppm carrier (NAA 2.0 -> 7.4) and wrecks every
    # fit. So we deliberately do NOT conjugate; the vendor difference/off bases match
    # this convention (``raw_transform='identity'`` in the GE reconstruction).
    h["dataframes"], h["refframes"] = int(dataframes), int(refframes)
    # -> (npoints, ncoils, frames) for the coil-combine helpers.
    return np.transpose(metab, (2, 0, 1)), np.transpose(water, (2, 0, 1)), h


def resample_fid(fid: np.ndarray, dwell_in: float, dwell_out: float, npts_out: int) -> np.ndarray:
    """Resample an FID to a coarser spectral width by cropping its spectrum.

    Big GABA GE sites G1, G4 (MEGA-PRESS and PRESS) and G5 (PRESS) acquire at 5000 Hz /
    4096 pts, but the vendor LCModel basis is at 2000 Hz (``BADELT`` 5e-4). We crop the
    central ``dwell_in/dwell_out`` fraction of the spectrum (keeping the full metabolite
    band, which is well within +/-1000 Hz of the carrier) and inverse-FFT to the coarser
    dwell. The FID is first zero-padded/truncated to the length that gives exactly
    ``npts_out`` samples at ``dwell_out``.

    A cropped spectrum has ringing before the start of its FID, which wraps round to the
    end. The crop is therefore made at twice the length, and the second half, with the
    ringing, is dropped; the first sample, which the ringing belongs to, is kept as it was.
    Metabolite and water FIDs are resampled identically, so water-scaling ratios are preserved.
    """
    ratio = Fraction(dwell_in / dwell_out).limit_denominator(1000)
    if ratio > 1 or abs(float(ratio) * dwell_out / dwell_in - 1) > 1e-6:
        raise ValueError(f"cannot resample from {dwell_in:g} s to {dwell_out:g} s per point")
    if npts_out * ratio.denominator % ratio.numerator:
        raise ValueError(f"{npts_out} points are not a whole number of points at {dwell_in:g} s")
    length = npts_out * ratio.denominator // ratio.numerator
    padded = np.zeros(2 * length, dtype=complex)
    n = min(len(fid), length)
    padded[:n] = fid[:n]
    spec = np.fft.fftshift(np.fft.fft(padded))
    lo = length - npts_out
    resampled = np.fft.ifft(np.fft.ifftshift(spec[lo:lo + 2 * npts_out])) * float(ratio)
    out = resampled[:npts_out].copy()
    out[0] = padded[0]
    return out


def load_ge_condition(pfile: Path) -> tuple[np.ndarray, np.ndarray, dict]:
    """Load one GE P-file into metabolite + water-reference multi-coil data.

    Returns ``(metab_data, water_data, meta)`` where both arrays are
    ``(npoints, ncoils, frames)`` (baseline dropped, edit ON/OFF alternating in the
    metabolite frame dimension via GELoad's echo-interleaved gather) and ``meta``
    carries ``deltat``, ``hzpppm``, ``ncoils`` and frame counts. The frame layout,
    ``noadd`` phase cycling and conjugation are handled by :func:`read_ge_pfile`.
    """
    metab_data, water_data, header = read_ge_pfile(pfile)  # (points, coils, frames)
    meta = {
        "deltat": 1.0 / header["spectral_width"],
        "hzpppm": header["hzpppm"],
        "coils": header["ncoils"],
        "acquisitions": metab_data.shape[2],
        "refframes": water_data.shape[2],
        "nechoes": header["nechoes"],
        "sequence": "GE svs_edit",
    }
    return metab_data, water_data, meta
