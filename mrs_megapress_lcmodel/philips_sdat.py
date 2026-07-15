"""Philips MRS reader (.spar header + .sdat data).

The Big GABA Philips MEGA-PRESS data ship as SDAT/SPAR pairs (``*_act`` metabolite,
``*_ref`` water reference), one file per edit condition (``_68`` edit-off, ``_80``
edit-on - the same convention as the Siemens ``.dat``). Unlike the Siemens Twix
data the SDAT is already coil-combined, so no Roemer combine is needed; we still
average the transients (with the shared robust F&P registration).

The SDAT payload is stored as VAX F single-precision floats (real/imag
interleaved), which is why a naive IEEE ``float32`` read yields garbage. This
module ports the SPAR key:value parser and a vectorised VAX-F -> IEEE decoder
(equivalent to Gannet's ``freadVAXG`` / FID-A ``philipsLoad.m``).
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

_SPAR_LINE = re.compile(r"\s*([\w\[\].]+)\s*:\s*(.*)")


def read_spar(path: Path) -> dict[str, object]:
    """Parse a Philips SPAR header into a dict (numbers coerced to float)."""
    header: dict[str, object] = {}
    with path.open("r", errors="ignore") as handle:
        for line in handle:
            if line.lstrip().startswith(("!", "#")):
                continue
            match = _SPAR_LINE.match(line)
            if not match:
                continue
            key = match.group(1).strip().replace("[", "").replace("]", "")
            raw = match.group(2).strip()
            try:
                header[key] = float(raw)
            except ValueError:
                header[key] = raw
    return header


def vax_f_to_ieee(raw_u8: np.ndarray) -> np.ndarray:
    """Decode VAX F single-precision floats (as stored in SDAT) to IEEE double.

    VAX F layout per 32-bit value (two little-endian 16-bit words w0, w1):
    sign = bit 15 of w0, exponent (bias 128) = bits 14..7 of w0, and the 23-bit
    fraction = (bits 6..0 of w0) << 16 | w1, with a hidden leading bit at 0.5, so
    the significand is ``0.5 + fraction / 2**24`` in [0.5, 1.0).
    """
    b = np.frombuffer(raw_u8.tobytes(), dtype=np.uint8).reshape(-1, 4).astype(np.uint32)
    w0 = b[:, 0] | (b[:, 1] << 8)
    w1 = b[:, 2] | (b[:, 3] << 8)
    sign = ((w0 >> 15) & 1).astype(np.float64)
    expo = (w0 >> 7) & 0xFF
    frac = ((w0 & 0x7F) << 16) | w1
    signif = 0.5 + frac.astype(np.float64) / 2.0 ** 24
    return np.where(expo == 0, 0.0, (1.0 - 2.0 * sign) * signif * 2.0 ** (expo.astype(np.float64) - 128))


def read_sdat(path: Path, header: dict[str, object]) -> np.ndarray:
    """Read an SDAT file into a complex array of shape ``(rows, samples)``.

    ``rows`` is the number of stored transients (SPAR ``rows``); ``samples`` the
    points per FID (SPAR ``samples``).
    """
    samples = int(float(header["samples"]))
    rows = int(float(header["rows"]))
    values = vax_f_to_ieee(np.fromfile(path, dtype=np.uint8))
    complex_fids = values[0::2] + 1j * values[1::2]
    expected = samples * rows
    if complex_fids.size != expected:
        raise ValueError(
            f"{path.name}: expected {expected} complex points "
            f"({rows} rows x {samples} samples), got {complex_fids.size}"
        )
    return complex_fids.reshape(rows, samples)


def load_philips_condition(act_sdat: Path, act_spar: Path) -> tuple[np.ndarray, dict]:
    """Load one edit condition's transients + acquisition metadata.

    Returns ``(transients, meta)`` where ``transients`` is complex
    ``(samples, rows)`` (points-major, matching the Siemens combined-FID layout)
    and ``meta`` carries ``deltat``, ``hzpppm``, ``samples``, ``rows``, ``te``.
    """
    header = read_spar(act_spar)
    fids = read_sdat(act_sdat, header).T  # -> (samples, rows), points-major
    sample_frequency = float(header.get("sample_frequency", 0.0)) or 2000.0
    synth = float(header.get("synthesizer_frequency", 0.0))
    meta = {
        "deltat": 1.0 / sample_frequency,
        "hzpppm": synth / 1.0e6,
        "samples": int(float(header["samples"])),
        "rows": int(float(header["rows"])),
        "te": float(header.get("echo_time", 0.0)),
        "tr": float(header.get("repetition_time", 0.0)),
        "sequence": str(header.get("scan_id", header.get("examination_name", ""))),
        "acquisitions": int(float(header["rows"])),
    }
    return fids, meta
