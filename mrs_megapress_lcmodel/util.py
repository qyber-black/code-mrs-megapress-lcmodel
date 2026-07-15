from __future__ import annotations

import hashlib
import re
from pathlib import Path


METABOLITES = ["Cr", "GABA", "Gln", "Glu", "NAA"]
# Extra metabolites present only in the gel phantoms (E12/E13/E15) - myo-inositol,
# taurine. Quantified by the OFF basis; scored per-series where the ground truth has
# them (see normalised_abs_errors' per-series metabolite set). Titration series carry
# only the core 5, so their metrics are unchanged.
GEL_EXTRA_METABOLITES = ["mI", "Tau"]
ALL_METABOLITES = METABOLITES + GEL_EXTRA_METABOLITES


def repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def path_for_publish(path: Path | str, *, root: Path | None = None) -> str:
    """Return a portable, repo-relative path string for committed summaries.

    Absolute machine paths must not ship in tracked results/. Prefer paths under
    the repository root; otherwise map a ``basis-dist`` suffix onto the public
    ``external/basis-dist/...`` layout.
    """
    raw = Path(path).expanduser()
    try:
        resolved = raw.resolve()
    except OSError:
        resolved = raw
    base = (root or repo_root()).resolve()
    try:
        return resolved.relative_to(base).as_posix()
    except ValueError:
        pass
    text = resolved.as_posix()
    marker = "/basis-dist/"
    idx = text.find(marker)
    if idx >= 0:
        return "external/basis-dist/" + text[idx + len(marker) :]
    # Last resort: keep only a stable tail (avoid leaking /srv/... prefixes).
    parts = resolved.parts
    for name in ("runs", "archive", ".cache", "external", "results"):
        if name in parts:
            i = parts.index(name)
            return Path(*parts[i:]).as_posix()
    return resolved.name


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clean_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


def parse_float(value: str | None) -> float:
    if value is None or value.strip() == "":
        return 0.0
    return float(value)


def target_metabolite(value: str) -> str:
    if value in METABOLITES:
        return value
    if value.startswith("+") and value[1:] in METABOLITES:
        return value[1:]
    return value

