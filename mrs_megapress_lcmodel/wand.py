"""WAND 3T MEGA-PRESS quantification - reuses the Big GABA Siemens pipeline.

WAND (ses-05) is GABA-edited MEGA-PRESS on a Siemens Prisma (TE 68 ms), stored as Twix
``.dat`` - byte-compatible with the Big GABA Siemens path. So the whole reconstruction +
LCModel job flow is reused; this module only discovers the BIDS layout and maps each
subject/voxel to a :class:`BigGabaSubject` (``files={"68": svs, "68_h2o": ref}``), with the
**voxel region as the "site"** so the reproducibility aggregation reports per-region CV.

Layout: ``<root>/data/sub-<id>/ses-05/mrs/sub-<id>_ses-05_acq-mega_voi-<region>_{svs,ref}.dat``.
Data is fetched/verified by ``external/data-wand/tools/check_dataset.py`` (GIN mirror).
"""
from __future__ import annotations

from pathlib import Path

from .biggaba import BigGabaSubject

WAND_REGIONS = ("occipital", "smleft", "rightauditory", "anteriorcingulate")


def discover_wand_subjects(root: Path, regions: tuple[str, ...] = WAND_REGIONS) -> list[BigGabaSubject]:
    """Enumerate WAND subject/voxel MEGA-PRESS acquisitions as Siemens BigGabaSubjects."""
    data = root / "data" if (root / "data").is_dir() else root
    if not data.is_dir():
        raise SystemExit(f"WAND data directory not found: {data}")
    subjects: list[BigGabaSubject] = []
    for sub_dir in sorted(data.glob("sub-*")):
        mrs = sub_dir / "ses-05" / "mrs"
        if not mrs.is_dir():
            continue
        sid = sub_dir.name  # sub-XXXXX
        for region in regions:
            svs = mrs / f"{sid}_ses-05_acq-mega_voi-{region}_svs.dat"
            ref = mrs / f"{sid}_ses-05_acq-mega_voi-{region}_ref.dat"
            if svs.is_file() and ref.is_file():
                subjects.append(BigGabaSubject(
                    vendor="Siemens",
                    site=region,          # region -> "site": per-region reproducibility
                    subject=sid,
                    directory=mrs,
                    files={"68": svs, "68_h2o": ref},
                ))
    return subjects
