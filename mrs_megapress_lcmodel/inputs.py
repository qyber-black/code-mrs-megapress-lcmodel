from __future__ import annotations

import json
from pathlib import Path

from .basis import BASIS_FILENAMES
from .config import Paths
from .input_registry import dataset_status_rows


def _ok(path: Path, kind: str) -> bool:
    return path.is_dir() if kind == "dir" else path.is_file()


def input_status(paths: Paths, archive_root: Path = Path("archive")) -> list[dict[str, str]]:
    items: list[tuple[str, Path, str, str, str]] = [
        (
            "benchmark",
            paths.benchmark_root,
            "dir",
            "required",
            "Benchmark tree with per-series info.json (incl. concentrations), DICOM/IMA spectra, and RAW/ scanner .dat folders.",
        ),
        (
            "basis_off",
            paths.basis_root / BASIS_FILENAMES["off"],
            "file",
            "required",
            "LCModel edit-OFF BASIS file.",
        ),
        (
            "basis_diff",
            paths.basis_root / BASIS_FILENAMES["diff"],
            "file",
            "required",
            "LCModel DIFF BASIS file.",
        ),
        (
            "archive_off_csv",
            archive_root / "LCM_OFF_ALL.csv",
            "file",
            "optional",
            "Historical aggregate OFF LCModel CSV used for archived-raw replay/fidelity comparison.",
        ),
        (
            "archive_diff_csv",
            archive_root / "LCM_DIFF_ALL.csv",
            "file",
            "optional",
            "Historical aggregate DIFF LCModel CSV used for archived-raw replay/fidelity comparison.",
        ),
        (
            "archive_controls",
            archive_root / "control",
            "dir",
            "optional",
            "Preserved LCModel control files.",
        ),
        (
            "archive_raw",
            paths.archive_raw_root or archive_root / "raw",
            "dir",
            "optional",
            "LCModel RAW inputs referenced by archived controls; defaults to tracked raw/ unless MRS_ARCHIVE_RAW_ROOT overrides it.",
        ),
    ]
    rows = []
    for name, path, kind, requirement, description in items:
        exists = _ok(path, kind)
        rows.append({
            "name": name,
            "label": name,
            "requirement": requirement,
            "kind": kind,
            "exists": "yes" if exists else "no",
            "status": "OK" if exists else "MISSING",
            "path": str(path),
            "description": description,
            "needed_for": requirement,
            "public_source": "",
            "public_install": "",
            "internal_install": "",
            "missing": "",
        })
    rows.extend(dataset_status_rows())
    return rows


def write_input_status(paths: Paths, output: Path, archive_root: Path = Path("archive")) -> Path:
    rows = input_status(paths, archive_root=archive_root)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(rows, indent=2, sort_keys=True))
    return output
