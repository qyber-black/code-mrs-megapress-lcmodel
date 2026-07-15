from __future__ import annotations

from pathlib import Path


BASIS_FILENAMES = {
    "off": "MEGAPRESS_edit_off_Siemens_3T.basis",
    "diff": "MEGAPRESS_difference_Siemens_3T_kasier.basis",
}

ARCHIVE_BASIS_MAP = {
    ".lcmodel/basis-sets/MEGAPRESS_difference_Siemens_3T_kaiser.basis": BASIS_FILENAMES["diff"],
    ".lcmodel/basis-sets/MEGAPRESS_edit_off_Siemens_3T.basis": BASIS_FILENAMES["off"],
}


def basis_for_variant(basis_root: Path, variant: str) -> Path:
    if variant not in BASIS_FILENAMES:
        raise ValueError(f"Unknown LCModel variant: {variant}")
    path = basis_root / BASIS_FILENAMES[variant]
    if not path.is_file():
        raise SystemExit(f"LCModel {variant.upper()} basis not found: {path}")
    return path.resolve()

