from __future__ import annotations

from pathlib import Path


BASIS_FILENAMES = {
    "off": "MEGAPRESS_edit_off_Siemens_3T.basis",
    "diff": "MEGAPRESS_difference_Siemens_3T_kasier.basis",
}

ALTERNATE_BASIS_FILENAMES = {
    "off": (
        "MEGAPRESS_edit_off_FIDA2D_3T.basis",
    ),
    "diff": (
        "MEGAPRESS_difference_FIDA2D_3T.basis",
        "MEGAPRESS_difference_Siemens_3T_kaiser.basis",
        "MEGAPRESS_difference_Siemens_3T_govindaraju.basis",
    ),
}

ARCHIVE_BASIS_MAP = {
    ".lcmodel/basis-sets/MEGAPRESS_difference_Siemens_3T_kaiser.basis": BASIS_FILENAMES["diff"],
    ".lcmodel/basis-sets/MEGAPRESS_edit_off_Siemens_3T.basis": BASIS_FILENAMES["off"],
}


def basis_for_variant(basis_root: Path, variant: str) -> Path:
    if variant not in BASIS_FILENAMES:
        raise ValueError(f"Unknown LCModel variant: {variant}")
    candidates = [basis_root / BASIS_FILENAMES[variant]]
    candidates.extend(basis_root / name for name in ALTERNATE_BASIS_FILENAMES.get(variant, ()))
    for path in candidates:
        if path.is_file():
            return path.resolve()
    expected = ", ".join(str(path) for path in candidates)
    raise SystemExit(f"LCModel {variant.upper()} basis not found; expected one of: {expected}")
