from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from .util import repo_root


@dataclass(frozen=True)
class Paths:
    results_root: Path
    benchmark_root: Path
    basis_root: Path
    archive_raw_root: Path | None


def resolve_paths(
    benchmark_root: Path | None = None,
    basis_root: Path | None = None,
    archive_raw_root: Path | None = None,
) -> Paths:
    results_root = repo_root()
    external_root = results_root / "external"
    resolved_benchmark_root = (
        benchmark_root
        or (Path(os.environ["MRS_BENCHMARK_ROOT"]) if os.environ.get("MRS_BENCHMARK_ROOT") else None)
        or external_root / "benchmark"
    )
    resolved_basis_root = (
        basis_root
        or (Path(os.environ["MRS_BASIS_ROOT"]) if os.environ.get("MRS_BASIS_ROOT") else None)
        or external_root / "basis-dist" / "lcmodel" / "megapress"
    )
    resolved_archive_raw_root = archive_raw_root
    env_archive = os.environ.get("MRS_ARCHIVE_RAW_ROOT")
    if resolved_archive_raw_root is None and env_archive:
        resolved_archive_raw_root = Path(env_archive)
    if resolved_archive_raw_root is None:
        resolved_archive_raw_root = results_root / "archive" / "raw"
    return Paths(
        results_root=results_root,
        benchmark_root=resolved_benchmark_root,
        basis_root=resolved_basis_root,
        archive_raw_root=resolved_archive_raw_root,
    )


def require_dir(path: Path, label: str) -> Path:
    if not path.is_dir():
        raise SystemExit(f"{label} directory not found: {path}")
    return path
