from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from .basis import ARCHIVE_BASIS_MAP
from .concentrations import ground_truth_for_archive_row
from .series_info import benchmark_series_for_archive_id
from .util import path_for_publish, sha256_file


def archive_inputs_available(archive_root: Path, raw_root: Path | None = None) -> bool:
    if not (archive_root / "LCM_OFF_ALL.csv").is_file():
        return False
    if not (archive_root / "LCM_DIFF_ALL.csv").is_file():
        return False
    if not (archive_root / "control").is_dir():
        return False
    return raw_root is None or raw_root.is_dir()


def csv_rows(archive_root: Path, variant: str) -> list[str]:
    path = archive_root / ("LCM_DIFF_ALL.csv" if variant == "diff" else "LCM_OFF_ALL.csv")
    rows: list[str] = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            value = row["Row"].strip()
            if variant == "off":
                value = value.removesuffix("-EDIT")
            rows.append(value)
    return rows


def control_for_row(control_root: Path, row_id: str, variant: str) -> Path:
    candidates = [control_root / f"{row_id}-DIFF.control"] if variant == "diff" else [
        control_root / f"{row_id}-EDIT-OFF.control",
        control_root / f"{row_id}-EDIT_OFF.control",
    ]
    for path in candidates:
        if path.is_file():
            return path
    raise FileNotFoundError(f"No archived {variant} control for {row_id}")


def raw_for_control(raw_root: Path, control_text: str) -> Path:
    match = re.search(r"FILRAW\s*=\s*'([^']+)'", control_text, flags=re.I)
    if not match:
        raise RuntimeError("Archived control has no FILRAW line")
    raw = raw_root / Path(match.group(1)).name
    if not raw.is_file():
        raise FileNotFoundError(f"Archived RAW missing: {raw}")
    return raw


def basis_for_control(basis_root: Path, control_text: str) -> Path:
    match = re.search(r"FILBAS\s*=\s*'([^']+)'", control_text, flags=re.I)
    if not match:
        raise RuntimeError("Archived control has no FILBAS line")
    mapped = ARCHIVE_BASIS_MAP.get(match.group(1), Path(match.group(1)).name)
    basis = basis_root / mapped
    if not basis.is_file():
        raise FileNotFoundError(f"Basis missing for archived FILBAS={match.group(1)}: {basis}")
    return basis.resolve()


def rewrite_control(text: str, raw: Path, basis: Path) -> str:
    replacements = {
        "FILRAW": str(raw.resolve()),
        "FILBAS": str(basis),
        "FILPS": "out.ps",
        "filcsv": "out.csv",
        "filtab": "out.table",
        "filpri": "out.dump",
        "filcoo": "out.coord",
    }

    def repl(match: re.Match[str]) -> str:
        name = match.group(1)
        return f"{name}='{replacements[name]}'"

    for name in replacements:
        text = re.sub(rf"({re.escape(name)})\s*=\s*'[^']+'", repl, text, flags=re.I)
    return text


def prepare_archive_jobs(
    archive_root: Path,
    raw_root: Path,
    basis_root: Path,
    output: Path,
    variant: str = "both",
    limit: int = 0,
    benchmark_root: Path | None = None,
) -> int:
    variants = ["off", "diff"] if variant == "both" else [variant]
    output.mkdir(parents=True, exist_ok=True)
    records = []
    written = 0
    for current_variant in variants:
        row_ids = csv_rows(archive_root, current_variant)
        if limit > 0:
            row_ids = row_ids[:limit]
        for row_id in row_ids:
            source_control = control_for_row(archive_root / "control", row_id, current_variant)
            original_text = source_control.read_text(errors="replace")
            raw = raw_for_control(raw_root, original_text)
            basis = basis_for_control(basis_root, original_text)
            out_dir = output / current_variant / row_id
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "control.file").write_text(rewrite_control(original_text, raw, basis))
            row_series = row_id.split("-")[0]
            benchmark_series = (
                benchmark_series_for_archive_id(benchmark_root, row_series)
                if benchmark_root is not None
                else row_series
            )
            archive_index = int(row_id.split("-")[1]) - 1 if len(row_id.split("-")) > 1 else 0
            meta = {
                "series": benchmark_series,
                "archive_series": row_series,
                "benchmark_label": row_id,
                "index": archive_index,
                "id": row_id,
                "variant": current_variant,
                "source": "archived_raw",
                "input_source": "archived_raw",
                "preprocess_profile": "archived",
                "control_profile": "archived",
                "basis": path_for_publish(basis),
                "basis_sha256": sha256_file(basis),
                "archived_control": path_for_publish(source_control),
                "archived_control_sha256": sha256_file(source_control),
                "archived_raw": path_for_publish(raw),
                "raw_sha256": sha256_file(raw),
            }
            if benchmark_root is not None:
                meta["concentrations"] = ground_truth_for_archive_row(benchmark_root, row_id)
            (out_dir / "meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
            records.append(meta)
            written += 1
    (output / "archive_repro_manifest.json").write_text(json.dumps(records, indent=2, sort_keys=True))
    return written
