from __future__ import annotations

import json
import re
from pathlib import Path

from .inventory import benchmark_sample_inventory
from .util import METABOLITES


METABOLITE_ALIASES = {
    "creatine": "Cr",
    "gaba": "GABA",
    "glutamine": "Gln",
    "glutamate": "Glu",
    "n-acetylaspartate": "NAA",
    # Extra metabolites present in the gel phantoms (E12/E13/E15). LCModel's OFF basis
    # quantifies these; the DIFF (mega-press-3) basis does not. Exposed here so the data
    # flows; the gel series (E12/E13/E15) additionally score mI/Tau where truth exists,
    # alongside the core 5.
    "myo-inositol": "mI",
    "taurine": "Tau",
}


def _series_concentration_table(benchmark_root: Path, series: str) -> dict:
    """All per-sample concentrations for a series.

    Reads the merged ``concentrations`` object in ``info.json`` (single-file layout),
    falling back to a standalone ``concentrations.json`` for backward compatibility.
    """
    info_path = benchmark_root / series / "info.json"
    if info_path.is_file():
        raw = json.loads(info_path.read_text())
        table = raw.get("concentrations")
        if isinstance(table, dict) and table:
            return table
    legacy = benchmark_root / series / "concentrations.json"
    if legacy.is_file():
        return json.loads(legacy.read_text())
    return {}


def load_concentrations(benchmark_root: Path, series: str, sample: str) -> dict[str, float]:
    values = _series_concentration_table(benchmark_root, series).get(sample, {})
    return {METABOLITE_ALIASES[key]: float(value) for key, value in values.items() if key in METABOLITE_ALIASES}


def load_ground_truth_index(benchmark_root: Path) -> dict[tuple[str, int], dict[str, float]]:
    out: dict[tuple[str, int], dict[str, float]] = {}
    for row in benchmark_sample_inventory(benchmark_root):
        if row.get("status") != "ok":
            continue
        key = (row["series"], int(row["index"]))
        out[key] = load_concentrations(benchmark_root, row["series"], row["sample"])
    return out


def archive_row_parts(row_id: str) -> tuple[str, int] | None:
    match = re.match(r"^([^-]+)-(\d+)", row_id.strip())
    if not match:
        return None
    return match.group(1), int(match.group(2)) - 1


def ground_truth_for_archive_row(benchmark_root: Path, row_id: str) -> dict[str, float]:
    parts = archive_row_parts(row_id)
    if parts is None:
        return {}
    archive_series, index = parts
    from .series_info import load_series_info

    for row in benchmark_sample_inventory(benchmark_root):
        if row.get("status") != "ok":
            continue
        if int(row["index"]) != index:
            continue
        series = row["series"]
        info = load_series_info(benchmark_root / series, validate=False)
        if info.resolved_archive_series_id == archive_series or series == archive_series:
            return load_concentrations(benchmark_root, series, row["sample"])
    return {}


def complete_metabolite_dict(values: dict[str, float]) -> dict[str, float]:
    return {metab: float(values.get(metab, 0.0)) for metab in METABOLITES}
