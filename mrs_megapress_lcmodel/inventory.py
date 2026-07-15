from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
import re

from .series_info import INFO_JSON_FILENAME, SeriesInfo, load_series_info
from .util import sha256_file


TWIX_ID_RE = re.compile(r"_MID(?P<mid>\d+)_FID(?P<fid>\d+)", re.IGNORECASE)

RESERVED_SERIES_DIRS = frozenset({"RAW"})
DICOM_FOLDER_PREFERENCES = ("MEGA_RAW_Combi_WS_ON", "MEGA_Combi_WS_ON")


def twix_mid_fid(path: Path) -> tuple[int, int] | None:
    match = TWIX_ID_RE.search(path.name)
    if not match:
        return None
    return int(match.group("mid")), int(match.group("fid"))


def discover_benchmark_series(benchmark_root: Path) -> list[str]:
    if not benchmark_root.is_dir():
        return []
    return sorted(
        path.name
        for path in benchmark_root.iterdir()
        if path.is_dir()
        and path.name.startswith("E")
        and (path / INFO_JSON_FILENAME).is_file()
    )


def discover_dicom_folders_on_disk(series_path: Path) -> list[str]:
    if not series_path.is_dir():
        return []
    return sorted(
        path.name
        for path in series_path.iterdir()
        if path.is_dir() and path.name not in RESERVED_SERIES_DIRS
    )


def default_dicom_folder(series_path: Path) -> str | None:
    for folder in DICOM_FOLDER_PREFERENCES:
        if (series_path / folder).is_dir():
            return folder
    return None


def load_series_dicom_folder(series_path: Path, *, validate: bool = True) -> str:
    return load_series_info(series_path, validate=validate).dicom_folder


@dataclass(frozen=True)
class BenchmarkSeriesSelection:
    ready: dict[str, SeriesInfo]
    excluded: dict[str, str]


def inspect_series_benchmark_layout(benchmark_root: Path, series_id: str) -> tuple[SeriesInfo | None, str | None]:
    series_path = benchmark_root / series_id
    try:
        info = load_series_info(series_path, validate=True)
    except SystemExit as exc:
        message = exc.code if isinstance(exc.code, str) else str(exc.args[0] if exc.args else exc)
        return None, message

    raw_root = series_path / "RAW"
    if not raw_root.is_dir():
        return None, "missing RAW/ folder with scanner .dat acquisitions"

    dicom_root = series_path / info.dicom_folder
    if not dicom_root.is_dir():
        return None, f"DICOM folder {info.dicom_folder!r} does not exist"

    dat_files = sorted(set(raw_root.glob("*.dat")) | set(raw_root.glob("*/*.dat")))
    if not any(is_megapress_dat(path) for path in dat_files):
        return None, "RAW/ contains no MEGAPRESS scanner .dat files"

    samples = sorted(path.name for path in dicom_root.iterdir() if path.is_dir())
    if not samples:
        return None, f"DICOM folder {info.dicom_folder!r} contains no sample subdirectories"

    return info, None


def series_raw_sample_coverage(
    benchmark_root: Path,
    series_id: str,
    dicom_folder: str,
) -> tuple[int, int]:
    series_path = benchmark_root / series_id
    raw_root = series_path / "RAW"
    dicom_root = series_path / dicom_folder
    raw_layout, flat_edit_files, _ = _raw_layout(raw_root)
    samples = sorted(path.name for path in dicom_root.iterdir() if path.is_dir())
    covered = sum(
        1
        for index, sample in enumerate(samples)
        if _sample_has_raw_data(
            raw_root,
            sample,
            index,
            raw_layout=raw_layout,
            flat_edit_files=flat_edit_files,
        )
    )
    return covered, len(samples)


def load_benchmark_series_config(benchmark_root: Path, *, validate: bool = True) -> BenchmarkSeriesSelection:
    ready: dict[str, SeriesInfo] = {}
    excluded: dict[str, str] = {}
    if benchmark_root.is_dir():
        series_ids = sorted(
            path.name
            for path in benchmark_root.iterdir()
            if path.is_dir() and path.name.startswith("E")
        )
    else:
        series_ids = []
    for series_id in series_ids:
        info, reason = inspect_series_benchmark_layout(benchmark_root, series_id)
        if info is not None:
            ready[series_id] = info
        elif validate and reason:
            excluded[series_id] = reason
    return BenchmarkSeriesSelection(ready=ready, excluded=excluded)


@dataclass(frozen=True)
class BenchmarkDicomSelection:
    ready: dict[str, str]
    excluded: dict[str, str]


def load_benchmark_dicom_config(benchmark_root: Path, *, validate: bool = True) -> BenchmarkDicomSelection:
    selection = load_benchmark_series_config(benchmark_root, validate=validate)
    return BenchmarkDicomSelection(
        ready={series_id: info.dicom_folder for series_id, info in selection.ready.items()},
        excluded=selection.excluded,
    )


def _dat_sample_sort_key(path: Path) -> tuple[int, str]:
    """Order flat .dat edit files by their embedded sample number, not acquisition MID.

    The Siemens filename is ``meas_MID<n>_FID<n>_<sample-id>.dat``. Sorting by raw
    filename orders by MID (acquisition time), which for some series (e.g. E15's
    ``GEL10..GEL00`` by MID) runs opposite to the sample-name order the ground-truth
    concentrations use, mis-pairing spectra with concentrations. We strip the
    MID/FID prefix and sort by the trailing integer of the remaining sample id so
    the i-th edit file lines up with the i-th (name-sorted) benchmark sample.
    Files with no sample number (e.g. a leading ``svs_mpress.dat``) sort first.
    """
    stem = re.sub(r"^meas_MID\d+_FID\d+_", "", path.stem, flags=re.IGNORECASE)
    numbers = re.findall(r"\d+", stem)
    return (int(numbers[-1]) if numbers else -1, path.name)


def _raw_layout(raw_root: Path) -> tuple[str, list[Path], list[Path]]:
    if not raw_root.is_dir():
        return "missing", [], []
    flat_dat_files = sorted(raw_root.glob("*.dat"))
    flat_edit_files = sorted(
        (path for path in flat_dat_files if is_megapress_dat(path)),
        key=_dat_sample_sort_key,
    )
    per_sample_dirs = sorted(path for path in raw_root.iterdir() if path.is_dir())
    if per_sample_dirs:
        return "per_sample", flat_dat_files, per_sample_dirs
    return "series_flat", flat_edit_files, []


def _sample_has_raw_data(
    raw_root: Path,
    sample: str,
    index: int,
    *,
    raw_layout: str,
    flat_edit_files: list[Path],
) -> bool:
    sample_raw = raw_root / sample
    if raw_layout == "per_sample":
        if not sample_raw.is_dir():
            return False
        return any(is_megapress_dat(path) for path in sample_raw.glob("*.dat"))
    return index < len(flat_edit_files)


def benchmark_sample_inventory(benchmark_root: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for series, info in load_benchmark_series_config(benchmark_root).ready.items():
        folder = benchmark_root / series / info.dicom_folder
        if not folder.is_dir():
            rows.append({"series": series, "sequence_variant": info.dicom_folder, "status": "missing_sequence"})
            continue
        samples = sorted(path for path in folder.iterdir() if path.is_dir())
        for idx, sample in enumerate(samples):
            rows.append({
                "series": series,
                "sequence_variant": info.dicom_folder,
                "sequence_family": info.sequence_family,
                "stage1_profile": info.stage1.profile,
                "index": str(idx),
                "sample": sample.name,
                "sample_path": str(sample),
                "off": str(sample / "MP_EDIT_OFF.IMA"),
                "diff": str(sample / "MP_EDIT_DIFF.IMA"),
                "on": str(sample / "MP_EDIT_ON.IMA"),
                "status": "ok",
            })
    return rows


def is_megapress_dat(path: Path) -> bool:
    name = path.name.lower()
    if "vapor_off" in name or "ws_off" in name or "adjfre" in name:
        return False
    return "svs_edit" in name or "mpress" in name or "megapress" in name


def is_water_reference_dat(path: Path) -> bool:
    name = path.name.lower()
    return (
        "ws_off" in name
        or "vapor_off" in name
        or "svs_se" in name
        or "press_ws_off" in name
        or "adjfre" in name
    )


def water_reference_for_edit(edit_path: Path, candidates: list[Path], max_fid_gap: int = 32) -> Path | None:
    if not edit_path:
        return None
    water_candidates = [candidate for candidate in candidates if candidate != edit_path and is_water_reference_dat(candidate)]
    if not water_candidates:
        return None

    edit_ids = twix_mid_fid(edit_path)
    if edit_ids is not None:
        _, edit_fid = edit_ids
        indexed: list[tuple[int, int, Path]] = []
        for candidate in water_candidates:
            candidate_ids = twix_mid_fid(candidate)
            if candidate_ids is None:
                continue
            _, candidate_fid = candidate_ids
            gap = edit_fid - candidate_fid
            if 0 <= gap <= max_fid_gap:
                indexed.append((gap, abs(candidate_fid - edit_fid), candidate))
        if indexed:
            return sorted(indexed, key=lambda item: (item[0], item[1], item[2].name))[0][2]

    edit_dir = edit_path.parent
    for pattern in ("*AdjFre*.dat", "*adjfre*.dat", "*ws_off*.dat", "*vapor_off*.dat", "*svs_se*.dat"):
        matches = sorted(edit_dir.glob(pattern))
        if matches:
            return matches[0]
    edit_index = candidates.index(edit_path) if edit_ids is None and edit_path in candidates else -1
    if edit_index > 0:
        previous = candidates[edit_index - 1]
        if is_water_reference_dat(previous):
            return previous
    return None


def scanner_dat_inventory(benchmark_root: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for series, info in load_benchmark_series_config(benchmark_root).ready.items():
        dicom_folder = info.dicom_folder
        raw_root = benchmark_root / series / "RAW"
        raw_layout, flat_edit_files, _ = _raw_layout(raw_root)
        flat_dat_files = sorted(raw_root.glob("*.dat")) if raw_root.is_dir() else []
        flat_water_files = [path for path in flat_dat_files if is_water_reference_dat(path)]
        sequence_root = benchmark_root / series / dicom_folder
        samples = sorted(path.name for path in sequence_root.iterdir() if path.is_dir()) if sequence_root.is_dir() else []
        for idx, sample in enumerate(samples):
            sample_raw = raw_root / sample
            if raw_layout == "per_sample" and sample_raw.is_dir():
                dat_files = sorted(sample_raw.glob("*.dat"))
                edit_files = [path for path in dat_files if is_megapress_dat(path)]
                water_files = [path for path in dat_files if is_water_reference_dat(path)]
                primary = edit_files[0] if edit_files else None
                water_reference = water_files[0] if water_files else water_reference_for_edit(primary, dat_files) if primary else None
                raw_dir = sample_raw
                current_raw_layout = "per_sample"
            else:
                dat_files = flat_dat_files
                primary = flat_edit_files[idx] if idx < len(flat_edit_files) else None
                water_reference = water_reference_for_edit(primary, flat_dat_files) if primary else None
                if water_reference is None and idx < len(flat_water_files):
                    water_reference = flat_water_files[idx]
                raw_dir = raw_root
                current_raw_layout = "series_flat"
            water_status = "missing"
            if water_reference and water_reference.is_file():
                water_status = "paired"
            elif primary and sample_raw.is_dir() and not list(sample_raw.glob("*.dat")):
                water_status = "missing"
            elif primary and current_raw_layout == "series_flat" and not water_reference:
                water_status = "missing_flat"
            rows.append({
                "series": series,
                "sequence_variant": dicom_folder,
                "sequence_family": info.sequence_family,
                "stage1_profile": info.stage1.profile,
                "index": str(idx),
                "sample": sample,
                "raw_dir": str(raw_dir),
                "raw_layout": current_raw_layout,
                "dat_count": str(len(dat_files)),
                "edit_dat": str(primary or ""),
                "edit_dat_sha256": sha256_file(primary) if primary else "",
                "water_reference_dat": str(water_reference or ""),
                "water_reference_sha256": sha256_file(water_reference) if water_reference else "",
                "water_reference_status": water_status,
                "status": "ok" if primary else "missing_megapress_dat",
            })
    return rows


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
