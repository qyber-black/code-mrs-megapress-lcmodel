from __future__ import annotations

import csv
import json
import re
from pathlib import Path


FLOAT_RE = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:E[+-]?\d+)?"
CONC_RE = re.compile(rf"^\s*({FLOAT_RE})\s+([0-9]+)%\s+({FLOAT_RE})\s*([A-Za-z+-].*?)\s*$", re.I)

PROVENANCE_FIELDS = [
    "input_source",
    "reconstruction_profile",
    "reconstruction_raw_data_correct",
    "reconstruction_phasecor_available",
    "reconstruction_noise_available",
    "reconstruction_pointwise_coil_combine",
    "scan_pair_counter",
    "scan_complete_pairs",
    "scan_pairing_fallback",
    "scan_transient_alignment",
    "scan_pair_preserved",
    "scan_rejected_pairs",
    "scan_off_shift_median_hz",
    "scan_on_shift_median_hz",
    "scan_off_residual_median",
    "scan_on_residual_median",
    "preprocess_profile",
    "preprocess_effective_profile",
    "preprocess_sequence_variant",
    "preprocess_ecc_applied",
    "preprocess_off_rejected",
    "preprocess_on_rejected",
    "preprocess_pair_preserved",
    "preprocess_final_on_to_off_shift_hz",
    "preprocess_final_on_to_off_phase_deg",
    "preprocess_final_on_to_off_residual",
    "preprocess_common_phase_deg",
    "preprocess_off_shift_median_hz",
    "preprocess_on_shift_median_hz",
    "preprocess_off_shift_mad_hz",
    "preprocess_on_shift_mad_hz",
    "preprocess_off_phase_median_deg",
    "preprocess_on_phase_median_deg",
    "preprocess_off_residual_median",
    "preprocess_on_residual_median",
    "preprocess_b0_correct_applied",
    "preprocess_off_only_align",
    "preprocess_coil_combine_mode",
    "raw_transform",
    "raw_scale",
    "raw_scale_mode",
    "raw_scale_effective",
    "raw_scale_reference_max_magnitude",
    "coil_combine",
    "coil_combine_requested",
    "coil_weight_source",
    "coil_combine_fallback",
    "water_reference_sha256",
    "water_reference_sequence",
    "water_reference_usable_for_ecc",
    "edit_nonfinite_values_replaced",
    "water_nonfinite_values_replaced",
    "edit_off_ide",
    "edit_on_ide",
    "edit_state_counter",
    "dicom_folder",
    "difference_precomputed",
    "available_acquisitions",
    "raw_sha256",
    "control_sha256",
    "basis_sha256",
]

MANIFEST_FIELDS = [
    "job_dir",
    "table",
    "series",
    "benchmark_label",
    "sequence_variant",
    "index",
    "id",
    "sample",
    "source",
    "variant",
    "acquisition_source",
    "basis",
    "control_profile",
    "nunfil",
    "deltat",
    "hzpppm",
    "edit_dat",
    "water_reference_dat",
    *PROVENANCE_FIELDS,
]


def parse_table(path: Path) -> list[dict[str, str | float | int]]:
    rows = []
    in_conc = False
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("$$CONC"):
            in_conc = True
            continue
        if line.startswith("$$") and in_conc:
            break
        if not in_conc or "Conc." in line or not line.strip():
            continue
        match = CONC_RE.match(line)
        if not match:
            continue
        conc, sd_percent, ratio_cr, metabolite = match.groups()
        rows.append({
            "metabolite": metabolite.strip(),
            "lcmodel_concentration": float(conc),
            "sd_percent": int(sd_percent),
            "ratio_cr": float(ratio_cr),
        })
    return rows


def _format_provenance_value(value: object) -> str | int | float:
    if value is None:
        return ""
    if isinstance(value, bool):
        return int(value)
    if isinstance(value, list):
        return ",".join(str(item) for item in value)
    if isinstance(value, (int, float, str)):
        return value
    return str(value)


def provenance_from_meta(meta: dict) -> dict[str, str | int | float]:
    out: dict[str, str | int | float] = {}
    for field in PROVENANCE_FIELDS:
        if field in meta:
            out[field] = _format_provenance_value(meta[field])
    return out


def manifest_row_from_meta(meta: dict, job_dir: Path, table: Path | None = None) -> dict[str, str | int | float]:
    row: dict[str, str | int | float] = {
        "job_dir": str(job_dir),
        "table": str(table) if table is not None else "",
        "series": meta.get("series", ""),
        "benchmark_label": meta.get("benchmark_label", ""),
        "sequence_variant": meta.get("sequence_variant", ""),
        "index": meta.get("index", ""),
        "id": meta.get("id", ""),
        "sample": meta.get("sample", ""),
        "source": meta.get("source", ""),
        "variant": meta.get("variant", ""),
        "acquisition_source": meta.get("acquisition_source", ""),
        "basis": meta.get("basis", ""),
        "control_profile": meta.get("control_profile", ""),
        "nunfil": meta.get("nunfil", ""),
        "deltat": meta.get("deltat", ""),
        "hzpppm": meta.get("hzpppm", ""),
        "edit_dat": meta.get("edit_dat", ""),
        "water_reference_dat": meta.get("water_reference_dat", ""),
    }
    row.update(provenance_from_meta(meta))
    return row


def write_processing_manifest(input_root: Path, manifest_rows: list[dict[str, str | int | float]]) -> Path:
    output = input_root / "processing_manifest.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(manifest_rows)
    return output


def collect_tables(input_root: Path, output: Path | None = None) -> Path:
    if output is None:
        output = input_root / "lcmodel_quantification_long.csv"
    records = []
    manifest_rows: list[dict[str, str | int | float]] = []
    seen_jobs: set[str] = set()
    for table in sorted(input_root.rglob("out.table")):
        meta_path = table.parent / "meta.json"
        meta = json.loads(meta_path.read_text()) if meta_path.is_file() else {}
        job_key = str(table.parent)
        if job_key not in seen_jobs:
            seen_jobs.add(job_key)
            manifest_rows.append(manifest_row_from_meta(meta, table.parent, table))
        truth = meta.get("concentrations", {})
        provenance = provenance_from_meta(meta)
        for row in parse_table(table):
            metabolite = str(row["metabolite"])
            base_metabolite = metabolite.replace("+", "_plus_")
            records.append({
                "table": str(table),
                "series": meta.get("series", ""),
                "benchmark_label": meta.get("benchmark_label", ""),
                "sequence_variant": meta.get("sequence_variant", ""),
                "index": meta.get("index", ""),
                "id": meta.get("id", ""),
                "source": meta.get("source", ""),
                "variant": meta.get("variant", ""),
                "acquisition_source": meta.get("acquisition_source", ""),
                "basis": meta.get("basis", ""),
                "control_profile": meta.get("control_profile", ""),
                "metabolite": metabolite,
                "ground_truth": truth.get(metabolite, ""),
                "ground_truth_base_metabolite": truth.get(base_metabolite, ""),
                **provenance,
                **row,
            })
    fieldnames = [
        "series",
        "benchmark_label",
        "sequence_variant",
        "index",
        "id",
        "source",
        "variant",
        "acquisition_source",
        "metabolite",
        "lcmodel_concentration",
        "sd_percent",
        "ratio_cr",
        "ground_truth",
        "ground_truth_base_metabolite",
        "basis",
        "control_profile",
        *PROVENANCE_FIELDS,
        "table",
    ]
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    write_processing_manifest(input_root, manifest_rows)
    return output
