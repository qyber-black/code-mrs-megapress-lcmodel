from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any


INFO_JSON_FILENAME = "info.json"
DEFAULT_SCANNER_RAW_SCALE = 3e8
SEQUENCE_FAMILIES = ("wip_mega_raw", "eja_mpress", "unknown")
STAGE1_PROFILES = (
    "water-combine",
    "phasecor-combine",
    "rawcorrect-combine",
    "noise-whitened-svd",
    "phasecor-rawcorrect",
    "pair-aligned-average",
    "diffnaa-combine",
    "phasecor-eco",
    "phasecor-eco-paired",
)
# Backward-compatible aliases: old (sequence-jargon) stage-1 profile name -> descriptive name.
STAGE1_PROFILE_ALIASES = {
    "siemens-basic": "water-combine",
    "siemens-phasecor": "phasecor-combine",
    "siemens-rawcorrect": "rawcorrect-combine",
    "siemens-adaptive": "noise-whitened-svd",
    "siemens-full": "phasecor-rawcorrect",
    "scan-preprocessed": "pair-aligned-average",
    "lwfit-wip": "diffnaa-combine",
    "lwfit-eja": "phasecor-eco",
    "lwfit-eja-paired": "phasecor-eco-paired",
}
COIL_COMBINE_METHODS = ("water", "svd", "diff_naa", "phasecor", "hybrid", "hall")
RAW_TRANSFORMS = ("identity", "conjugate", "negate", "negate-conjugate")
RAW_SCALE_MODES = ("fixed", "sample-max")
QUANT_INPUT_SOURCES = ("dicom", "scanner_dat", "archived_raw")
QUANT_VARIANTS = ("diff", "off")


@dataclass(frozen=True)
class QuantSourceConfig:
    preprocess_profile: str
    arm_id: str
    mae: float | None = None
    run_id: str = ""
    matched_spectra: int = 0

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "preprocess_profile": self.preprocess_profile,
            "arm_id": self.arm_id,
        }
        if self.mae is not None:
            payload["mae"] = self.mae
        if self.run_id:
            payload["run_id"] = self.run_id
        if self.matched_spectra:
            payload["matched_spectra"] = self.matched_spectra
        return payload


@dataclass(frozen=True)
class QuantVariantConfig:
    dicom: QuantSourceConfig | None = None
    scanner_dat: QuantSourceConfig | None = None
    archived_raw: QuantSourceConfig | None = None

    def source(self, input_source: str) -> QuantSourceConfig | None:
        if input_source == "dicom":
            return self.dicom
        if input_source == "scanner_dat":
            return self.scanner_dat
        if input_source == "archived_raw":
            return self.archived_raw
        return None

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {}
        if self.dicom is not None:
            payload["dicom"] = self.dicom.to_dict()
        if self.scanner_dat is not None:
            payload["scanner_dat"] = self.scanner_dat.to_dict()
        if self.archived_raw is not None:
            payload["archived_raw"] = self.archived_raw.to_dict()
        return payload


@dataclass(frozen=True)
class EditCounterConfig:
    name: str
    off: int
    on: int

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "off": self.off, "on": self.on}


@dataclass(frozen=True)
class Stage1Config:
    profile: str
    twix_object_index: int
    edit_counter: EditCounterConfig
    coil_combine: str
    raw_transform: str
    raw_scale_mode: str
    raw_scale: float
    pair_transients: bool = False
    water_removal: bool = True
    reference_off: bool = True

    @property
    def reconstruction_profile(self) -> str:
        return self.profile

    def to_dict(self) -> dict[str, Any]:
        payload = {
            "profile": self.profile,
            "twix_object_index": self.twix_object_index,
            "edit_counter": self.edit_counter.to_dict(),
            "coil_combine": self.coil_combine,
            "raw_transform": self.raw_transform,
            "raw_scale_mode": self.raw_scale_mode,
            "raw_scale": self.raw_scale,
        }
        if self.pair_transients:
            payload["pair_transients"] = True
        # water_removal/reference_off default to True; only serialise when disabled
        # so existing default info.json files stay unchanged.
        if not self.water_removal:
            payload["water_removal"] = False
        if not self.reference_off:
            payload["reference_off"] = False
        return payload


@dataclass(frozen=True)
class SeriesInfo:
    series_id: str
    dicom_folder: str
    sequence_family: str
    stage1: Stage1Config
    archive_series_id: str = ""
    stage2_default: str = "none"
    quant_config: dict[str, QuantVariantConfig] | None = None
    notes: str = ""
    # Per-sample ground-truth concentrations (full metabolite names, as prepared),
    # merged into info.json so each series is described by a single file.
    concentrations: dict[str, dict[str, float]] | None = None

    @property
    def resolved_archive_series_id(self) -> str:
        return self.archive_series_id or self.series_id

    @property
    def resolved_quant_config(self) -> dict[str, QuantVariantConfig]:
        if self.quant_config:
            return self.quant_config
        if self.stage2_default and self.stage2_default != "none":
            return {
                "diff": QuantVariantConfig(
                    scanner_dat=QuantSourceConfig(
                        preprocess_profile=self.stage2_default,
                        arm_id=f"scanner-{self.stage2_default}",
                    ),
                ),
            }
        return {}

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "dicom_folder": self.dicom_folder,
            "sequence_family": self.sequence_family,
            "stage1": self.stage1.to_dict(),
        }
        if self.archive_series_id and self.archive_series_id != self.series_id:
            payload["archive_series_id"] = self.archive_series_id
        if self.quant_config:
            payload["quant_config"] = {
                variant: config.to_dict() for variant, config in self.quant_config.items()
            }
        scanner_diff = preprocess_for_source(self, "scanner_dat", "diff")
        if scanner_diff and scanner_diff != "none":
            payload["stage2_default"] = scanner_diff
        elif self.stage2_default and self.stage2_default != "none" and not self.quant_config:
            payload["stage2_default"] = self.stage2_default
        if self.notes:
            payload["notes"] = self.notes
        if self.concentrations:
            payload["concentrations"] = self.concentrations
        return payload


# Asks for the preprocessing profile recorded for each series in its ``info.json``.
AUTO_PREPROCESS = "auto"

STAGE1_PRESET_DEFAULTS: dict[str, dict[str, Any]] = {
    "water-combine": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "water",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "phasecor-combine": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "phasecor",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "rawcorrect-combine": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "water",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "noise-whitened-svd": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "svd",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "phasecor-rawcorrect": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "phasecor",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "pair-aligned-average": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "svd",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "diffnaa-combine": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Ide", "off": 1, "on": 0},
        "coil_combine": "diff_naa",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": DEFAULT_SCANNER_RAW_SCALE,
    },
    "phasecor-eco": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Eco", "off": 0, "on": 1},
        "coil_combine": "phasecor",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": float(2**24),
    },
    "phasecor-eco-paired": {
        "twix_object_index": -1,
        "edit_counter": {"name": "Eco", "off": 0, "on": 1},
        "coil_combine": "phasecor",
        "raw_transform": "conjugate",
        "raw_scale_mode": "fixed",
        "raw_scale": float(2**24),
        "pair_transients": True,
    },
}

DEFAULT_STAGE1_BY_FAMILY = {
    "wip_mega_raw": "diffnaa-combine",
    "eja_mpress": "phasecor-eco-paired",
    "unknown": "water-combine",
}


def _parse_quant_source_config(raw: object, *, path: Path, source: str) -> QuantSourceConfig:
    if not isinstance(raw, dict):
        raise SystemExit(f"{path}: quant_config source {source!r} must be an object")
    preprocess_profile = raw.get("preprocess_profile")
    arm_id = raw.get("arm_id")
    if not isinstance(preprocess_profile, str) or not preprocess_profile.strip():
        raise SystemExit(f"{path}: quant_config.{source}.preprocess_profile must be a non-empty string")
    if not isinstance(arm_id, str) or not arm_id.strip():
        raise SystemExit(f"{path}: quant_config.{source}.arm_id must be a non-empty string")
    mae_raw = raw.get("mae")
    mae = float(mae_raw) if mae_raw not in (None, "") else None
    run_id = str(raw.get("run_id", "") or "")
    matched_raw = raw.get("matched_spectra", 0)
    matched_spectra = int(matched_raw) if matched_raw not in (None, "") else 0
    return QuantSourceConfig(
        preprocess_profile=preprocess_profile.strip(),
        arm_id=arm_id.strip(),
        mae=mae,
        run_id=run_id,
        matched_spectra=matched_spectra,
    )


def _parse_quant_variant_config(raw: object, *, path: Path, variant: str) -> QuantVariantConfig:
    if not isinstance(raw, dict):
        raise SystemExit(f"{path}: quant_config.{variant} must be an object")
    sources: dict[str, QuantSourceConfig | None] = {}
    for source in QUANT_INPUT_SOURCES:
        source_raw = raw.get(source)
        sources[source] = _parse_quant_source_config(source_raw, path=path, source=source) if source_raw else None
    return QuantVariantConfig(**sources)


def _parse_quant_config(raw: object, *, path: Path) -> dict[str, QuantVariantConfig] | None:
    if raw is None:
        return None
    if not isinstance(raw, dict):
        raise SystemExit(f"{path}: quant_config must be an object")
    parsed: dict[str, QuantVariantConfig] = {}
    for variant, variant_raw in raw.items():
        if variant not in QUANT_VARIANTS:
            continue
        parsed[variant] = _parse_quant_variant_config(variant_raw, path=path, variant=variant)
    return parsed or None


def preprocess_for_source(info: SeriesInfo, input_source: str, variant: str = "diff") -> str:
    if input_source not in QUANT_INPUT_SOURCES:
        raise ValueError(f"Unknown quant input source: {input_source}")
    if input_source == "archived_raw":
        return "archived"
    variant_config = info.resolved_quant_config.get(variant)
    if variant_config is not None:
        source_config = variant_config.source(input_source)
        if source_config is not None and source_config.preprocess_profile:
            return source_config.preprocess_profile
    if input_source == "scanner_dat" and variant == "diff" and info.stage2_default not in ("", "none"):
        return info.stage2_default
    return "none"


def resolve_series_preprocess(
    info: SeriesInfo,
    input_source: str,
    requested_preprocess: str,
    *,
    variant: str = "diff",
) -> str:
    """Profile to run: the one requested, or for ``auto`` the one recorded for the series.

    The recorded profiles (``quant_config``) had the lowest error on the phantoms of the
    series themselves, so results with ``auto`` are not an independent test.
    """
    if requested_preprocess != AUTO_PREPROCESS:
        return requested_preprocess
    return preprocess_for_source(info, input_source, variant)


def merge_quant_config_into_info_dict(
    payload: dict[str, Any],
    winners: dict[str, dict[str, QuantSourceConfig]],
) -> dict[str, Any]:
    quant_config_raw = dict(payload.get("quant_config") or {})
    for variant, sources in winners.items():
        variant_payload = dict(quant_config_raw.get(variant) or {})
        for source, config in sources.items():
            variant_payload[source] = config.to_dict()
        quant_config_raw[variant] = variant_payload
    payload["quant_config"] = quant_config_raw
    scanner_diff = winners.get("diff", {}).get("scanner_dat")
    if scanner_diff is not None:
        payload["stage2_default"] = scanner_diff.preprocess_profile
    return payload


def _parse_edit_counter(raw: object, *, path: Path) -> EditCounterConfig:
    if not isinstance(raw, dict):
        raise SystemExit(f"{path}: stage1.edit_counter must be an object with name/off/on fields")
    name = raw.get("name")
    off = raw.get("off")
    on = raw.get("on")
    if not isinstance(name, str) or not name.strip():
        raise SystemExit(f"{path}: stage1.edit_counter.name must be a non-empty string")
    if not isinstance(off, int) or not isinstance(on, int):
        raise SystemExit(f"{path}: stage1.edit_counter.off and .on must be integers")
    return EditCounterConfig(name=name.strip(), off=off, on=on)


def resolve_stage1_config(profile: str, overrides: dict[str, Any] | None = None) -> Stage1Config:
    profile = STAGE1_PROFILE_ALIASES.get(profile, profile)
    if profile not in STAGE1_PRESET_DEFAULTS:
        raise ValueError(f"Unknown stage1 profile: {profile}")
    merged = dict(STAGE1_PRESET_DEFAULTS[profile])
    if overrides:
        merged.update(overrides)
    edit_raw = merged.pop("edit_counter")
    edit_counter = _parse_edit_counter(edit_raw, path=Path(profile))
    coil_combine = str(merged.get("coil_combine", "water"))
    if coil_combine not in COIL_COMBINE_METHODS:
        raise ValueError(f"Unknown coil_combine: {coil_combine}")
    raw_transform = str(merged.get("raw_transform", "conjugate"))
    if raw_transform not in RAW_TRANSFORMS:
        raise ValueError(f"Unknown raw_transform: {raw_transform}")
    raw_scale_mode = str(merged.get("raw_scale_mode", "fixed"))
    if raw_scale_mode not in RAW_SCALE_MODES:
        raise ValueError(f"Unknown raw_scale_mode: {raw_scale_mode}")
    pair_transients = bool(merged.get("pair_transients", False))
    return Stage1Config(
        profile=profile,
        twix_object_index=int(merged.get("twix_object_index", -1)),
        edit_counter=edit_counter,
        coil_combine=coil_combine,
        raw_transform=raw_transform,
        raw_scale_mode=raw_scale_mode,
        raw_scale=float(merged.get("raw_scale", DEFAULT_SCANNER_RAW_SCALE)),
        pair_transients=pair_transients,
        water_removal=bool(merged.get("water_removal", True)),
        reference_off=bool(merged.get("reference_off", True)),
    )


def _parse_info_json(raw: object, *, path: Path) -> SeriesInfo:
    if not isinstance(raw, dict):
        raise SystemExit(f"{path}: expected a JSON object")
    dicom_folder = raw.get("dicom_folder")
    if not isinstance(dicom_folder, str) or not dicom_folder.strip():
        raise SystemExit(f"{path}: missing non-empty dicom_folder field")
    sequence_family = str(raw.get("sequence_family", "unknown"))
    if sequence_family not in SEQUENCE_FAMILIES:
        raise SystemExit(
            f"{path}: sequence_family must be one of {', '.join(SEQUENCE_FAMILIES)}; got {sequence_family!r}"
        )
    stage1_raw = raw.get("stage1")
    if not isinstance(stage1_raw, dict):
        raise SystemExit(f"{path}: missing stage1 object")
    profile = stage1_raw.get("profile")
    if isinstance(profile, str):
        profile = STAGE1_PROFILE_ALIASES.get(profile, profile)
    if not isinstance(profile, str) or profile not in STAGE1_PRESET_DEFAULTS:
        raise SystemExit(
            f"{path}: stage1.profile must be one of {', '.join(STAGE1_PRESET_DEFAULTS)}; got {profile!r}"
        )
    overrides = {key: value for key, value in stage1_raw.items() if key != "profile"}
    stage1 = resolve_stage1_config(profile, overrides)
    archive_series_id = str(raw.get("archive_series_id", "") or "").strip()
    stage2_default = str(raw.get("stage2_default", "none") or "none").strip() or "none"
    quant_config = _parse_quant_config(raw.get("quant_config"), path=path)
    notes = raw.get("notes", "")
    if notes is not None and not isinstance(notes, str):
        raise SystemExit(f"{path}: notes must be a string when provided")
    concentrations = raw.get("concentrations")
    if concentrations is not None and not isinstance(concentrations, dict):
        raise SystemExit(f"{path}: concentrations must be an object mapping sample -> metabolite values")
    return SeriesInfo(
        series_id=path.parent.name,
        dicom_folder=dicom_folder.strip(),
        sequence_family=sequence_family,
        stage1=stage1,
        archive_series_id=archive_series_id,
        stage2_default=stage2_default,
        quant_config=quant_config,
        notes=notes or "",
        concentrations=concentrations or None,
    )


def load_series_info(series_path: Path, *, validate: bool = True) -> SeriesInfo:
    path = series_path / INFO_JSON_FILENAME
    if not path.is_file():
        raise SystemExit(f"{series_path.name}: missing required {INFO_JSON_FILENAME}")
    info = _parse_info_json(json.loads(path.read_text()), path=path)
    if validate:
        from .inventory import discover_dicom_folders_on_disk

        on_disk = discover_dicom_folders_on_disk(series_path)
        if info.dicom_folder not in on_disk:
            available = ", ".join(on_disk) or "none"
            raise SystemExit(
                f"{series_path.name}: {INFO_JSON_FILENAME} selects {info.dicom_folder!r} but that folder "
                f"does not exist (available: {available})"
            )
    return info


def load_series_dicom_folder(series_path: Path, *, validate: bool = True) -> str:
    return load_series_info(series_path, validate=validate).dicom_folder


def infer_sequence_family(
    *,
    series_id: str = "",
    sequence_name: str = "",
    dicom_folder: str = "",
    dat_name: str = "",
) -> str:
    if series_id.startswith("E"):
        suffix = series_id[1:]
        if suffix.isdigit() and int(suffix) >= 6:
            return "eja_mpress"
    haystack = " ".join((sequence_name, dicom_folder, dat_name)).lower()
    if "eja" in haystack or ("mpress" in haystack and "svs_edit" not in haystack):
        return "eja_mpress"
    if "svs_edit" in haystack or "mega_raw" in haystack or "combi" in haystack:
        return "wip_mega_raw"
    return "unknown"


def detect_edit_counter_from_dat(dat_path: Path) -> EditCounterConfig | None:
    try:
        from .scanner_dat import read_twix_data, select_edit_state_counter

        _, meta = read_twix_data(dat_path, require_acquisition_metadata=False, include_auxiliary=False)
        counters = meta.get("_counters")
        if not counters:
            return None
        counter_name, values = select_edit_state_counter(counters)
        unique = sorted(set(values.tolist()))
        if len(unique) != 2:
            return None
        low, high = unique
        return EditCounterConfig(name=counter_name, off=high, on=low)
    except Exception:
        return None


def default_stage1_profile(sequence_family: str) -> str:
    return DEFAULT_STAGE1_BY_FAMILY.get(sequence_family, "water-combine")


def load_archive_series_aliases(benchmark_root: Path) -> dict[str, str]:
    from .inventory import discover_benchmark_series

    aliases: dict[str, str] = {}
    if not benchmark_root.is_dir():
        return aliases
    for series_id in discover_benchmark_series(benchmark_root):
        info = load_series_info(benchmark_root / series_id, validate=False)
        archive_id = info.resolved_archive_series_id
        if archive_id != series_id:
            aliases[series_id] = archive_id
    return aliases


def load_archive_to_benchmark_aliases(benchmark_root: Path) -> dict[str, str]:
    return {
        archive_id: benchmark_id
        for benchmark_id, archive_id in load_archive_series_aliases(benchmark_root).items()
    }


def benchmark_series_for_archive_id(benchmark_root: Path, archive_series_id: str) -> str:
    return load_archive_to_benchmark_aliases(benchmark_root).get(archive_series_id, archive_series_id)


def archive_key_for_benchmark_series(
    benchmark_series: str,
    index: int,
    variant: str,
    aliases: dict[str, str] | None = None,
) -> tuple[str, int, str]:
    archive_series = (aliases or {}).get(benchmark_series, benchmark_series)
    return archive_series, index, variant


def _seed_dicom_folder(series_path: Path) -> str | None:
    legacy_path = series_path / "dicom.json"
    if legacy_path.is_file():
        raw = json.loads(legacy_path.read_text())
        if isinstance(raw, dict):
            folder = raw.get("dicom_folder")
            if isinstance(folder, str) and folder.strip():
                return folder.strip()
    from .inventory import default_dicom_folder

    return default_dicom_folder(series_path)


def write_series_info_json(
    series_path: Path,
    *,
    dicom_folder: str,
    sequence_family: str,
    stage1_profile: str | None = None,
    stage1_overrides: dict[str, object] | None = None,
    archive_series_id: str = "",
    stage2_default: str = "none",
    quant_config: dict[str, QuantVariantConfig] | None = None,
    notes: str = "",
    concentrations: dict[str, dict[str, float]] | None = None,
    overwrite: bool = False,
) -> SeriesInfo:
    path = series_path / INFO_JSON_FILENAME
    if path.is_file() and not overwrite:
        return load_series_info(series_path, validate=True)
    profile = stage1_profile or default_stage1_profile(sequence_family)
    info = SeriesInfo(
        series_id=series_path.name,
        dicom_folder=dicom_folder,
        sequence_family=sequence_family,
        stage1=resolve_stage1_config(profile, stage1_overrides),
        archive_series_id=archive_series_id,
        stage2_default=stage2_default,
        quant_config=quant_config,
        notes=notes,
        concentrations=concentrations,
    )
    path.write_text(json.dumps(info.to_dict(), indent=2) + "\n")
    return info


def write_benchmark_info_json(benchmark_root: Path, *, overwrite: bool = False) -> list[tuple[str, str, str]]:
    from .inventory import default_dicom_folder, is_megapress_dat

    written: list[tuple[str, str, str]] = []
    if not benchmark_root.is_dir():
        return written
    series_ids = sorted(
        path.name
        for path in benchmark_root.iterdir()
        if path.is_dir() and path.name.startswith("E")
    )
    for series_id in series_ids:
        series_path = benchmark_root / series_id
        info_path = series_path / INFO_JSON_FILENAME
        if info_path.is_file() and not overwrite:
            info = load_series_info(series_path, validate=False)
            written.append((series_id, info.dicom_folder, info.stage1.profile))
            continue
        dicom_folder = _seed_dicom_folder(series_path)
        if dicom_folder is None:
            continue
        dat_name = ""
        dat_path = None
        raw_root = series_path / "RAW"
        if raw_root.is_dir():
            for dat_path_candidate in sorted(raw_root.glob("*.dat")) + sorted(raw_root.glob("*/*.dat")):
                if is_megapress_dat(dat_path_candidate):
                    dat_name = dat_path_candidate.name
                    dat_path = dat_path_candidate
                    break
        sequence_family = infer_sequence_family(
            series_id=series_id,
            dicom_folder=dicom_folder,
            dat_name=dat_name,
        )
        profile = default_stage1_profile(sequence_family)
        overrides: dict[str, object] = {}
        if dat_path is not None:
            detected_counter = detect_edit_counter_from_dat(dat_path)
            if detected_counter is not None:
                overrides["edit_counter"] = detected_counter.to_dict()
        archive_series_id = "E6a" if series_id == "E6" else ""
        existing_archive = ""
        existing_stage2 = "none"
        existing_quant_config = None
        existing_concentrations = None
        if info_path.is_file():
            try:
                existing = load_series_info(series_path, validate=False)
                existing_archive = existing.archive_series_id
                existing_stage2 = existing.stage2_default
                existing_quant_config = existing.quant_config
                existing_concentrations = existing.concentrations
            except SystemExit:
                pass
        info = write_series_info_json(
            series_path,
            dicom_folder=dicom_folder,
            sequence_family=sequence_family,
            stage1_profile=profile,
            stage1_overrides=overrides or None,
            archive_series_id=existing_archive or archive_series_id,
            stage2_default=existing_stage2,
            quant_config=existing_quant_config,
            concentrations=existing_concentrations,
            overwrite=True,
        )
        written.append((series_id, info.dicom_folder, info.stage1.profile))
    return written
