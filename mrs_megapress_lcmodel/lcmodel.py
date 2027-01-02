from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path

from .setup_lcmodel import OFFICIAL_SOURCE_URL, setup_lcmodel
from .util import path_for_publish


DIAGNOSTIC_RE = re.compile(r"\b(FATAL|WARNING)\s+([A-Z0-9]+)\s+([0-9]+)", re.I)
DEFAULT_LCMODEL_INSTALL_DIR = Path(".cache/lcmodel")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_lcmodel_table_status(table: Path) -> dict[str, str | int]:
    if not table.is_file():
        return {}
    text = table.read_text(errors="replace")
    first_line = next((line.strip() for line in text.splitlines() if line.strip()), "")
    diagnostics = DIAGNOSTIC_RE.findall(text)
    fatal_codes = sorted({code.upper() for kind, code, _ in diagnostics if kind.upper() == "FATAL"})
    warning_codes = sorted({code.upper() for kind, code, _ in diagnostics if kind.upper() == "WARNING"})
    return {
        "lcmodel_version_line": first_line,
        "fatal_count": len(fatal_codes),
        "warning_count": len(warning_codes),
        "fatal_codes": ",".join(fatal_codes),
        "warning_codes": ",".join(warning_codes),
        "has_concentration_table": int("$$CONC" in text),
    }


def resolve_lcmodel_binary(
    binary: Path | None = None,
    *,
    install_dir: Path = DEFAULT_LCMODEL_INSTALL_DIR,
    auto_setup: bool = True,
    source_url: str = OFFICIAL_SOURCE_URL,
    source_zip: Path | None = None,
) -> Path:
    """Resolve LCModel, building it into the workspace cache when the default is missing."""
    env_binary = os.environ.get("LCMODEL")
    default_binary = DEFAULT_LCMODEL_INSTALL_DIR / "bin" / "lcmodel"
    explicit = binary is not None and str(binary) != str(default_binary)
    selected = binary if explicit else (Path(env_binary) if env_binary else install_dir / "bin" / "lcmodel")
    selected = selected.expanduser()
    if not selected.is_absolute():
        selected = selected.resolve()
    if selected.is_file():
        return selected
    if explicit or env_binary:
        raise SystemExit(
            f"LCModel binary not found: {selected}\n"
            "Unset LCMODEL / --binary to use automatic setup, or run "
            "`mrs-megapress-lcmodel setup-lcmodel --install-dir .cache/lcmodel`."
        )
    if not auto_setup:
        raise SystemExit(
            f"LCModel binary not found: {selected}\n"
            "Run `mrs-megapress-lcmodel setup-lcmodel --install-dir .cache/lcmodel`, "
            "or omit --no-auto-lcmodel."
        )
    print(f"LCModel binary not found at {selected}; installing into {install_dir}")
    try:
        return setup_lcmodel(install_dir, source_url=source_url, source_zip=source_zip)
    except SystemExit:
        raise
    except Exception as exc:
        raise SystemExit(
            "Automatic LCModel setup failed. Check network access and that `gfortran` is installed, "
            "or provide the official source zip with "
            "`mrs-megapress-lcmodel setup-lcmodel --source-zip /path/to/source.zip`."
        ) from exc


def _input_hashes(workdir: Path) -> dict[str, str]:
    """Hashes of what a fit depends on: its control file, signal and water reference."""
    names = {"control_sha256": "control.file", "raw_sha256": "data.raw", "h2o_sha256": "data.h2o"}
    return {key: sha256_file(workdir / name) for key, name in names.items() if (workdir / name).is_file()}


def _is_finished(workdir: Path, inputs: dict[str, str]) -> bool:
    """Whether a job has a table of a completed fit to the inputs it has now.

    A fit that was stopped may leave an empty or partial table, and inputs may have been
    written again since; both are fitted again.
    """
    table, record = workdir / "out.table", workdir / "lcmodel_status.json"
    if not table.is_file() or table.stat().st_size == 0 or not record.is_file():
        return False
    try:
        status = json.loads(record.read_text())
    except ValueError:
        return False
    return status.get("returncode") == 0 and all(status.get(key) == value for key, value in inputs.items())


def run_jobs(
    input_root: Path,
    binary: Path | None,
    limit: int = 0,
    force: bool = False,
    dry_run: bool = False,
    *,
    auto_setup: bool = True,
    install_dir: Path = DEFAULT_LCMODEL_INSTALL_DIR,
) -> Path:
    input_root = input_root.expanduser()
    if not input_root.is_absolute():
        input_root = input_root.resolve()
    binary = resolve_lcmodel_binary(binary, install_dir=install_dir, auto_setup=auto_setup)
    controls = sorted(input_root.rglob("control.file"))
    if limit > 0:
        controls = controls[:limit]
    if not controls:
        raise SystemExit(f"No control.file inputs found under {input_root}")
    binary_hash = sha256_file(binary)
    rows = []
    for idx, control in enumerate(controls, start=1):
        workdir = control.parent
        table = workdir / "out.table"
        inputs = _input_hashes(workdir)
        if not force and _is_finished(workdir, inputs):
            rows.append({
                "control": path_for_publish(control),
                "returncode": 0,
                "status": "skipped",
                "binary": path_for_publish(binary),
                "binary_sha256": binary_hash,
                "control_sha256": sha256_file(control),
                **parse_lcmodel_table_status(table),
            })
            continue
        print(f"[{idx}/{len(controls)}] run {control}")
        if dry_run:
            rows.append({"control": path_for_publish(control), "returncode": 0, "status": "dry-run"})
            continue
        for stale in ("out.table", "lcmodel_status.json"):
            (workdir / stale).unlink(missing_ok=True)
        start = time.time()
        with control.open("rb") as stdin, (workdir / "lcmodel.stdout").open("wb") as stdout, (workdir / "lcmodel.stderr").open("wb") as stderr:
            proc = subprocess.run([str(binary)], stdin=stdin, stdout=stdout, stderr=stderr, cwd=workdir, check=False)
        status = {
            "control": path_for_publish(control),
            "returncode": proc.returncode,
            "elapsed_seconds": time.time() - start,
            "out_table_exists": table.is_file(),
            "out_coord_exists": (workdir / "out.coord").is_file(),
            "out_ps_exists": (workdir / "out.ps").is_file(),
            "binary": path_for_publish(binary),
            "binary_sha256": binary_hash,
            **inputs,
            **parse_lcmodel_table_status(table),
        }
        (workdir / "lcmodel_status.json").write_text(json.dumps(status, indent=2, sort_keys=True))
        rows.append({**status, "status": "ok" if proc.returncode == 0 else "failed"})
    summary = input_root / "lcmodel_run_summary.csv"
    fieldnames = sorted({key for row in rows for key in row})
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    failures = [row for row in rows if row.get("status") == "failed"]
    if failures:
        raise SystemExit(f"{len(failures)} LCModel job(s) failed")
    return summary
