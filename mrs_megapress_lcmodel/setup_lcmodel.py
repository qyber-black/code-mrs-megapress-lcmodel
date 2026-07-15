from __future__ import annotations

import json
import shutil
import subprocess
import urllib.request
import zipfile
from pathlib import Path

from .util import sha256_file


OFFICIAL_SOURCE_URL = "http://s-provencher.com/pub/LCModel/source.zip"


def build_lcmodel_source(source_dir: Path) -> tuple[Path, str]:
    makefiles = list(source_dir.rglob("Makefile")) + list(source_dir.rglob("makefile"))
    if makefiles:
        make_dir = makefiles[0].parent
        subprocess.run(["make"], cwd=make_dir, check=True)
        candidates = [path for path in make_dir.rglob("lcmodel") if path.is_file()]
        if not candidates:
            candidates = [path for path in source_dir.rglob("lcmodel") if path.is_file()]
        if candidates:
            return candidates[0], f"make:{make_dir.relative_to(source_dir) or Path('.')}"

    source_files = sorted(source_dir.rglob("LCModel.f"))
    if not source_files:
        raise SystemExit(f"No Makefile/makefile or LCModel.f source found under {source_dir}")
    source_file = source_files[0]
    output = source_file.parent / "lcmodel"
    compiler = shutil.which("gfortran")
    if not compiler:
        raise SystemExit("gfortran is required to build LCModel from the official source zip, but it was not found on PATH")
    subprocess.run(
        [compiler, "-O2", "-std=legacy", "-fallow-argument-mismatch", "-o", output.name, source_file.name],
        cwd=source_file.parent,
        check=True,
    )
    return output, f"gfortran:{source_file.relative_to(source_dir)}"


def setup_lcmodel(install_dir: Path, source_url: str = OFFICIAL_SOURCE_URL, source_zip: Path | None = None, force: bool = False) -> Path:
    install_dir.mkdir(parents=True, exist_ok=True)
    source_dir = install_dir / "source"
    binary = install_dir / "bin" / "lcmodel"
    if binary.is_file() and not force:
        return binary
    archive = source_zip or install_dir / "source.zip"
    if not archive.is_file():
        if source_zip is not None:
            raise SystemExit(f"LCModel source zip not found: {archive}")
        print(f"download {source_url}")
        urllib.request.urlretrieve(source_url, archive)
    if source_dir.exists() and force:
        shutil.rmtree(source_dir)
    source_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive) as zipped:
        zipped.extractall(source_dir)
    built_binary, build_method = build_lcmodel_source(source_dir)
    binary.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(built_binary, binary)
    binary.chmod(0o755)
    manifest = {
        "source_url": source_url,
        "source_zip": str(archive),
        "source_zip_sha256": sha256_file(archive),
        "build_method": build_method,
        "binary": str(binary),
        "binary_sha256": sha256_file(binary),
    }
    (install_dir / "lcmodel_build.json").write_text(json.dumps(manifest, indent=2, sort_keys=True))
    return binary
