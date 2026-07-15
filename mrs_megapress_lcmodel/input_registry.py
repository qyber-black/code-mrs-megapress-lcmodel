from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class InputDataset:
    dataset_id: str
    label: str
    default_path: str
    needed_for: tuple[str, ...]
    expected: tuple[str, ...]
    size: str
    public_source: str
    public_install: str
    public_git: str | None = None
    internal_git: str | None = None


INPUT_DATASETS: dict[str, InputDataset] = {
    "benchmark": InputDataset(
        dataset_id="benchmark",
        label="phantom benchmark",
        default_path="external/benchmark",
        needed_for=("quant_benchmark_megapress", "make check-inputs"),
        expected=("E1/info.json", "E1/RAW"),
        size="about 13 GB",
        public_source=(
            "Public Git/LFS repo https://qyber.black/mrs/data-megapress-spectra; "
            "citable source DOI 10.21227/ak1d-3s20 and https://langbein.org/gabaphantoms_20190815/"
        ),
        public_install="mrs-megapress-lcmodel install-inputs --dataset benchmark --mode public",
        public_git="https://qyber.black/mrs/data-megapress-spectra.git",
    ),
    "basis": InputDataset(
        dataset_id="basis",
        label="LCModel basis distribution",
        default_path="external/basis-dist",
        needed_for=("all LCModel quantification targets", "make check-inputs"),
        expected=(
            "lcmodel/megapress/MEGAPRESS_edit_off_Siemens_3T.basis",
            "lcmodel/megapress/MEGAPRESS_difference_Siemens_3T_kasier.basis",
        ),
        size="about 26 MB for MEGA-PRESS basis files; larger with full PRESS tree",
        public_source=(
            "Public Git/LFS repo https://qyber.black/mrs/data-mrsnet-basis; upstream basis sources "
            "include Purdue MEGA-PRESS and LCModel-provided PRESS basis sets"
        ),
        public_install="mrs-megapress-lcmodel install-inputs --dataset basis --mode public",
        public_git="https://qyber.black/mrs/data-mrsnet-basis.git",
    ),
    "biggaba": InputDataset(
        dataset_id="biggaba",
        label="Big GABA",
        default_path="external/data-biggaba",
        needed_for=("quant_biggaba_megapress", "quant_biggaba_press"),
        expected=("megapress", "press", "demographics.csv", "voxel_tissue_fractions.csv"),
        size="about 105 GB",
        public_source=(
            "NITRC group 1312, DOI 10.25790/bml0cm.78. Arrange the release as external/data-biggaba; "
            "cite Mikkelsen 2017/2019 and Povazan 2020."
        ),
        public_install="Manual public setup from NITRC; see docs/inputs.md#big-gaba--externaldata-biggaba",
        internal_git="git@qyber.black:mrs/data-biggaba.git",
    ),
    "fitchallenge": InputDataset(
        dataset_id="fitchallenge",
        label="ISMRM 2016 fitting challenge",
        default_path="external/data-fitchallenge",
        needed_for=("quant_fitchallenge_press",),
        expected=("press", "basis/press3T_30ms.BASIS", "ground_truth/concentrations.csv"),
        size="about 15 MB",
        public_source=(
            "University of Minnesota DRUM DOI 10.13020/kw61-3j13. Arrange as external/data-fitchallenge; "
            "the GitHub fitting-challenge mirror alone does not include answer keys."
        ),
        public_install="Manual public setup from DRUM; see docs/inputs.md#ismrm-2016-fitting-challenge--externaldata-fitchallenge",
        internal_git="git@qyber.black:mrs/data-fitchallenge.git",
    ),
    "wand": InputDataset(
        dataset_id="wand",
        label="WAND ses-05 MRS subset",
        default_path="external/data-wand",
        needed_for=("quant_wand_megapress",),
        expected=("data", "tools/check_dataset.py"),
        size="about 268 GB",
        public_source=(
            "GIN/G-Node DOI 10.12751/g-node.5mv3bf and https://gin.g-node.org/CUBRIC/WAND. "
            "Materialise the ses-05 MRS files listed in docs/inputs.md."
        ),
        public_install="Public GIN/git-annex setup; see docs/inputs.md#wand-mrs-subset--externaldata-wand",
        internal_git="git@qyber.black:mrs/data-wand.git",
    ),
}


def dataset_path(dataset: InputDataset, external_root: Path = Path("external")) -> Path:
    env_name = f"MRS_{dataset.dataset_id.upper()}_ROOT"
    if dataset.dataset_id == "biggaba":
        env_name = "BIGGABA_ROOT"
    if dataset.dataset_id == "fitchallenge":
        env_name = "FITCHALLENGE_ROOT"
    if dataset.dataset_id == "wand":
        env_name = "WAND_ROOT"
    if dataset.dataset_id == "benchmark":
        env_name = "MRS_BENCHMARK_ROOT"
    if dataset.dataset_id == "basis":
        env_name = "MRS_BASIS_DIST_ROOT"
    if os.environ.get(env_name):
        return Path(os.environ[env_name])
    if dataset.dataset_id == "basis" and os.environ.get("MRS_BASIS_ROOT"):
        basis_root = Path(os.environ["MRS_BASIS_ROOT"])
        if len(basis_root.parents) >= 2:
            return basis_root.parents[1]
    default = Path(dataset.default_path)
    if default.parts and default.parts[0] == "external":
        return external_root.joinpath(*default.parts[1:])
    return default


def dataset_exists(dataset: InputDataset, path: Path) -> tuple[str, list[str]]:
    missing = [item for item in dataset.expected if not (path / item).exists()]
    if not path.exists():
        return "MISSING", list(dataset.expected)
    if missing:
        return "PARTIAL", missing
    return "OK", []


def _git(path: Path, args: list[str], *, check: bool = False) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", "-C", str(path), *args],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=check,
    )


def git_checkout_status(path: Path, *, expected_url: str | None = None) -> dict[str, str]:
    if not (path / ".git").exists():
        return {"git": "no"}
    out: dict[str, str] = {"git": "yes"}
    remote = _git(path, ["remote", "get-url", "origin"])
    out["remote"] = remote.stdout.strip() if remote.returncode == 0 else ""
    branch = _git(path, ["branch", "--show-current"])
    out["branch"] = branch.stdout.strip() if branch.returncode == 0 else ""
    head = _git(path, ["rev-parse", "--short", "HEAD"])
    out["head"] = head.stdout.strip() if head.returncode == 0 else ""
    dirty = _git(path, ["status", "--short"])
    out["dirty"] = "yes" if dirty.stdout.strip() else "no"
    upstream = _git(path, ["rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{upstream}"])
    if upstream.returncode == 0:
        out["upstream"] = upstream.stdout.strip()
        counts = _git(path, ["rev-list", "--left-right", "--count", "HEAD...@{upstream}"])
        if counts.returncode == 0:
            ahead, behind = counts.stdout.strip().split()
            out["ahead"] = ahead
            out["behind"] = behind
            out["up_to_date"] = "yes" if ahead == "0" and behind == "0" else "no"
    else:
        out["upstream"] = ""
        out["up_to_date"] = "unknown"
    if expected_url:
        out["remote_matches_mode"] = "yes" if out.get("remote") == expected_url else "no"
    return out


def dataset_status_rows(external_root: Path = Path("external")) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for dataset in INPUT_DATASETS.values():
        path = dataset_path(dataset, external_root=external_root)
        status, missing = dataset_exists(dataset, path)
        git_info = git_checkout_status(path)
        rows.append({
            "name": dataset.dataset_id,
            "label": dataset.label,
            "status": status,
            "exists": "yes" if status == "OK" else "no",
            "requirement": "dataset",
            "kind": "dir",
            "path": str(path),
            "needed_for": ", ".join(dataset.needed_for),
            "size": dataset.size,
            "public_source": dataset.public_source,
            "public_install": dataset.public_install,
            "internal_install": (
                f"mrs-megapress-lcmodel install-inputs --dataset {dataset.dataset_id} --mode internal"
                if dataset.internal_git else ""
            ),
            "missing": ", ".join(missing),
            **{f"git_{key}": value for key, value in git_info.items()},
        })
    return rows


def _print_git_status(path: Path, *, expected_url: str | None) -> None:
    info = git_checkout_status(path, expected_url=expected_url)
    if info.get("git") != "yes":
        print(f"{path}: exists but is not a Git checkout; file presence only was checked")
        return
    print(
        f"{path}: git {info.get('branch') or '(detached)'}@{info.get('head')} "
        f"remote={info.get('remote') or '(none)'} dirty={info.get('dirty')}"
    )
    if info.get("remote_matches_mode") == "no":
        print(f"{path}: remote does not match selected mode source ({expected_url})")
    if info.get("upstream"):
        print(
            f"{path}: upstream={info['upstream']} "
            f"ahead={info.get('ahead', '?')} behind={info.get('behind', '?')} "
            f"up_to_date={info.get('up_to_date', 'unknown')}"
        )
    else:
        print(f"{path}: no upstream configured; cannot determine up-to-date status without repository policy")


def install_dataset(
    dataset: InputDataset,
    *,
    mode: str,
    external_root: Path = Path("external"),
    dry_run: bool = False,
    force: bool = False,
    lfs_pull: bool = True,
    check_only: bool = False,
    update: bool = False,
    fetch: bool = False,
) -> int:
    path = dataset_path(dataset, external_root=external_root)
    url = dataset.public_git if mode == "public" else (dataset.internal_git or dataset.public_git)
    if not url:
        print(f"{dataset.dataset_id}: no automated {mode} installer is available.")
        print(f"Public source: {dataset.public_source}")
        print(f"Setup: {dataset.public_install}")
        return 0
    if path.exists() and any(path.iterdir()):
        if fetch and (path / ".git").exists():
            if dry_run:
                print(f"(cd {path} && git fetch --prune)")
            else:
                _git(path, ["fetch", "--prune"], check=True)
        status, missing = dataset_exists(dataset, path)
        print(f"{dataset.dataset_id}: {status} at {path}")
        if missing:
            print(f"{dataset.dataset_id}: missing {', '.join(missing)}")
        _print_git_status(path, expected_url=url)
        if dry_run:
            if update:
                print(f"(cd {path} && git pull --ff-only)")
                if lfs_pull:
                    print(f"(cd {path} && git lfs pull)")
            return 0
        if update:
            _git(path, ["pull", "--ff-only"], check=True)
            if lfs_pull:
                subprocess.run(["git", "-C", str(path), "lfs", "pull"], check=False)
            status, missing = dataset_exists(dataset, path)
            print(f"{dataset.dataset_id}: after update {status}" + (f" missing {', '.join(missing)}" if missing else ""))
        if check_only or update:
            return 0
        print(f"{path} already exists; use --update to pull, or --force only after moving it aside")
        return 0
    if dry_run:
        prefix = "GIT_LFS_SKIP_SMUDGE=1 " if not lfs_pull else ""
        print(f"{prefix}git clone {url} {path}")
        if lfs_pull:
            print(f"(cd {path} && git lfs pull)")
        return 0
    if check_only:
        print(f"{dataset.dataset_id}: MISSING at {path}")
        print(f"Install: {dataset.public_install if mode == 'public' else f'mrs-megapress-lcmodel install-inputs --dataset {dataset.dataset_id} --mode internal'}")
        return 0
    if path.exists() and any(path.iterdir()) and not force:
        raise SystemExit(f"{path} already exists and is not empty; use --force to allow installing there")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and force and not any(path.iterdir()):
        pass
    elif path.exists() and force:
        raise SystemExit(f"{path} exists; move it aside before reinstalling")
    env = None
    if not lfs_pull:
        env = os.environ.copy()
        env["GIT_LFS_SKIP_SMUDGE"] = "1"
    subprocess.run(["git", "clone", url, str(path)], check=True, env=env)
    if lfs_pull:
        if shutil.which("git-lfs") or shutil.which("git"):
            subprocess.run(["git", "lfs", "pull"], cwd=path, check=False)
    return 0


def selected_datasets(dataset_ids: list[str], *, all_public: bool = False, all_internal: bool = False) -> list[InputDataset]:
    if all_public or all_internal:
        return list(INPUT_DATASETS.values())
    if not dataset_ids:
        raise SystemExit("select --dataset, --all-public, or --all-internal")
    unknown = [name for name in dataset_ids if name not in INPUT_DATASETS]
    if unknown:
        raise SystemExit(f"unknown dataset(s): {', '.join(unknown)}")
    return [INPUT_DATASETS[name] for name in dataset_ids]
