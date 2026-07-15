# External Inputs

This repository keeps code, preserved LCModel controls, preserved LCModel RAW
inputs, compact aggregate CSVs, and reproducible run scripts. **Large spectra,
bases, and in-vivo datasets are not in git** - they live under `external/`
(directories or symlinks). Obtain them from the **official public sources**
below. Full `make quant` needs on the order of **~400 GB** disk (benchmark +
basis + Big GABA + fitting challenge + WAND MRS subset).

```text
external/
  benchmark/                 phantom MEGA-PRESS ground truth
  basis-dist/                LCModel + related basis bundles
  data-biggaba/              Big GABA in-vivo (MEGA-PRESS + PRESS)
  data-fitchallenge/         ISMRM 2016 fitting challenge (+ ground truth)
  data-wand/                 WAND ses-05 MEGA-PRESS MRS subset
```

`make check-inputs` / `mrs-megapress-lcmodel check-inputs` verifies the
**benchmark**, the two **Siemens MEGA-PRESS** basis files, the in-repo archive
(`archive/`: `control/`, `raw/`, `LCM_*_ALL.csv`), and reports actionable status
for Big GABA / fitting challenge / WAND. Missing optional datasets do not block
the phantom benchmark; the report tells external users where to obtain public
data and internal users which private mirror can be used.

## Quick map

| Local path | Needed for | Size (approx.) | Official source | License / cite | Optional lab mirror (internal) |
| --- | --- | --- | --- | --- | --- |
| `external/benchmark` | `quant_benchmark_megapress`, `make check-inputs` | ~13 GB | IEEE DataPort DOI [10.21227/ak1d-3s20](https://doi.org/10.21227/ak1d-3s20); [langbein.org/gabaphantoms_20190815](https://langbein.org/gabaphantoms_20190815/) | CC-BY-SA 4.0; Shermer / Jenkins / Chandler / Langbein; ISMRM 2019 | [`mrs/data-megapress-spectra`](https://qyber.black/mrs/data-megapress-spectra) |
| `external/basis-dist` | all LCModel quant (`MRS_BASIS_ROOT` -> `.../lcmodel/megapress`) | ~26 MB megapress; full tree larger | [Purdue MEGA-PRESS bases](https://www.purdue.edu/hhs/hsci/mrslab/basis_sets.html); [LCModel-provided](https://www.lcmodel.com/lcm-basis.shtml); optional [Osprey](https://github.com/schorschinho/osprey) | Purdue / LCModel-provided / Osprey MIT - see basis README | [`mrs/data-mrsnet-basis`](https://qyber.black/mrs/data-mrsnet-basis) |
| `external/data-biggaba` | `quant_biggaba_megapress`, `quant_biggaba_press` | ~105 GB | NITRC [group 1312](https://www.nitrc.org/frs/?group_id=1312), DOI [10.25790/bml0cm.78](https://dx.doi.org/10.25790/bml0cm.78) | Cite Mikkelsen 2017/2019, Povazan 2020; NIH R01 EB016089 | `git@qyber.black:mrs/data-biggaba.git` (**internal**) |
| `external/data-fitchallenge` | `quant_fitchallenge_press` | ~15 MB | U Minnesota DRUM DOI [10.13020/kw61-3j13](https://doi.org/10.13020/kw61-3j13) | CC-BY-SA-4.0; Marjanska et al. *MRM* 2022 | `git@qyber.black:mrs/data-fitchallenge.git` (**internal**) |
| `external/data-wand` | `quant_wand_megapress` | ~268 GB | GIN DOI [10.12751/g-node.5mv3bf](https://doi.gin.g-node.org/10.12751/g-node.5mv3bf/); [CUBRIC/WAND](https://gin.g-node.org/CUBRIC/WAND) | CC-BY-4.0; Koller et al. *Sci Data* 2024 | `git@qyber.black:mrs/data-wand.git` (**internal**) |

In-vivo / challenge paths are fixed as `external/data-*` in the Makefile (no
env override). Benchmark and basis roots are configurable via `.env`
(`MRS_BENCHMARK_ROOT`, `MRS_BASIS_ROOT`).

## Public package installers

The phantom benchmark and basis distribution are public Git/LFS repositories and
can be installed directly by the package:

```sh
mrs-megapress-lcmodel install-inputs --dataset benchmark --mode public
mrs-megapress-lcmodel install-inputs --dataset basis --mode public
```

Big GABA, the fitting challenge, and WAND have public upstream distribution
routes rather than public project Git mirrors. `install-inputs --mode public`
prints the correct public instructions for those datasets; arrange or symlink
them into `external/data-*` as described below.

## Lab convenience (qyber.black)

If you have access to the Cardiff/qyber MRS group, you can clone packaged mirrors
(git-LFS for binaries) instead of assembling from upstream:

```sh
mrs-megapress-lcmodel install-inputs --all-internal --mode internal
```

These mirrors are for **lab reproducibility**. They are **not** a public release
of this paper repo's data. Always cite the official DOI / upstream above.
Without qyber access, use the official fetch paths in the sections below.

---

## Phantom benchmark -> `external/benchmark`

**Official source.** GABA phantom MEGA-PRESS data (Siemens Skyra 3T):

- DOI [10.21227/ak1d-3s20](https://doi.org/10.21227/ak1d-3s20) (IEEE DataPort)
- Landing page: <https://langbein.org/gabaphantoms_20190815/>
- License: CC-BY-SA 4.0

**What this pipeline expects.** A series tree `E1`...`E16` (with lettered repeats
such as `E4a`-`E4d`) where each series has:

```text
<SERIES>/info.json              # metadata + ground-truth concentrations
<SERIES>/<DICOM_FOLDER>/...     # scanner-export .IMA (or related)
<SERIES>/RAW/<SAMPLE>/*.dat     # or flat RAW/*.dat
```

The public 2019 archive is the **citable origin**. The quant workflows here were
developed against an **expanded** tree (2024 updates to concentrations and
coverage, plus per-series `info.json`). If your download is older or incomplete,
you may only run a subset of series; regenerate metadata when needed with:

```sh
python3 -m mrs_megapress_lcmodel write-benchmark-info-json
```

**Wire-up.** Point `MRS_BENCHMARK_ROOT` at the tree (default
`external/benchmark`), or symlink:

```sh
ln -s /path/to/benchmark external/benchmark
```

**Integrity.** `make check-inputs` checks that each series with `info.json` has
its selected DICOM folder and a non-empty `RAW/` tree.

### Benchmark layout details (`info.json`)

Each series' `info.json` is the single metadata file (replacing a former separate
`concentrations.json`):

- `dicom_folder`: scanner-export DICOM/IMA/DCM/CSV folder. The metadata normally
  selects `MEGA_Combi_WS_ON` (the scanner's native WIP coil combine) when it is
  usable; series that only ship usable `MEGA_RAW_Combi_WS_ON` exports use that.
  If a selected DICOM folder contains display DICOMs without spectroscopy data,
  the preparation code falls back to the matching `MEGA_RAW_*` sample folder.
  The two export folders are equivalent for LCModel quantification (marginal
  edge to `MEGA_Combi`), so this is a convention, not a quality choice - our own
  `.dat` reconstruction is the "custom reconstruction" comparison.
- `sequence_family`: `wip_mega_raw`, `eja_mpress`, or `unknown`
- `stage1`: stage-1 Twix reconstruction profile and overrides
  (`diffnaa-combine`, `phasecor-eco`, `phasecor-eco-paired`, `water-combine`, ...);
  optional `pair_transients`
- `archive_series_id`: optional alias when archived RAW rows use a different
  prefix (for example benchmark `E6` -> archive `E6a`)
- `stage2_default`: optional winning stage-2 preprocess profile from the
  quantification grid (`none`, `dat-b0-correct`, `dat-realign-full`,
  `dat-off-reference`, `dat-pair-diff`, ...); alias for
  `quant_config.diff.scanner_dat`
- `quant_config`: per-variant (`diff`, `off`) map of per-source winners
  (`dicom`, `scanner_dat`, `archived_raw`) with `preprocess_profile`, `arm_id`,
  and optional `mae` / `run_id` provenance from `make select-quant-config`
- `concentrations`: per-sample ground-truth concentrations, keyed by sample name
  (e.g. `GABA00`, `GEL05`) -> `{metabolite: value}` using full metabolite names
  (`n-acetylaspartate`, `creatine`, `gaba`, `glutamate`, `glutamine`, and for gel
  phantoms also `myo-inositol`, `taurine`)

Scanner acquisitions under `<SERIES>/RAW/` are usually
`<SERIES>/RAW/<SAMPLE>/*.dat`; some series use a flat `RAW/*.dat` layout. In the
flat layout the i-th edit `.dat` is paired with the i-th (name-sorted) sample, so
edit files are ordered by the trailing sample number in their filename (after
stripping the Siemens `meas_MID<n>_FID<n>_` prefix), **not** by acquisition MID.
This matters when acquisition order runs opposite to sample order (e.g. E15's
`GEL00..GEL10` files were acquired as `GEL10..GEL00` by MID); pairing by sample
number keeps spectra aligned with their `concentrations`. E15's `.dat` labels are
0-indexed (`GEL00..GEL10`) to match the `concentrations` keys and the DICOM folder
names - one consistent scheme - and they are matched by sorted position, so all
three run in the same physical order.

Only series with an `info.json` file are considered for benchmark workflows.
Individual samples without matching scanner RAW are skipped during scanner-.dat
inventory and noted in the layout report.

---

## Basis sets -> `external/basis-dist`

**Official sources.**

- Purdue LCModel MEGA-PRESS vendor bases:
  <https://www.purdue.edu/hhs/hsci/mrslab/basis_sets.html>
- Official LCModel-provided PRESS/STEAM/gamma sets (zip per field):
  <https://www.lcmodel.com/lcm-basis.shtml>
- Optional Osprey MEGA `.mat` (MM bases):
  <https://github.com/schorschinho/osprey>

A packaged tree is also published as
[`data-mrsnet-basis`](https://qyber.black/mrs/data-mrsnet-basis) when that host is
reachable; otherwise assemble from the upstreams above into the layout below.

**Minimum for `make check-inputs` / phantom MEGA-PRESS**
(`MRS_BASIS_ROOT`, default `external/basis-dist/lcmodel/megapress`):

- `MEGAPRESS_edit_off_Siemens_3T.basis`
- `MEGAPRESS_difference_Siemens_3T_kasier.basis`

**Full `make quant` also needs** (same tree):

- GE / Philips / Siemens MEGA-PRESS edit-off and difference bases (Kaiser;
  govindaraju + Osprey-MM for approach comparisons)
- LCModel-provided PRESS for Big GABA PRESS:
  `lcmodel/press/3t/press_te35_3t_v3.basis` (sibling of `megapress/`, not inside
  `MRS_BASIS_ROOT` alone)

**Layout (excerpt):**

```text
basis-dist/
  lcmodel/megapress/     Purdue (+ optional Osprey-MM conversions)
  lcmodel/press/3t/      LCModel-provided PRESS (etc.)
  tools/basis_tool.py
```

**Integrity** (from the basis tree root):

```sh
python tools/basis_tool.py check
python tools/basis_tool.py provided-check   # if you keep lcmodel/press|steam|...
```

`make check-inputs` here runs `make check-basis`, which invokes that tool.

**Wire-up:**

```sh
ln -s /path/to/basis-dist external/basis-dist
# .env:
MRS_BASIS_ROOT=external/basis-dist/lcmodel/megapress
```

---

## Big GABA -> `external/data-biggaba`

**Official source.** NITRC Big GABA release:
[frs/?group_id=1312](https://www.nitrc.org/frs/?group_id=1312), DOI
[10.25790/bml0cm.78](https://dx.doi.org/10.25790/bml0cm.78). Cite Mikkelsen et
al. *NeuroImage* 2017 & 2019, Povazan et al. *Radiology* 2020, and acknowledge
NIH R01 EB016089.

**Expected layout** (site folders under vendor prefixes G/P/S):

```text
megapress/<Site>/<Sxx>/   # MEGA-PRESS (incl. water refs where present)
press/<Site>/<Sxx>/       # short-TE PRESS
demographics.csv
voxel_tissue_fractions.csv
```

Download from NITRC and arrange to match that tree (or clone an internal mirror
if you have access). If you maintain a local mirror with
`tools/check_dataset.py`, run:

```sh
python tools/check_dataset.py check    # structure + LFS OID / content lock
git lfs fsck                           # if using a git-LFS checkout
```

**Wire-up:** `ln -s /path/to/data-biggaba external/data-biggaba`  
(`BIGGABA_ROOT` defaults to that path.)

---

## ISMRM 2016 fitting challenge -> `external/data-fitchallenge`

**Official source (with ground truth).** University of Minnesota DRUM, DOI
[10.13020/kw61-3j13](https://doi.org/10.13020/kw61-3j13). The original ismrm.org
zip links are dead. Do **not** rely on
[github.com/wtclarke/mrs_fitting_challenge](https://github.com/wtclarke/mrs_fitting_challenge)
alone - it has no answer keys.

License: CC-BY-SA-4.0. Cite Marjanska et al., *Magn Reson Med* 2022;87:11-32
(doi:10.1002/mrm.28942).

**Expected layout:**

```text
press/dataset<1..28>.RAW + .H2O
basis/press3T_30ms.BASIS + per-metabolite .RAW
ground_truth/dataset<N>_answer.xlsx + concentrations.csv
cr_scaling/Cr_10mM_test_water_scaling.*
tools/check_dataset.py
dataset_manifest.json          # optional but recommended content lock
```

After unpacking from DRUM, if you have the mirror tooling:

```sh
python tools/extract_ground_truth.py   # xlsx -> ground_truth/concentrations.csv
python tools/check_dataset.py check
```

**Wire-up:** `ln -s /path/to/data-fitchallenge external/data-fitchallenge`  
(pipeline uses the challenge's own `basis/press3T_30ms.BASIS`).

---

## WAND (MRS subset) -> `external/data-wand`

**Official source.** Welsh Advanced Neuroimaging Database (CUBRIC), G-Node GIN:

- DOI [10.12751/g-node.5mv3bf](https://doi.gin.g-node.org/10.12751/g-node.5mv3bf/)
- Repo: <https://gin.g-node.org/CUBRIC/WAND> (full multimodal; git-annex)

This pipeline uses **only ses-05 3T MEGA-PRESS** (four voxels: occipital,
anterior-cingulate, sensorimotor-left, right-auditory). 7T semi-LASER and
non-MRS modalities are out of scope.

License: CC-BY-4.0. Cite Koller et al., *Scientific Data* 2024;11:1309
(doi:10.1038/s41597-024-04154-7).

**Expected layout:**

```text
data/sub-<id>/ses-05/mrs/sub-<id>_ses-05_acq-mega_voi-<region>_{svs,ref}.dat
dataset_files.json    # {path, size, md5} lock for 1224 files (~268 GB)
tools/check_dataset.py
```

**Public fetch (no git-annex client).** Start from a small seed that contains at
least `README.md`, `dataset_files.json`, and `tools/check_dataset.py` (from an
internal mirror checkout, or copy those three from a colleague), then:

```sh
python tools/check_dataset.py sync                 # resumable HTTP from GIN
python tools/check_dataset.py check --verify
# optional subset first:
python tools/check_dataset.py sync --region occipital --limit 20
```

Alternatively clone the full GIN annex repo and materialise only the ses-05 MRS
paths that appear in `dataset_files.json`.

**Wire-up:** `ln -s /path/to/data-wand external/data-wand`

---

## Alternative LCModel RAW files

Set with `MRS_ARCHIVE_RAW_ROOT`. Default: tracked `archive/raw/` in this repository
(the LCModel `.RAW` inputs referenced by archived controls' `FILRAW` lines).
Override only to supply an alternative directory of compatible `.RAW` files -
not Siemens scanner `.dat`, and not benchmark `<SERIES>/RAW/<SAMPLE>/`.

---

## Wire-up checklist

1. Clone this quant repo; create a Python env and install dependencies as in the
   main README.
2. `cp .env.example .env` and set:
   - `MRS_BENCHMARK_ROOT=external/benchmark`
   - `MRS_BASIS_ROOT=external/basis-dist/lcmodel/megapress`
3. Obtain each dataset from the **official** source above (or qyber if you have
   access). Symlink or place trees under `external/`:

   ```sh
   mkdir -p external
   ln -s /path/to/benchmark          external/benchmark
   ln -s /path/to/basis-dist         external/basis-dist
   ln -s /path/to/data-biggaba       external/data-biggaba
   ln -s /path/to/data-fitchallenge  external/data-fitchallenge
   ln -s /path/to/data-wand          external/data-wand
   ```

4. `make check-inputs` - benchmark + Siemens bases + in-repo archive.
5. Per optional dataset: `python external/data-<name>/tools/check_dataset.py check`
   (WAND: `sync` first if files are missing).
6. Run individual targets before the full suite, e.g.
   `make quant_fitchallenge_press`, then `make quant`.

Report paths as JSON:

```sh
python3 -m mrs_megapress_lcmodel check-inputs --output runs/input-status.json
```

## Dataset scope decisions

Constraint: MEGA-PRESS / PRESS sequences only (the pipeline's sequences), in-vivo or ground-truth,
> 5 subjects. **Adopted:** phantom benchmark, Big GABA (MEGA-PRESS + PRESS), ISMRM 2016 fitting
challenge, WAND - each with an `external/data-<name>/` mirror + check/sync script (the two new mirrors
are internal LFS repos on qyber.black: `mrs/data-fitchallenge`, `mrs/data-wand`). **Considered and
excluded:**

- **Stanford/PURL (SMAL)** - MEGA-PRESS but only 1 phantom + 1 subject (< 5); also NIfTI-MRS (new reader).
- **fMRS-pain, BigDrift** (NITRC) - PRESS and would reuse our readers, but NITRC is not public.
- **MRSDB** - a 2021 ISMRM prototype; backend (`mrsdb.bwh.harvard.edu`) is dead (503 / expired cert). A
  CSV/text-FID -> LCModel-RAW converter is feasible (mirrors the `.dat`/DICOM -> RAW path) if a *live*
  text-FID dataset appears.
