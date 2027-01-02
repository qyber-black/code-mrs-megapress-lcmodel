# Comparison Tiers and Ground-Truth Evaluation

This document defines LCModel input pipelines and how to compare them fairly.
**Benchmark `info.json` `concentrations` is the ground truth** for quantification accuracy.
Preserved archive RAW files are one input arm for LCModel, not a reference truth.

For a full cross-source/preprocess comparison against known concentrations, use
[benchmark-matrix.md](benchmark-matrix.md) and `make benchmark-quant-grid RUN_ID=quant_benchmark_megapress`.
Published results: [results-quant_benchmark_megapress.md](results-quant_benchmark_megapress.md).

## Three comparison tiers

### Tier 1 - Archive LCModel reference (early analysis replay)

| Field | Value |
| --- | --- |
| RAW source | Tracked `archive/raw/` LCModel `.RAW` files |
| Controls | Preserved `archive/control/` files (`archive` / `archived-control`) |
| Preprocessing | Historical (embedded in archived RAW; may include lineshape adjustment) |
| Use when | Reproducing the archived early-analysis LCModel outputs exactly |
| Do not use when | Choosing scanner-export or scanner `.dat` preprocessing for a new run |

Archived RAW is a **third historical input** for tri-source diagnostics (`make diagnose-tri-source-parity`).
It is not a byte-reproduction target for the Python Twix reconstruction path.

Command chain: `make reproduce-archive`

### Tier 2 - Scanner-export reference (DICOM/IMA/DCM/CSV)

| Field | Value |
| --- | --- |
| RAW source | Benchmark scanner-export folders, read directly from DICOM/IMA/DCM or CSV |
| Controls | `megapress-archive-refined` (supported generated profile) |
| Preprocessing | Scanner-exported FIDs unchanged, or named DICOM/export profile |
| Use when | Comparing LCModel to the scanner-processed benchmark spectra |
| Do not use when | Claiming byte-equivalence to archived early-analysis RAW |

Command chain: `make benchmark-matrix`

Provenance fields in `meta.json` and `processing_manifest.csv`:

- `dicom_folder`, `acquisition_source`
- `control_profile`, `raw_sha256`, `basis_sha256`

### Tier 3 - Scanner `.dat` reference (Twix reconstruction)

| Field | Value |
| --- | --- |
| RAW source | Siemens `.dat` via Python `mapvbvd` |
| Controls | `megapress-archive-refined` |
| Stage 1 (reconstruction) | Per-series `info.json` (`diffnaa-combine`, `phasecor-eco-paired`, ...) |
| Stage 2 (preprocessing) | Named profile arm (`none`, `dat-b0-correct`, `dat-realign-full`, ...) or `stage2_default` from the quant grid |
| Use when | Validating raw Siemens reconstruction against scanner-export spectra and benchmark concentrations |

Command chain: `make run-scanner-raw SCANNER_PREPROCESS=<profile>`

Provenance fields in `meta.json`, `processing_manifest.csv`, and `lcmodel_quantification_long.csv`:

- `stage1_profile`, `sequence_family`, `preprocess_profile`, `raw_transform`, `raw_scale`
- `coil_combine_requested`, `coil_weight_source`, `coil_combine_fallback`
- `edit_off_ide`, `edit_on_ide`, alignment/ECC diagnostics

## RAW fidelity and tri-source diagnostics

Run these **before** comparing LCModel concentrations across tiers or to other quantifiers.

### Tri-source stage-1 report (primary reconstruction diagnostic)

Compare scanner `.dat` stage-1 reconstruction against both DICOM exports and archived RAW:

```sh
make diagnose-tri-source-parity RUN_ID=<run-id> TWIX_DICOM_SERIES="E1 E6 E7 E8"
```

Outputs under `runs/<run-id>/tri-source-parity/`:

- `tri_source_parity_detail.csv` - per-sample `dat_vs_dicom`, `dat_vs_archive`, `dicom_vs_archive`
- `tri_source_parity_summary.csv` - rolled-up means per series/variant/comparison
- `README.md` - notes on archive lineshape adjustment

**Interpretation:** archived RAW may include a historical lineshape adjustment that this pipeline
does not replicate. A large `dicom_vs_archive` or `dat_vs_archive` gap on OFF with good
`dat_vs_dicom` is often archive-processing divergence, not a Twix bug. **Quantification MAE**
vs `info.json` `concentrations` is the primary config-selection criterion; archive gates are diagnostic.

For a full benchmark matrix, prefer the matrix-level archive RAW summary:

```sh
make compare-archive-raw-matrix RUN_ID=<run-id>
make export-benchmark-matrix RUN_ID=<run-id>
```

Use `results/<run-id>/archive_raw_fidelity_summary.csv` for arm-level fidelity
and `results/<run-id>/reconstruction_selection_summary.csv` for the combined
concentration/fidelity ranking. Per-series per-source winners are in
`results/<run-id>/quant_selection_by_series.csv` and `info.json` `quant_config`.

```sh
make benchmark-quant-grid RUN_ID=<run-id> BENCHMARK_SERIES="E1 E6 E7 E8"
make select-quant-config RUN_ID=<run-id> QUANT_CONFIG_APPLY=1
```

Winners are selected **independently per input source** (`dicom`, `scanner_dat`,
`archived_raw`); cross-source MAE comparison is diagnostic, not a mandate to pick one source.

### Gate 1 - RAW shape match (diagnostic, not a reproduction mandate)

```sh
make compare-series-raw-gates \
  RUN_ID=<run-id> \
  GENERATED_ROOT=runs/<run-id>/benchmark-matrix/arms/scanner-none
```

Also inspect `raw_source_by_series.csv` for per-series breakdown.

Benchmark series may map to archived row IDs via `archive_series_id` in `info.json`
(for example benchmark `E6` -> archive `E6a`).

Informational targets on matched archive rows (WIP/DIFF often pass; EJA OFF may not due to
archive lineshape processing):

| Metric | OFF target | DIFF target |
| --- | ---: | ---: |
| Complex correlation | > 0.95 | > 0.95 |
| Relative residual after scale | < 0.15 | < 0.15 |

Outputs: `raw-source-comparison/generated_raw_source_summary.csv`

For spectra with different readout grids, also inspect the comparison-normalised
columns: `mean_comparison_complex_correlation` and
`mean_comparison_relative_residual_after_scale`. These are computed after
frequency-domain interpolation onto the shared ppm-offset range at the coarser
native resolution and max-magnitude normalisation. They are not LCModel inputs;
they are only preprocessing/reconstruction diagnostics.

### Gate 2 - Edit-state assignment (scanner only)

```sh
make diagnose-scanner-edit-states RUN_ID=<run-id>
```

Confirm the states on representative samples: `Ide` 1 is off and 0 is on for the WIP sequence, `Eco` 0
is off and 1 is on for `eja_svs_mpress`. NAA is strong with editing off.

### Gate 3 - LCModel run quality

- an `out.table` for each job of `processing_manifest.csv`
- No fatal LCModel rows
- Inspect median GABA `%SD` - high OFF uncertainty indicates poor RAW/convergence

### Gate 4 - Quantification (within tier only)

Use `comparison/ground_truth_mae_summary.csv` for benchmark ground-truth errors.
Use `comparison/archived_relative_delta_summary.csv` for archive-relative comparisons.

Concentration errors are **max-normalised per spectrum** (relative phantom concentrations).
The absolute LCModel-unit table `archived_delta_summary.csv` is a scale diagnostic only.

### Gate 5 - Provenance

Every row in `lcmodel_quantification_long.csv` must be traceable via `processing_manifest.csv`
(one row per LCModel job) to preprocessing and control metadata.

## Fair cross-quantifier workflow

```text
Stage 1 - Preprocessing (documented, frozen)
  Choose tier -> apply named profile -> export LCModel .RAW + meta.json

Stage 2 - Quantification only
  LCModel (fixed control profile) and other quantifiers on the same RAW/FID
```

**Rule:** do not compare quantification across tiers unless Gate 1 passes for the
chosen reference tier.

**Quantifier handoff:** other quantifiers should consume the same documented
scanner-export or scanner `.dat` reconstructions ranked via
`reconstruction_selection_summary.csv`.

## Preprocessing profile sweep (scanner Tier 3)

Validate scanner profiles on a representative subset before full-benchmark runs:

```sh
make preprocess-sweep RUN_ID=preprocess-sweep LCMODEL=/path/to/lcmodel
```

This runs `none`, `phantom-megapress`, and `phantom-megapress-no-ecc` on series
E1, E6, and E14, compares RAW fidelity to archive, and writes a summary under
`runs/preprocess-sweep/preprocess-sweep-summary.md`.

See also [scanner-preprocessing-plan.md](scanner-preprocessing-plan.md). Latest subset sweep:
[preprocess-sweep-results.md](preprocess-sweep-results.md).
