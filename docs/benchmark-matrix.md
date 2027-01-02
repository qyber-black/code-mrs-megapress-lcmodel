# LCModel Benchmark Matrix

This workflow compares two different questions:

- LCModel quantification accuracy against the **known benchmark concentrations**
  in the `concentrations` of `<SERIES>/info.json`.
- Spectral reconstruction fidelity against preserved archived LCModel RAW files
  where matching archived RAW exists.

Archived RAW is the primary reference for reproducing historical spectral inputs.
It is not a scanner data source and is not part of the default benchmark-matrix
LCModel input arms.

## Two-layer output layout

| Layer | Path | Git | Contents |
| --- | --- | --- | --- |
| Execution | `runs/<RUN_ID>/` | ignored | LCModel jobs, `out.table`, manifests, raw comparisons |
| Published | `results/<RUN_ID>/` | tracked | Per-arm spectrum CSVs, MAE summary CSV, metadata |
| Discussion | `docs/results-<RUN_ID>.md` | tracked | Auto-generated interpretation from published CSVs |

`make run` builds LCModel if needed, replays the archived LCModel controls, then
runs the full scanner `.dat` preprocessing profile matrix and publishes CSVs,
ground-truth summaries, and spectrum plots.

## Input arms

All generated arms use the `megapress-archive-refined` LCModel control profile.
Archive replay uses preserved historical controls and is run separately by
`make reproduce-archive` or `make run`.

| Arm ID | Input source | Preprocessing |
| --- | --- | --- |
| `dicom-none` | Benchmark scanner-export DICOM/IMA/DCM/CSV folders | Load scanner-exported FIDs unchanged |
| `scanner-none` | Siemens `.dat` via mapvbvd | Plain transient average |

## Run the full matrix

```sh
make quant_benchmark_megapress LCMODEL=.cache/lcmodel/bin/lcmodel
```

For a fast two-arm dev check (`dicom-none` + `scanner-none` only):

```sh
make benchmark-matrix RUN_ID=quant_benchmark_megapress LCMODEL=.cache/lcmodel/bin/lcmodel
```

This prepares the scanner-export and scanner `.dat` baseline arms, runs LCModel
on every benchmark spectrum (144 x OFF + DIFF),
collects results, exports published CSVs to `results/<RUN_ID>/`, and writes
`docs/results-<RUN_ID>.md`.

### Execution layout (`runs/`)

```text
runs/<run-id>/benchmark-matrix/
  arms/<arm-id>/...
  benchmark_matrix_manifest.json
  ground-truth-comparison/
    ground_truth_comparison_summary.csv
    ground_truth_comparison_summary.md
    ground_truth_comparison_detail.csv
  archive-raw-fidelity/
    archive_raw_fidelity_summary.csv
    archive_raw_fidelity_by_series.csv
  pairwise-raw-matrix/
    pairwise_raw_summary.csv
    pairwise_raw_comparison.csv
  spectrum-difference-plots/
    plot_manifest.csv
    <pair-id>/<variant>/<series>/*.png
```

### Published layout (`results/`)

```text
results/<run-id>/
  manifest.json
  benchmark_mae_summary.csv
  reconstruction_selection_summary.csv
  archive_raw_fidelity_summary.csv
  archive_raw_fidelity_by_series.csv
  pairwise_raw_summary.csv
  pairwise_raw_comparison.csv
  variants/
    dicom-none.csv
    scanner-none.csv
```

Each `variants/<arm-id>.csv` file has one row per spectrum in wide metabolite layout:
identity columns, LCModel concentrations, `_truth` columns, per-metabolite `_nmae`,
and `spectrum_overall_nmae`.

`benchmark_mae_summary.csv` is long format with `aggregation=metabolite` (per-metabolite
MAE) or `aggregation=series` (mean spectrum error per benchmark series).

`archive_raw_fidelity_summary.csv` ranks generated arms against archive RAW where
archive RAW exists. `reconstruction_selection_summary.csv` joins concentration
MAE and archive-RAW fidelity so preprocessing choices can be judged by both
criteria instead of by LCModel concentration alone.

`pairwise_raw_summary.csv` and `pairwise_raw_comparison.csv` compare every
matched pair of benchmark-matrix RAW arms. These tables are the main consistency
diagnostic for scanner-export vs scanner `.dat`. The selection summary includes
compact reference columns against `dicom-none` and `scanner-none`; use the
pairwise CSVs for the complete matrix.

The archive-RAW fidelity tables include two spectral comparison families:

- `mean_complex_correlation` and `mean_relative_residual_after_scale` compare
  LCModel RAW FIDs directly after a best complex scalar fit.
- `mean_comparison_complex_correlation` and
  `mean_comparison_relative_residual_after_scale` are comparison-only metrics:
  both RAW FIDs are transformed to frequency space, interpolated onto the shared
  ppm-offset range at the coarser native resolution, max-magnitude normalised,
  then compared after a best complex scalar fit.

These normalised comparison-grid metrics are for judging preprocessing/reconstruction
similarity only. LCModel jobs keep their native `NUNFIL`, `DELTAT`, and `HZPPPM`.

Latest full-benchmark discussion: [results-quant_benchmark_megapress.md](results-quant_benchmark_megapress.md).

## Metrics

Errors are **max-normalised mean absolute errors** per spectrum against
`concentrations` of `info.json`, matching the phantom benchmark convention used elsewhere
in this repository. Lower is better.

LCModel input amplitudes are not independently normalised per spectrum. Scanner
RAW conversion defaults to a fixed archive-compatible scale. Optional
`SCANNER_RAW_SCALE_MODE=sample-max` applies one maximum-magnitude scale per
sample across the exported variants, preserving relative OFF/DIFF amplitude
within that sample while removing arbitrary absolute scale.

Use `docs/results-<RUN_ID>.md` for a ranked overview, `benchmark_mae_summary.csv`
for aggregate tables, and `variants/<arm-id>.csv` for per-spectrum predictions.

## Subset runs

Stage 1 (Twix reconstruction) is configured per series in `info.json`. Stage 2
(preprocessing before LCModel) is swept as benchmark arms (`scanner-<profile>`).

```sh
make benchmark-dat-profiles RUN_ID=stage2_probe \
  PREPROCESS_SUBSET=none,dat-b0-correct,dat-realign-full \
  TWIX_DICOM_SERIES="E1 E6"
```

Validate stage-1 reconstruction against scanner-export DICOM before a full matrix rerun:

```sh
make diagnose-stage1-parity RUN_ID=stage1_probe TWIX_DICOM_SERIES="E1 E6 E12a"
```

```sh
python3 -m mrs_megapress_lcmodel run-benchmark-matrix \
  --output runs/dev-matrix \
  --limit-series 1 \
  --limit-spectra 2
```

Re-publish CSVs and docs from an existing matrix run without rerunning LCModel:

```sh
make export-benchmark-matrix RUN_ID=quant_benchmark_megapress
```

This also refreshes archive-RAW fidelity summaries for the existing run.

Run the scanner `.dat` preprocessing profile matrix (reference arms + named dat profiles):

```sh
make benchmark-dat-profiles RUN_ID=benchmark_dat_profiles
```

See [scanner-preprocessing-plan.md](scanner-preprocessing-plan.md).

Or via CLI:

```sh
python3 -m mrs_megapress_lcmodel export-benchmark-results \
  --run-root runs/quant_benchmark_megapress/benchmark-matrix \
  --output results/quant_benchmark_megapress \
  --run-id quant_benchmark_megapress
python3 -m mrs_megapress_lcmodel.release.write_results_doc quant_benchmark_megapress results/quant_benchmark_megapress
```

Re-compare an existing matrix in `runs/` without publishing:

```sh
python3 -m mrs_megapress_lcmodel compare-ground-truth-matrix \
  --run-root runs/quant_benchmark_megapress/benchmark-matrix \
  --output-dir runs/quant_benchmark_megapress/benchmark-matrix/ground-truth-comparison
```

Refresh archive-RAW fidelity for an existing run without publishing:

```sh
make compare-archive-raw-matrix RUN_ID=quant_benchmark_megapress
```

Refresh the all-arm pairwise RAW matrix for an existing run:

```sh
make compare-pairwise-raw-matrix RUN_ID=quant_benchmark_megapress
```

Generate high-resolution overlay and difference plots from the pairwise matrix:

```sh
make plot-spectrum-diffs RUN_ID=quant_benchmark_megapress \
  PLOT_PAIRS="dicom-none__vs__scanner-none" \
  PLOT_LIMIT=0
```

`PLOT_LIMIT=0` plots every matched spectrum for the selected pairs. The plots
are run artifacts under `runs/<RUN_ID>/benchmark-matrix/spectrum-difference-plots/`
and are intentionally not published into `results/`.

See also [comparison-tiers.md](comparison-tiers.md) for RAW fidelity diagnostics
between arms.
