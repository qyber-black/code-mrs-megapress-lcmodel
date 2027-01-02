# Results guide - what every results file is

`make quant` reproduces all five datasets. Each writes its **scratch computation** (per-subject
LCModel job dirs: `control.file`, `data.raw`, `out.table`, ...) to `runs/quant_<dataset>_<sequence>/`
(git-ignored, temporary), then **publishes the compact summaries** - the files below - to
`results/quant_<dataset>_<sequence>/` (git-tracked). The combined baseline is stitched into `docs/`.

Naming: `quant_<dataset>_<sequence>`, dataset in {benchmark, biggaba, fitchallenge, wand}, sequence in
{megapress, press}. The **primary metric** is the max-normalised concentration MAE - on raw
concentrations where the scale is common (phantom), on the scale-invariant metab/tCr ratio (or
GABA+/Cr) where each acquisition has its own scale (Big GABA, WAND, fitting challenge).

---

## `results/quant_benchmark_megapress/` - phantom benchmark (in-vitro ground truth)

MEGA-PRESS phantom, quantified across reconstruction **arms** (source x preprocess profile); the best
arm per metabolite is selected. Ground-truth accuracy vs known phantom concentrations.

| File | What it is |
| --- | --- |
| `mae_summary.md` | Human-readable headline: per-metabolite max-normalised MAE, best arm. |
| `metabolite_mae_across_series.csv` | **Primary metric.** Per (arm, variant, metabolite): pooled max-norm MAE +/- std, 95% CI, across series. |
| `metabolite_mae_by_series.csv` | Same, resolved per series. |
| `metabolite_mae_stats.csv` | Per-metabolite MAE aggregate stats. |
| `per_metabolite_across_series.csv` | Per metabolite: predicted-vs-truth Pearson r, reference-ratio (metab/Cr, metab/NAA) error. |
| `per_metabolite_metrics.csv` | Per-spectrum per-metabolite metric detail. |
| `lcmodel_quantification_long.csv` | **Per-spectrum predicted concentrations** (every arm x series x sample x metabolite). |
| `ground_truth_comparison_detail.csv` / `_summary.csv` / `_summary.md` | Predicted vs known phantom concentrations, per spectrum and summarised. |
| `selected_result_by_series.csv` / `_summary.csv` | The best-source arm chosen per series (the `quant_config` selection). |
| `raw_source_by_series.csv` / `_summary.csv` | Which reconstruction source won per series. |
| `reconstruction_selection_summary.csv` | Source-selection summary. |
| `archive_raw_fidelity_by_series.csv` / `_summary.csv` | Reconstruction fidelity vs the archived RAW. |
| `pairwise_raw_comparison.csv` / `_summary.csv` | Pairwise comparison of RAW reconstruction arms. |
| `benchmark_mae_summary.csv` | Compact MAE summary table. |
| `overview_table.csv` | One-row-per-series overview. |
| `manifest.json` / `benchmark_matrix_manifest.json` | Run provenance (inputs, arms, config). |
| `variants/*.csv` | Per-arm raw quantification tables. |
| `plots/*.png` | MAE-by-metabolite / by-series bar plots, concentration-error scatter. |

Companion docs: `docs/discussion-benchmark.md` (narrative), `docs/results-quant_benchmark_megapress.md`
+ `docs/overview-quant_benchmark_megapress.md` (auto-generated tables).

---

## `results/quant_biggaba_megapress/` and `results/quant_wand_megapress/` - edited MEGA-PRESS GABA+ (in-vivo)

Big GABA is multi-vendor/multi-site (GE/Philips/Siemens); WAND is single-site (Cardiff, Siemens),
four voxels. Both reuse the same pipeline, so the file set is identical (for WAND the reproducibility
"vendor" is the voxel region). No per-subject truth in vivo - judged by agreement with the published
Big GABA consensus (GABA+/Cr) and within-cohort reproducibility (CV).

| File | What it is |
| --- | --- |
| `biggaba_reference_match.md` / `.json` | GABA+/Cr vs the published Big GABA values (Mikkelsen 2017/2019): the single global calibration factor, the max-normalised MAE, and per-vendor calibrated GABA+/Cr, CV, QC-n, pass/fail. |
| `biggaba_reproducibility.md` / `.csv` | Per-vendor (WAND: per-region) reproducibility over QC-passing subjects: n, QC-pass, GABA+/Cr mean +/- CV, GABA+/water mean +/- CV. |
| `biggaba_metabolite_relative.csv` | Per-vendor median +/- CV of every edit-off metabolite relative to Cr and to NAA, with in-range / consistent flags. |
| `biggaba_subject_results.csv` | **Per-subject** GABA+/Cr, GABA+/water, CRLB, edit-off Cr, and the QC verdict + reason. |
| `biggaba_water_calibration.csv` | Per-vendor creatine-referenced absolute water calibration (factor, accepted tCr). |
| `approach_comparison.md` | **The variant comparison** - difference basis (kasier vs govindaraju) x MM handling (stiff-baseline / mm3co-fixedGauss / mm3co-gsoft): published-agreement MAE + per-vendor n/CV per approach, with the two bases that are reported in full in bold. |
| `govindaraju/` | The files above, except the two comparisons, for the fit with the Govindaraju difference basis. The files themselves are for the Kaiser basis. |
| `predicted_concentrations.csv` | **Per-spectrum predicted concentrations across all variants** - one row per (approach, vendor, site, subject, variant [off/diff], metabolite): concentration, %SD, ratio/Cr. Lets the approaches be compared spectrum-by-spectrum. |
| `biggaba_manifest.json` | Run provenance. |
| `lcmodel_run_summary.csv` | LCModel per-job status/diagnostics. |

Companion docs: `docs/discussion-biggaba.md`, `docs/biggaba-scope.md`, `docs/discussion-wand.md`,
`docs/best-lcmodel-baseline.md`.

---

## `results/quant_biggaba_press/` - Big GABA short-TE PRESS (in-vivo, unedited)

| File | What it is |
| --- | --- |
| `biggaba_press_report.md` | Per-vendor median +/- CV of each metabolite relative to tCr and NAA (physiological plausibility). |
| `biggaba_press_metabolite_relative.csv` | The same, machine-readable. |
| `biggaba_press_subject_results.csv` | Per-subject PRESS concentrations + QC. |
| `predicted_concentrations.csv` | Per-spectrum predicted concentrations (single `press-biggaba` approach). |
| `biggaba_manifest.json` | Run provenance. |

---

## `results/quant_fitchallenge_press/` - ISMRM 2016 fitting challenge (synthetic ground truth)

| File | What it is |
| --- | --- |
| `fitchallenge_report.md` | Per-metabolite max-normalised MAE on metab/tCr (scale-invariant) + median relative error + median CRLB; core-metabolite headline. |
| `fitchallenge_metabolite_accuracy.csv` | The same, machine-readable (metabolite, n scored, max-norm MAE, median rel err, median CRLB, tier). |
| `fitchallenge_quantification_long.csv` | **Per-spectrum predicted vs true** - one row per (dataset, metabolite): LCModel concentration, true concentration, %SD, LCModel/tCr and true/tCr ratios. |

Companion doc: `docs/discussion-fitchallenge.md`.

---

## Combined baseline (stitched across datasets)

| File | What it is |
| --- | --- |
| `docs/relative-concentration-baseline.md` | The one combined report: phantom accuracy + Big GABA agreement/consistency + PRESS + fitting-challenge accuracy + WAND reproducibility. Read-only join of the per-dataset CSVs. |
| `results/relative_concentration_baseline.csv` | The flat machine-readable join behind that doc. |
| `docs/best-lcmodel-baseline.md` | The reliable, publishable summary: best (adopted) option per dataset, why, and the concentrations it achieves - with the approach tradeoffs (basis kasier/govindaraju, MM stiff/mm3co/gsoft). |

Regenerate the combined baseline alone (no LCModel) with `make relative-baseline`; regenerate
everything with `make quant`.
