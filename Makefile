-include .env
MRS_BENCHMARK_ROOT ?= external/benchmark
MRS_BASIS_ROOT ?= external/basis-dist/lcmodel/megapress
BIGGABA_ROOT ?= external/data-biggaba
FITCHALLENGE_ROOT ?= external/data-fitchallenge
WAND_ROOT ?= external/data-wand
MPLCONFIGDIR ?= $(abspath .cache/matplotlib)
export MRS_BENCHMARK_ROOT
export MRS_BASIS_ROOT
export MRS_ARCHIVE_RAW_ROOT
export BIGGABA_ROOT
export FITCHALLENGE_ROOT
export WAND_ROOT
export MPLCONFIGDIR

PYTHON ?= $(shell if [ -x venv/bin/python ]; then echo venv/bin/python; elif [ -x .venv/bin/python ]; then echo .venv/bin/python; else echo python3; fi)
FIDA_PYTHON ?= $(shell if [ -x ../code-mrsnet/venv/bin/python ]; then echo ../code-mrsnet/venv/bin/python; else echo $(PYTHON); fi)
RUN_ID ?= $(shell date -u +%Y%m%dT%H%M%SZ)
RUN_DIR ?= runs/$(RUN_ID)
RESULT_DIR ?= results/$(RUN_ID)
BENCHMARK_MATRIX_ROOT ?= $(RUN_DIR)/benchmark-dat-profiles
JOBS ?= 1
LCMODEL ?= $(abspath .cache/lcmodel/bin/lcmodel)
GENERATED_ROOT ?= $(RUN_DIR)/scanner-raw
SCANNER_PREPROCESS ?= none
SCANNER_RECONSTRUCTION_PROFILE ?= siemens-basic
SCANNER_RAW_TRANSFORM ?= conjugate
SCANNER_RAW_SCALE ?= 3e8
SCANNER_RAW_SCALE_MODE ?= fixed
SCANNER_EDIT_OFF_IDE ?= 1
SCANNER_EDIT_ON_IDE ?= 0
TWIX_DICOM_SERIES ?= E6 E14
TWIX_DICOM_LIMIT ?= 4
TWIX_DICOM_PREPROCESS_PROFILES ?= none
TWIX_DICOM_RECONSTRUCTION_PROFILES ?= siemens-basic siemens-phasecor siemens-adaptive scan-preprocessed
PLOT_LIMIT ?= 0
PLOT_DPI ?= 220
PLOT_PAIRS ?= dicom-none__vs__scanner-none dicom-none__vs__scanner-dat-b0-correct dicom-none__vs__scanner-dat-off-only-align dicom-none__vs__scanner-dat-water-svd-hybrid dicom-none__vs__scanner-dat-combi-ws dicom-none__vs__scanner-dat-megapress-cleanup dicom-none__vs__scanner-dat-osprey-full
PREPROCESS_SUBSET ?=
SCANNER_PREPROCESS_SUBSET ?=
DICOM_PREPROCESS_SUBSET ?=
BENCHMARK_SERIES ?=
STAGE1_QUANT_PREPROCESS ?= dat-b0-correct
STAGE1_QUANT_APPLY ?=
DECODER_EXPORT ?= ../../data/decoder-spectra/yae_fixed2_benchmark/yae_fixed2_benchmark_decoder_export.npz
DECODER_METADATA ?= ../../data/decoder-spectra/yae_fixed2_benchmark/yae_fixed2_benchmark_decoder_export.json
FIDA_LCMODEL_BASIS_ROOT ?= ../../data/fida-lcmodel-basis/linewidth_2.00

.PHONY: help run setup-lcmodel check-inputs check-basis inventory inventory-scanner inspect-twix-layout prepare-archive reproduce-archive prepare-scanner-dat run-scanner-dat prepare-scanner-raw run-scanner-raw diagnose-scanner-edit-states compare-raw-sources compare-generated-raw-sources compare preprocess-sweep benchmark-matrix publish-benchmark-results export-benchmark-matrix compare-archive-raw-matrix compare-pairwise-raw-matrix plot-spectrum-diffs benchmark-dat-profiles benchmark-quant-grid decoder-hybrid prepare-fida-lcmodel-basis decoder-window-public decoder-window-fida diagnose-decoder-window-public diagnose-decoder-window-fida compare-twix-dicom-raw compare-series-raw-gates diagnose-stage1-parity diagnose-tri-source-parity grid-stage-config grid-stage1-quant select-quant-config quant quant_benchmark_megapress quant_biggaba_megapress quant_biggaba_press quant_fitchallenge_press quant_wand_megapress biggaba-reference relative-baseline test

help:
	@printf '%s\n' \
	  'MRS MEGAPRESS LCModel benchmark workflows' \
	  '' \
	  'Primary targets (each publishes summaries + approach comparison to results/quant_<dataset>_<sequence>/;' \
	  '  runs/ is scratch computation, git-ignored):' \
	  '  make quant_benchmark_megapress   Phantom benchmark (MEGA-PRESS, ground truth; source x preprocess arms) -> results/quant_benchmark_megapress/.' \
	  '  make quant_biggaba_megapress     Big GABA MEGA-PRESS (3 vendors); basis + MM-handling approach comparison -> results/quant_biggaba_megapress/.' \
	  '  make quant_biggaba_press         Big GABA short-TE PRESS (3 vendors) -> results/quant_biggaba_press/.' \
	  '  make quant_fitchallenge_press    ISMRM 2016 fitting challenge (synthetic ground-truth PRESS) -> results/quant_fitchallenge_press/.' \
	  '  make quant_wand_megapress        WAND 3T MEGA-PRESS (single-site, 4 regions); approach comparison -> results/quant_wand_megapress/.' \
	  '  make biggaba-reference           Score an existing Big GABA run vs published values.' \
	  '  make relative-baseline           Stitch all datasets (phantom + Big GABA mega/press + fitting challenge + WAND) into docs/relative-concentration-baseline.md.' \
	  '  make quant                       Reproduce ALL release results (benchmark + biggaba megapress/press + fitting challenge + WAND) + combined baseline.' \
	  '  make run                         Build LCModel, archive replay, full dat-profile matrix, publish results, plots.' \
	  '  make setup-lcmodel               Download/compile LCModel into .cache/lcmodel.' \
	  '  make check-inputs                Show configured external inputs and tracked archive inputs.' \
	  '  make test                        Run the Python test suite.' \
	  '' \
	  'Archive/paper replay:' \
	  '  make prepare-archive             Prepare jobs from archive/control and archive/raw.' \
	  '  make reproduce-archive           Run archive replay and compare with LCM_*_ALL.csv.' \
	  '' \
	  'Scanner .dat benchmark:' \
	  '  make prepare-scanner-dat         Inventory scanner .dat files.' \
	  '  make prepare-scanner-raw         Convert scanner .dat files to LCModel jobs.' \
	  '  make run-scanner-raw             Run scanner-derived LCModel jobs.' \
	  '  make inspect-twix-layout         Write Twix dimensions/counters for selected scanner data.' \
	  '  make diagnose-scanner-edit-states' \
	  '                                   Compare scanner edit-state candidates against RAW references.' \
	  '  make preprocess-sweep            Run scanner preprocessing profiles on E1/E6/E14 subset.' \
	  '  make benchmark-matrix            Fast 2-arm dev matrix (dicom-none + scanner-none).' \
	  '  make benchmark-dat-profiles      Full scanner .dat preprocessing profile matrix + references.' \
	  '  make benchmark-quant-grid        Source x preprocess quant grid (dicom, scanner_dat, archive).' \
	  '  make decoder-hybrid             LCModel on full-spectrum DICOM spectra with YAE model-window roundtrip/denoised replacement.' \
	  '  make decoder-window-public      Window-restricted LCModel on DICOM vs YAE roundtrip/denoised with public MEGA-PRESS basis.' \
	  '  make decoder-window-fida        Same window-restricted comparison with generated FID-A-2D linewidth-2 basis.' \
	  '  make diagnose-decoder-window-public  Verify decoder-window RAW replacements reproduce exported YAE tensors.' \
	  '  make diagnose-decoder-window-fida    Same diagnostics for the FID-A decoder-window run.' \
	  '  make select-quant-config         Per-series per-source MAE winners; QUANT_CONFIG_APPLY=1 writes info.json.' \
	  '  make publish-benchmark-results   Publish CSVs/docs/plots from an existing matrix run.' \
	  '  make export-benchmark-matrix     Alias for publish-benchmark-results (benchmark-matrix layout).' \
	  '  make compare-archive-raw-matrix  Compare all matrix arms to archived RAW where available.' \
	  '  make compare-pairwise-raw-matrix Compare every matched pair of benchmark matrix RAW arms.' \
	  '  make plot-spectrum-diffs        Plot high-resolution pairwise spectra/difference diagnostics.' \
	  '  make compare-series-raw-gates    Per-series RAW fidelity vs archive for a generated root.' \
	  '  make compare-twix-dicom-raw      Compare .dat vs DICOM exports on selected series.' \
	  '  make diagnose-reconstruction     Compare Siemens-style .dat reconstruction profiles against DICOM.' \
	  '  make diagnose-twix-dicom-candidates' \
	  '  make diagnose-twix-export-grid   Check oversampling/readout-grid candidates against scanner export.' \
	  '  make diagnose-stage1-parity      Stage-1 .dat reconstruction vs DICOM exports.' \
	  '  make diagnose-tri-source-parity  Stage-1 .dat vs DICOM vs archived RAW tri-source report.' \
	  '  make grid-stage-config           Summarise per-series preprocess MAE from a benchmark run.' \
	  '  make grid-stage1-quant           Grid stage-1 scanner .dat knobs scored by DIFF MAE (E6/E7/E8).' \
	  '                                   STAGE1_QUANT_APPLY=1 writes winning stage1 into info.json.' \
	  '                                   Set GRID_STAGE_CONFIG_APPLY=1 to write stage2_default into info.json.' \
	  '                                   Rank .dat state/counter candidates against DICOM exports.' \
	  '' \
	  'Useful variables:' \
	  '  RUN_ID=<id>                      Output run id (form quant_<dataset>_<sequence>, e.g. quant_benchmark_megapress).' \
	  '  RUN_DIR=<path>                   LCModel execution root, default runs/$(RUN_ID).' \
	  '  RESULT_DIR=<path>                Published CSV root, default results/$(RUN_ID).' \
	  '  BENCHMARK_MATRIX_ROOT=<path>     Matrix execution root under RUN_DIR.' \
	  '  LCMODEL=<path>                   LCModel binary, default .cache/lcmodel/bin/lcmodel.' \
	  '  SCANNER_PREPROCESS=<profile>     Scanner preprocessing profile, e.g. none or dat-combi-ws.' \
	  '  SCANNER_RECONSTRUCTION_PROFILE=<profile>' \
	  '                                   siemens-basic, siemens-phasecor, siemens-rawcorrect, siemens-adaptive, siemens-full, scan-preprocessed.' \
	  '  TWIX_DICOM_SERIES="E6 E14"       Series included in .dat-vs-DICOM diagnostics.' \
	  '  TWIX_DICOM_LIMIT=<n>             Limit diagnostic spectra after series filtering; 0 means all.' \
	  '  TWIX_DICOM_PREPROCESS_PROFILES   Space-separated .dat preprocessing profiles for diagnostics.' \
	  '  TWIX_DICOM_RECONSTRUCTION_PROFILES' \
	  '                                   Space-separated .dat reconstruction profiles for diagnostics.' \
	  '  SCANNER_RAW_TRANSFORM=<name>     identity, conjugate, negate, negate-conjugate.' \
	  '  SCANNER_RAW_SCALE=<factor>       Explicit scanner FID scale before LCModel RAW export.' \
	  '  SCANNER_RAW_SCALE_MODE=<mode>    fixed or sample-max; sample-max uses one scale per sample.' \
	  '  SCANNER_EDIT_OFF_IDE=<n>         Twix edit-state value exported as LCModel OFF.' \
	  '  SCANNER_EDIT_ON_IDE=<n>          Twix edit-state value used with OFF to form DIFF.' \
	  '  GENERATED_ROOT=<path>            Generated RAW root for archive comparison.' \
	  '  LEFT_ROOT=<path> RIGHT_ROOT=<path>' \
	  '                                   Generated RAW roots for direct comparison.' \
	  '  PLOT_PAIRS="<pair ids>"          Pair ids plotted by plot-spectrum-diffs.' \
	  '  PLOT_LIMIT=<n>                  Limit plotted spectra; 0 means all matched selected pairs.' \
	  '  PLOT_DPI=<n>                    PNG resolution for plot-spectrum-diffs.' \
	  '  PREPROCESS_SUBSET=<profiles>    Comma-separated dat preprocess profiles for benchmark-dat-profiles.' \
	  '  SCANNER_PREPROCESS_SUBSET=...   Scanner preprocess subset for benchmark-quant-grid.' \
	  '  DICOM_PREPROCESS_SUBSET=...     DICOM preprocess subset for benchmark-quant-grid.' \
	  '  QUANT_CONFIG_APPLY=1            Write quant_config winners into info.json via select-quant-config.' \
	  '  DECODER_EXPORT=<path>           YAE decoder export .npz for decoder-hybrid.' \
	  '  DECODER_METADATA=<path>         YAE decoder export .json for decoder-hybrid.' \
	  '  FIDA_LCMODEL_BASIS_ROOT=<path>  Generated FID-A-2D LCModel BASIS root for decoder-window-fida.' \
	  '  MRS_ARCHIVE_RAW_ROOT=<path>      Optional alternative LCModel RAW directory; defaults to tracked archive/raw/.'

run:
	$(MAKE) setup-lcmodel RUN_ID=$(RUN_ID)
	$(MAKE) check-inputs RUN_ID=$(RUN_ID)
	$(MAKE) reproduce-archive RUN_ID=$(RUN_ID) LCMODEL=$(LCMODEL)
	$(MAKE) benchmark-dat-profiles RUN_ID=$(RUN_ID) LCMODEL=$(LCMODEL) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT) RESULT_DIR=$(RESULT_DIR)

results: benchmark-dat-profiles

# --- Reproducible release targets: quant_<DATASET>_<SEQUENCE> ---------------------
# Official reproducible results use RUN_IDs / output dirs of the form
# quant_<dataset>_<sequence>: dataset in {benchmark, biggaba, ...}, sequence in
# {megapress, press}. The phantom benchmark is MEGA-PRESS only.
BENCHMARK_QUANT_PROFILES ?= none,dat-b0-correct,dat-realign-full,dat-off-reference,dat-pair-diff
BIGGABA_VENDORS ?= GE,Philips,Siemens

# Phantom benchmark, MEGA-PRESS -> results/quant_benchmark_megapress/ (per-metabolite
# max-normalised MAE with std/CI, best-source selection, reconstruction fidelity + plots).
quant_benchmark_megapress:
	$(MAKE) run RUN_ID=quant_benchmark_megapress PREPROCESS_SUBSET=$(BENCHMARK_QUANT_PROFILES)

# Big GABA in-vivo (all three vendors), MEGA-PRESS -> results/quant_biggaba_megapress/: reference-match
# (GABA+/Cr vs the published Big GABA values, Mikkelsen 2017/2019) + reproducibility + per-vendor water
# calibration + approach_comparison.md (basis kasier/govindaraju x MM stiff/mm3co/gsoft) +
# predicted_concentrations.csv (per-spectrum, all variants). Scratch computation stays in runs/.
quant_biggaba_megapress:
	$(MAKE) setup-lcmodel
	$(PYTHON) -m mrs_megapress_lcmodel run-biggaba \
	  --biggaba-root $(BIGGABA_ROOT) --acquisition megapress \
	  --output runs/quant_biggaba_megapress \
	  --binary $(LCMODEL) --vendors $(BIGGABA_VENDORS)
	$(PYTHON) -m mrs_megapress_lcmodel refit-megapress --source runs/quant_biggaba_megapress \
	  --output runs/quant_biggaba_megapress_mm3co --profile megapress-biggaba-mm3co --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel refit-megapress --source runs/quant_biggaba_megapress \
	  --output runs/quant_biggaba_megapress_gsoft --profile megapress-biggaba-mm3co-gsoft --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel refit-megapress --source runs/quant_biggaba_megapress \
	  --output runs/quant_biggaba_megapress_govindaraju --profile megapress-biggaba --basis-tag govindaraju --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel.release.publish_quant_results biggaba-mega \
	  --run runs/quant_biggaba_megapress --results results/quant_biggaba_megapress \
	  --compare stiff-kasier:runs/quant_biggaba_megapress \
	  --compare stiff-govindaraju:runs/quant_biggaba_megapress_govindaraju \
	  --compare mm3co-fixedGauss:runs/quant_biggaba_megapress_mm3co \
	  --compare mm3co-gsoft:runs/quant_biggaba_megapress_gsoft
	@echo "Big GABA MEGA-PRESS -> results/quant_biggaba_megapress/ (approach_comparison.md)"

# Big GABA short-TE PRESS (unedited) -> results/quant_biggaba_press/: per-vendor all-metabolite
# relative concentrations vs physiological ranges (official LCModel provided PRESS basis) +
# predicted_concentrations.csv (per-spectrum). Scratch in runs/.
quant_biggaba_press:
	$(MAKE) setup-lcmodel
	$(PYTHON) -m mrs_megapress_lcmodel run-biggaba \
	  --biggaba-root $(BIGGABA_ROOT) --acquisition press \
	  --output runs/quant_biggaba_press \
	  --binary $(LCMODEL) --vendors $(BIGGABA_VENDORS)
	$(PYTHON) -m mrs_megapress_lcmodel.release.publish_quant_results biggaba-press \
	  --run runs/quant_biggaba_press --results results/quant_biggaba_press
	@echo "Big GABA PRESS -> results/quant_biggaba_press/ (see biggaba_press_report.md)"

# Re-score an existing Big GABA MEGA-PRESS run against the published values (no LCModel re-run).
biggaba-reference:
	$(PYTHON) -m mrs_megapress_lcmodel biggaba-reference --output runs/quant_biggaba_megapress

# Combined relative-concentration baseline (phantom accuracy + Big GABA MEGA-PRESS/PRESS
# consistency). Joins the existing per-run relative-concentration CSVs into one doc; reads only.
relative-baseline:
	$(PYTHON) -m mrs_megapress_lcmodel.release.write_relative_concentration_baseline \
	  --phantom-results results/quant_benchmark_megapress \
	  --biggaba-run results/quant_biggaba_megapress \
	  --biggaba-press-run results/quant_biggaba_press \
	  --fitchallenge-run results/quant_fitchallenge_press \
	  --wand-run results/quant_wand_megapress

# ISMRM 2016 fitting-challenge (synthetic ground-truth short-TE PRESS) -> results/quant_fitchallenge_press/:
# per-metabolite max-normalised MAE (on metab/tCr) + per-spectrum predicted-vs-true concentrations. Scratch in runs/.
quant_fitchallenge_press:
	$(MAKE) setup-lcmodel
	$(PYTHON) -m mrs_megapress_lcmodel run-fitchallenge \
	  --root $(FITCHALLENGE_ROOT) \
	  --output runs/quant_fitchallenge_press \
	  --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel.release.publish_quant_results fitchallenge \
	  --run runs/quant_fitchallenge_press --results results/quant_fitchallenge_press
	@echo "Fitting challenge -> results/quant_fitchallenge_press/ (see fitchallenge_report.md)"

# WAND 3T MEGA-PRESS (Cardiff/CUBRIC, Siemens Prisma TE68) -> results/quant_wand_megapress/:
# reuses the Big GABA Siemens pipeline; per-region GABA+/Cr + reproducibility + approach_comparison.md +
# predicted_concentrations.csv. Requires the ses-05 data (external/data-wand/tools/check_dataset.py sync;
# ~268 GB from GIN). Scratch computation stays in runs/.
quant_wand_megapress:
	$(MAKE) setup-lcmodel
	$(PYTHON) -m mrs_megapress_lcmodel run-wand \
	  --wand-root $(WAND_ROOT) \
	  --output runs/quant_wand_megapress \
	  --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel refit-megapress --source runs/quant_wand_megapress \
	  --output runs/quant_wand_megapress_gsoft --profile megapress-biggaba-mm3co-gsoft --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel refit-megapress --source runs/quant_wand_megapress \
	  --output runs/quant_wand_megapress_govindaraju --profile megapress-biggaba --basis-tag govindaraju --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel.release.publish_quant_results wand \
	  --run runs/quant_wand_megapress --results results/quant_wand_megapress \
	  --compare stiff-kasier:runs/quant_wand_megapress \
	  --compare stiff-govindaraju:runs/quant_wand_megapress_govindaraju \
	  --compare mm3co-gsoft:runs/quant_wand_megapress_gsoft
	@echo "WAND MEGA-PRESS -> results/quant_wand_megapress/ (approach_comparison.md)"

# Reproduce all release reference results, then stitch the relative-concentration baseline.
quant: quant_benchmark_megapress quant_biggaba_megapress quant_biggaba_press quant_fitchallenge_press quant_wand_megapress
	$(MAKE) relative-baseline

setup-lcmodel:
	$(PYTHON) -m mrs_megapress_lcmodel setup-lcmodel --install-dir .cache/lcmodel

check-inputs:
	$(PYTHON) -m mrs_megapress_lcmodel check-inputs
	-@$(MAKE) --no-print-directory check-basis

# Verify the LCModel basis sets against the basis repo's provenance lock (update
# check). The mechanism lives in the basis distribution repo (data-mrsnet-basis)
# because it is shared across projects; see external/basis-dist/tools/basis_tool.py.
BASIS_TOOL ?= $(dir $(MRS_BASIS_ROOT))../tools/basis_tool.py
check-basis:
	@if [ -f "external/basis-dist/tools/basis_tool.py" ]; then \
	  $(PYTHON) external/basis-dist/tools/basis_tool.py check; \
	else \
	  echo "check-basis: basis tool not found (external/basis-dist/tools/basis_tool.py); skipping"; \
	fi

inventory:
	$(PYTHON) -m mrs_megapress_lcmodel inventory --source benchmark-samples --output $(RUN_DIR)/inventory_benchmark_samples.csv

inventory-scanner:
	$(PYTHON) -m mrs_megapress_lcmodel inventory --source scanner-dat --output $(RUN_DIR)/inventory_scanner_dat.csv

inspect-twix-layout:
	$(PYTHON) scripts/inspect_twix_layout.py \
	  --output $(RUN_DIR)/twix-layout \
	  --limit $(TWIX_DICOM_LIMIT) \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series))

prepare-archive:
	$(PYTHON) -m mrs_megapress_lcmodel prepare-archive --output $(RUN_DIR)/archive-replay

reproduce-archive: prepare-archive
	$(PYTHON) -m mrs_megapress_lcmodel run --input $(RUN_DIR)/archive-replay --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel collect --input $(RUN_DIR)/archive-replay
	$(PYTHON) -m mrs_megapress_lcmodel compare-archive --long-csv $(RUN_DIR)/archive-replay/lcmodel_quantification_long.csv --output $(RUN_DIR)/archive-replay/archive_delta_summary.csv

prepare-scanner-dat:
	$(PYTHON) -m mrs_megapress_lcmodel prepare-scanner-dat --output $(RUN_DIR)/scanner-dat

run-scanner-dat: prepare-scanner-dat

prepare-scanner-raw:
	$(PYTHON) -m mrs_megapress_lcmodel prepare-scanner-raw --output $(RUN_DIR)/scanner-raw --control-profile megapress-archive-refined --preprocess $(SCANNER_PREPROCESS) --reconstruction-profile $(SCANNER_RECONSTRUCTION_PROFILE) --raw-transform $(SCANNER_RAW_TRANSFORM) --raw-scale $(SCANNER_RAW_SCALE) --raw-scale-mode $(SCANNER_RAW_SCALE_MODE) --edit-off-ide $(SCANNER_EDIT_OFF_IDE) --edit-on-ide $(SCANNER_EDIT_ON_IDE)

run-scanner-raw: prepare-scanner-raw
	$(PYTHON) -m mrs_megapress_lcmodel run --input $(RUN_DIR)/scanner-raw --binary $(LCMODEL)
	$(PYTHON) -m mrs_megapress_lcmodel collect --input $(RUN_DIR)/scanner-raw
	$(PYTHON) -m mrs_megapress_lcmodel compare-benchmark --long-csv $(RUN_DIR)/scanner-raw/lcmodel_quantification_long.csv --output-dir $(RUN_DIR)/scanner-raw/comparison
	$(PYTHON) -m mrs_megapress_lcmodel compare-raw-sources --generated-root $(RUN_DIR)/scanner-raw --output-dir $(RUN_DIR)/scanner-raw/raw-source-comparison
	$(PYTHON) -m mrs_megapress_lcmodel compare-generated-raw-sources --left-root $(GENERATED_ROOT) --right-root $(RUN_DIR)/scanner-raw --output-dir $(RUN_DIR)/scanner-raw/generated-raw-comparison

diagnose-scanner-edit-states:
	$(PYTHON) -m mrs_megapress_lcmodel diagnose-scanner-edit-states --generated-root $(GENERATED_ROOT) --output-dir $(RUN_DIR)/scanner-edit-state-diagnostics --raw-transform $(SCANNER_RAW_TRANSFORM) --raw-scale $(SCANNER_RAW_SCALE)

compare:
	$(PYTHON) -m mrs_megapress_lcmodel compare-archive --long-csv $(RUN_DIR)/archive-replay/lcmodel_quantification_long.csv --output $(RUN_DIR)/archive-replay/archive_delta_summary.csv

compare-raw-sources:
	$(PYTHON) -m mrs_megapress_lcmodel compare-raw-sources --generated-root $(GENERATED_ROOT) --output-dir $(RUN_DIR)/raw-source-comparison

compare-generated-raw-sources:
	$(PYTHON) -m mrs_megapress_lcmodel compare-generated-raw-sources --left-root $(LEFT_ROOT) --right-root $(RIGHT_ROOT) --output-dir $(RUN_DIR)/generated-raw-source-comparison

PREPROCESS_SWEEP_SERIES ?= E1 E6 E14
preprocess-sweep:
	@set -e; \
	series_args=""; \
	for series in $(PREPROCESS_SWEEP_SERIES); do series_args="$$series_args --series $$series"; done; \
	for profile in none basic-align phantom-megapress phantom-megapress-no-ecc dat-megapress-cleanup; do \
	  out="$(RUN_DIR)/preprocess-sweep/$$profile"; \
	  echo "=== preprocess-sweep: $$profile ==="; \
	  $(PYTHON) -m mrs_megapress_lcmodel prepare-scanner-raw \
	    --output "$$out" \
	    --control-profile megapress-archive-refined \
	    --preprocess "$$profile" \
	    --raw-transform $(SCANNER_RAW_TRANSFORM) \
	    --raw-scale $(SCANNER_RAW_SCALE) \
	    --raw-scale-mode $(SCANNER_RAW_SCALE_MODE) \
	    --edit-off-ide $(SCANNER_EDIT_OFF_IDE) \
	    --edit-on-ide $(SCANNER_EDIT_ON_IDE) \
	    $$series_args; \
	  $(PYTHON) -m mrs_megapress_lcmodel run --input "$$out" --binary $(LCMODEL); \
	  $(PYTHON) -m mrs_megapress_lcmodel collect --input "$$out"; \
	  $(PYTHON) -m mrs_megapress_lcmodel compare-benchmark --long-csv "$$out/lcmodel_quantification_long.csv" --output-dir "$$out/comparison"; \
	  $(PYTHON) -m mrs_megapress_lcmodel compare-raw-sources --generated-root "$$out" --output-dir "$$out/raw-source-comparison"; \
	done; \
	$(PYTHON) scripts/summarize_preprocess_sweep.py "$(RUN_DIR)/preprocess-sweep"

benchmark-matrix: setup-lcmodel
	$(MAKE) benchmark-matrix-run RUN_ID=$(RUN_ID) LCMODEL=$(LCMODEL) BENCHMARK_MATRIX_ROOT=$(RUN_DIR)/benchmark-matrix RESULT_DIR=$(RESULT_DIR)

benchmark-matrix-run:
	@mkdir -p $(RUN_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-benchmark-matrix \
	  --output $(BENCHMARK_MATRIX_ROOT) \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined
	$(MAKE) publish-benchmark-results RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)

publish-benchmark-results:
	$(MAKE) compare-archive-raw-matrix RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)
	$(MAKE) compare-pairwise-raw-matrix RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)
	$(PYTHON) -m mrs_megapress_lcmodel export-benchmark-results \
	  --run-root $(BENCHMARK_MATRIX_ROOT) \
	  --output $(RESULT_DIR) \
	  --run-id $(RUN_ID)
	$(PYTHON) -m mrs_megapress_lcmodel.release.write_results_doc $(RUN_ID) $(RESULT_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel.release.write_overview_table $(RUN_ID) $(RESULT_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel plot-concentration-errors \
	  --results-dir $(RESULT_DIR) \
	  --output-dir $(RESULT_DIR)/plots
	$(MAKE) plot-spectrum-diffs RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)

export-benchmark-matrix:
	$(MAKE) publish-benchmark-results RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR) BENCHMARK_MATRIX_ROOT=$(RUN_DIR)/benchmark-matrix

compare-archive-raw-matrix:
	$(PYTHON) -m mrs_megapress_lcmodel compare-archive-raw-matrix \
	  --run-root $(BENCHMARK_MATRIX_ROOT) \
	  --output-dir $(BENCHMARK_MATRIX_ROOT)/archive-raw-fidelity

compare-pairwise-raw-matrix:
	$(PYTHON) -m mrs_megapress_lcmodel compare-pairwise-raw-matrix \
	  --run-root $(BENCHMARK_MATRIX_ROOT) \
	  --output-dir $(BENCHMARK_MATRIX_ROOT)/pairwise-raw-matrix

plot-spectrum-diffs:
	$(PYTHON) -m mrs_megapress_lcmodel plot-pairwise-spectra \
	  --detail-csv $(BENCHMARK_MATRIX_ROOT)/pairwise-raw-matrix/pairwise_raw_comparison.csv \
	  --output-dir $(BENCHMARK_MATRIX_ROOT)/spectrum-difference-plots \
	  --limit $(PLOT_LIMIT) \
	  --dpi $(PLOT_DPI) \
	  $(foreach pair,$(PLOT_PAIRS),--pair $(pair))

DAT_PROFILES ?= none dat-b0-correct dat-off-only-align dat-water-svd-hybrid dat-combi-ws dat-megapress-cleanup dat-osprey-full dat-off-reference dat-pair-diff dat-pair-diff-lb dat-osprey-joint
compare-series-raw-gates:
	$(PYTHON) -m mrs_megapress_lcmodel compare-raw-sources \
	  --generated-root $(GENERATED_ROOT) \
	  --output-dir $(RUN_DIR)/series-raw-gates

compare-twix-dicom-raw:
	$(PYTHON) scripts/compare_twix_dicom_raw.py \
	  --output $(RUN_DIR)/twix-dicom-raw \
	  --limit $(TWIX_DICOM_LIMIT) \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series)) \
	  $(foreach profile,$(TWIX_DICOM_PREPROCESS_PROFILES),--preprocess-profile $(profile)) \
	  $(foreach profile,$(TWIX_DICOM_RECONSTRUCTION_PROFILES),--reconstruction-profile $(profile))

diagnose-reconstruction: compare-twix-dicom-raw

diagnose-twix-dicom-candidates:
	$(PYTHON) scripts/diagnose_twix_dicom_candidates.py \
	  --output $(RUN_DIR)/twix-dicom-candidates \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series))

diagnose-twix-export-grid:
	$(PYTHON) scripts/diagnose_twix_export_grid.py \
	  --output $(RUN_DIR)/twix-export-grid \
	  --limit $(TWIX_DICOM_LIMIT) \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series))

benchmark-dat-profiles: setup-lcmodel
	@mkdir -p $(RUN_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-benchmark-dat-profiles \
	  --output $(BENCHMARK_MATRIX_ROOT) \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined \
	  $(if $(PREPROCESS_SUBSET),--preprocess-subset $(PREPROCESS_SUBSET),) \
	  $(if $(BENCHMARK_SERIES),--skip-reference --dicom-reference,) \
	  $(foreach series,$(BENCHMARK_SERIES),--series $(series))
	$(MAKE) publish-benchmark-results RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)

benchmark-quant-grid: setup-lcmodel
	@mkdir -p $(RUN_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-benchmark-quant-grid \
	  --output $(BENCHMARK_MATRIX_ROOT) \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined \
	  $(if $(SCANNER_PREPROCESS_SUBSET),--scanner-preprocess-subset $(SCANNER_PREPROCESS_SUBSET),) \
	  $(if $(DICOM_PREPROCESS_SUBSET),--dicom-preprocess-subset $(DICOM_PREPROCESS_SUBSET),) \
	  $(foreach series,$(BENCHMARK_SERIES),--series $(series))
	$(MAKE) publish-benchmark-results RUN_ID=$(RUN_ID) RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR) BENCHMARK_MATRIX_ROOT=$(BENCHMARK_MATRIX_ROOT)

decoder-hybrid: setup-lcmodel
	@mkdir -p $(RUN_DIR) $(RESULT_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-decoder-hybrid \
	  --decoder-export $(DECODER_EXPORT) \
	  --metadata $(DECODER_METADATA) \
	  --output $(RUN_DIR)/decoder-hybrid \
	  --results $(RESULT_DIR)/decoder-hybrid \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined \
	  --force

prepare-fida-lcmodel-basis:
	$(FIDA_PYTHON) ../../scripts/lcmodel_fida_basis/convert_fida_to_lcmodel_basis.py \
	  --linewidths 2.0 \
	  --validate-load

decoder-window-public: setup-lcmodel
	@mkdir -p $(RUN_DIR) $(RESULT_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-decoder-hybrid \
	  --decoder-export $(DECODER_EXPORT) \
	  --metadata $(DECODER_METADATA) \
	  --output $(RUN_DIR)/decoder-window-public \
	  --results $(RESULT_DIR)/decoder-window-public \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined \
	  --fit-window decoder \
	  --force
	$(MAKE) diagnose-decoder-window-public RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR)

decoder-window-fida: setup-lcmodel prepare-fida-lcmodel-basis
	@mkdir -p $(RUN_DIR) $(RESULT_DIR)
	$(PYTHON) -m mrs_megapress_lcmodel run-decoder-hybrid \
	  --basis-root $(FIDA_LCMODEL_BASIS_ROOT) \
	  --decoder-export $(DECODER_EXPORT) \
	  --metadata $(DECODER_METADATA) \
	  --output $(RUN_DIR)/decoder-window-fida \
	  --results $(RESULT_DIR)/decoder-window-fida \
	  --binary $(LCMODEL) \
	  --control-profile megapress-archive-refined \
	  --fit-window decoder \
	  --force
	$(MAKE) diagnose-decoder-window-fida RUN_DIR=$(RUN_DIR) RESULT_DIR=$(RESULT_DIR)

diagnose-decoder-window-public:
	$(PYTHON) -m mrs_megapress_lcmodel diagnose-decoder-window \
	  --run-root $(RUN_DIR)/decoder-window-public \
	  --decoder-export $(DECODER_EXPORT) \
	  --metadata $(DECODER_METADATA) \
	  --output $(RESULT_DIR)/decoder-window-public/decoder_window_roundtrip_diagnostics.csv

diagnose-decoder-window-fida:
	$(PYTHON) -m mrs_megapress_lcmodel diagnose-decoder-window \
	  --run-root $(RUN_DIR)/decoder-window-fida \
	  --decoder-export $(DECODER_EXPORT) \
	  --metadata $(DECODER_METADATA) \
	  --output $(RESULT_DIR)/decoder-window-fida/decoder_window_roundtrip_diagnostics.csv

select-quant-config:
	@mkdir -p $(RUN_DIR)/quant-config
	$(PYTHON) scripts/select_quant_config.py \
	  --mae-summary $(RESULT_DIR)/benchmark_mae_summary.csv \
	  --output $(RUN_DIR)/quant-config \
	  $(foreach series,$(BENCHMARK_SERIES),--series $(series)) \
	  $(if $(QUANT_CONFIG_APPLY),--apply --benchmark-root $(MRS_BENCHMARK_ROOT),)

diagnose-stage1-parity:
	@mkdir -p $(RUN_DIR)/stage1-parity
	$(PYTHON) scripts/diagnose_stage1_parity.py \
	  --output $(RUN_DIR)/stage1-parity \
	  --limit $(TWIX_DICOM_LIMIT) \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series))

diagnose-tri-source-parity:
	@mkdir -p $(RUN_DIR)/tri-source-parity
	$(PYTHON) scripts/diagnose_tri_source_parity.py \
	  --output $(RUN_DIR)/tri-source-parity \
	  --limit $(TWIX_DICOM_LIMIT) \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series))

grid-stage-config:
	@mkdir -p $(RUN_DIR)/stage-config
	$(PYTHON) scripts/grid_stage_config.py \
	  --mae-summary $(RESULT_DIR)/benchmark_mae_summary.csv \
	  --output $(RUN_DIR)/stage-config \
	  $(foreach series,$(TWIX_DICOM_SERIES),--series $(series)) \
	  $(if $(GRID_STAGE_CONFIG_APPLY),--apply --benchmark-root $(MRS_BENCHMARK_ROOT),)

grid-stage1-quant: setup-lcmodel
	@mkdir -p $(RUN_DIR)/stage1-quant
	$(PYTHON) scripts/grid_stage1_quant.py \
	  --output $(RUN_DIR)/stage1-quant \
	  --binary $(LCMODEL) \
	  --preprocess $(STAGE1_QUANT_PREPROCESS) \
	  $(foreach series,$(BENCHMARK_SERIES),--series $(series)) \
	  $(if $(STAGE1_QUANT_APPLY),--apply,) \
	  $(if $(filter 1,$(FORCE)),--force,)

test:
	$(PYTHON) -m unittest discover -s tests
