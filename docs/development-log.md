# Development log - completed work toward V1.0

Granular record of the completed pipeline work: the key finding, method, and code path per item,
kept for reproducibility. The polished, reader-facing narrative lives in the topical docs
(`discussion-benchmark.md`, `discussion-biggaba.md`, `biggaba-scope.md`, `inputs.md`,
`quantification-results.md`, `relative-concentration-baseline.md`).

Numbers and verdicts below are those of the time of writing. Release 1.1.0 corrected faults that changed several of
them; `CHANGELOG.md` lists these, and the topical docs have the present results.

The **primary metric** throughout is the max-normalised concentration MAE (per metabolite, per
series, across series) with std / 95% CI, across the 5 core metabolites (Cr, GABA, Gln, Glu, NAA)
plus gel mI/taurine where truth exists; correlation and reconstruction fidelity are secondary.

## Data model / benchmark format

- **Unified `info.json`**: merged the former `concentrations.json` into a `concentrations` field of
  each series' `info.json` (a `SeriesInfo` field, round-trips via `to_dict`; `load_concentrations`
  reads it with a legacy fallback). All 22 series migrated; `concentrations.json` removed. Format
  documented in `docs/inputs.md` + the benchmark README (per-sample keys, full metabolite names incl.
  gel mI/taurine).

## Coil combine (MEGA_Combi vs MEGA_RAW_Combi)

- No clear winner - a controlled comparison over the 11 series with both scanner-export folders (same
  phantoms) was **statistically equivalent** (standard `MEGA_Combi` a marginal edge on GABA: won 8/11
  on r, 6/11 on MAE; mean DIFF MAE 0.221 vs 0.224). The DICOM source normally uses
  `MEGA_Combi_WS_ON`, while E14/E15 and E16 use/fall back to usable `MEGA_RAW_Combi_WS_ON`
  scanner exports. Documented in `docs/inputs.md`.

## Correctness / hard series

- **E15** was a real scanner-`.dat` sample<->concentration **misalignment**, not a ground-truth error:
  the flat `.dat` were acquired in reverse MID order, so the positional pairing matched spectra to
  reversed concentrations. Fixed by sorting flat edit `.dat` by the embedded sample number
  (`inventory.py::_dat_sample_sort_key`); the DICOM E15 folder labels were also reversed and fixed in
  the benchmark repo. Re-quantified E15 -> DIFF GABA r +0.945/+0.96, a normal series. Finally the E15
  `.dat` were renamed 1-indexed `GEL1..GEL11` -> 0-indexed `GEL00..GEL10` so all three layers
  (concentrations, DICOM, `.dat`) share one scheme (positional pairing byte-identical).
- **E10 / E9a/b**: documented as known floors in `docs/discussion-benchmark.md` (E10 the hardest, DIFF
  nMAE 0.318, 5 samples, WS-heavy). **E6**: scanner `.dat` DIFF GABA is weak-edit-unrecoverable
  (corr ON/OFF 0.999) but DICOM quantifies it well (GABA r 0.994) - handled by source selection.

## Metabolites beyond the core 5

- **No new basis needed for OFF** - LCModel's edit-off basis already quantifies mI and Tau (the DIFF
  `mega-press-3` basis does not, so they are OFF-only). Added mI/Tau to `METABOLITE_ALIASES` and the
  export `ALL_METABOLITES` path; the gel series (E12/E13/E15) now score mI/Tau alongside the core 5
  in every publish output (`metabolite_mae_stats.csv`, `..._across_series.csv`,
  `per_metabolite_across_series.csv`, `mae_summary.md`, and the OFF `mae_by_metabolite_off.png` plot).

## Big GABA (in-vivo) - MEGA-PRESS and PRESS, all three vendors

Scope/processing detail in `docs/biggaba-scope.md`; results in `docs/discussion-biggaba.md`.

- **Vendor readers** (self-contained, minimal-dep): Siemens Twix (`mapvbvd`), Philips SDAT/SPAR
  (`philips_sdat.py`, VAX-F float decoder), GE P-file (`ge_pfile.py`, a faithful port of Gannet
  `GELoad.m`). All feed a shared Osprey-order MEGA tail (`_finish_reconstruction`).
- **CRITICAL edit-dimension fix**: the MEGA edit ON/OFF is interleaved **inside** the single TE68
  `_68` file, per vendor (Siemens `Eco` counter, Philips row alternation, GE frame/echo) - NOT the
  `_68`/`_80` pair (`_80` is a separate TE80 experiment). The old "average over edit then difference
  two TEs" was the bug; the per-vendor within-file split collapsed cohort CV from 55-297 % to the
  published 11-24 %.
- **GE fit quality (GELoad port)**: the GE sites have heterogeneous geometry (8-vs-32 coils,
  2000-vs-5000 Hz even within rev-24, dual-echo `nechoes=2`); a naive reader only worked for one site
  (3/67). The faithful port - correct per-branch frame accounting (NFL mode via image CV24), the
  receiver-outermost/echo-major layout, the two echoes as the two edit conditions, the `noadd`
  phase-cycle sign flip, and **no** GELoad final conj (our bases are non-conjugated) - lifted GE to
  **45/67 QC-pass, median GABA CRLB 66-999 -> 4-6 %SD**. `SUPPORTED_REVISIONS={16,24}`.
- **MM handling**: with no explicit MM3co template, a stiff `dkntmn=0.55` baseline absorbs the ~3 ppm
  MM uniformly (Big GABA consensus). An explicit Osprey MM basis (converter faithfully ported from
  `io_writelcmBASIS.m`, shipped as `*_osprey-mm.basis`) underperformed the Kaiser basis and was not
  adopted; a synthesised MM3co Gaussian in the difference basis is the future GABA-CRLB lever.
- **Refinements tested and left opt-in/OFF** (they destabilise this data): freq-restricted
  registration (yield 21->2/60), noise-decorrelated combine (SNR -3.5 %, 2 fit collapses), Klose ECC
  on transients, L2 sub-spec align. Plain within-condition F&P alignment on the unfiltered FID is best.
  Tissue-corrected water scaling (Gasparovic/Osprey, `voxel_tissue_fractions.csv`) is on by default.
- **Acceptance vs the published values (Mikkelsen 2017 / Big GABA II 2019)**: `biggaba_reference_match`
  removes one global calibration factor (LCModel edited-difference GABA+/Cr is on a different scale
  from Gannet), then tests the per-vendor pattern + CV. **Full 3-vendor MEGA-PRESS, default `megapress-biggaba` stiff baseline: calibration x0.418, max-norm MAE 0.099, all three vendors
  scored and PASS** - GE 0.143 (n=45), Philips 0.108 (n=101), Siemens 0.103 (n=26); CVs 13/17/24 % track
  the published 11-17 %. (The explicit-MM3co `megapress-biggaba-mm3co-gsoft` profile lowers this to MAE
  0.065 but reports GABA+ on the whole-peak `GABA+MM30` scale, which breaks the fixed QC ceiling on
  WAND - so the stiff baseline is the reliable default; gsoft is a documented refinement. See
  `docs/best-lcmodel-baseline.md`, `docs/mm3co-scope.md`, and the per-dataset `approach_comparison.md`.)
- **All-metabolite relative concentrations** (`collect_biggaba_results` ->
  `biggaba_metabolite_relative.csv`): per-vendor median+/-CV of every OFF metab/Cr and /NAA, per-metab
  CRLB-gated with MAD outlier rejection (`_robust_stats`), `in_range` + `consistent` flags. The
  edit-off basis is proton-normalised so the medians are tissue-molar - NAA/Cr ~1.3, Glu ~0.7-0.8,
  mI ~0.6-0.8, GSH ~0.17-0.27 across all vendors, in-range and consistent (CV 8-22 %).
- **PRESS (short-TE, TE=35 ms, unedited)**: single-spectrum readers (`reconstruct_press_subject`
  reusing the vendor loaders minus the edit split), the official LCModel provided 3T PRESS basis
  (`lcmodel/press/3t/press_te35_3t_v3.basis`), a `press-biggaba` control, `run-biggaba --acquisition
  press`, and `collect_press_results` -> `biggaba_press_report.md`. **Full cohort: 219 subjects,
  208/219 NAA-QC pass** (Philips 104/104, GE 61/67, Siemens 43/48); physiological + consistent
  (NAA/tCr 1.37-1.46, Glu 1.28-1.55, mI 0.77-0.80, GSH 0.20-0.25). GABA is legitimately unquantifiable
  unedited (the raison d'etre of MEGA editing). LCModel gives S/N 23-47 (a raw peak-SNR diagnostic
  read ~1 - a phase red herring; trust LCModel, not peak diagnostics).
- **GE data of 5000 Hz** (G1, G4; PRESS also G5): cutting the spectrum to 2000 Hz left ringing before
  the signal start, which wraps round to its end and is noise once LCModel zero-fills. `resample_fid`
  now cuts at twice the length, drops the second half and gives 0.5 ms. GE figures above are from before
  this.

## Absolute quantification

- **Big GABA per-vendor water calibration**: the short-TE PRESS run has *correct* absolute water
  scaling (tCr 7-11 mM, all vendors), so the ~60x MEGA cr_off offset is MEGA-specific. Fixes: a real
  Philips MEGA water bug (`_ref` .sdat has signal in only half its rows; `_philips_water_average`
  drops the zero rows), and a creatine-referenced per-vendor calibration (`biggaba_water_calibration`,
  `ACCEPTED_TISSUE_TCR=8 mM`; factor = accepted tCr / median cr_off) -> `gaba_water_cal`. Calibrated
  GABA+/water is cross-vendor comparable (Philips 1.99, Siemens 1.89, GE 2.84 mM).
- **Phantom absolute**: not pursued - the benchmark has no good-quality water-referenced series to
  anchor a calibration (only E6 has scanner water, `*_vapor_off.dat`, and its water-scaled fits are
  too inconsistent, factors 0.02-1.0). Dropped; the relative max-normalised MAE is the deliverable.

## Make / outputs / publish

- `make quant_benchmark` (phantom -> `results/quant_benchmark/`), `make quant_biggaba` (full 3-vendor
  Big GABA -> `runs/quant_biggaba/`), `make quant` (both + the stitched
  `docs/relative-concentration-baseline.md` via `scripts/write_relative_concentration_baseline.py`),
  `make relative-baseline`, `make biggaba-reference`. Publish emits per-spectrum + per-series +
  across-series per-metabolite MAE with std/CI, best-source selection, reconstruction fidelity, and
  plots. `select-quant-config --apply` baked the per-source best-preprocess `quant_config` into the
  22 `info.json`.
- **Archive reproducibility understood**: re-running preserved `raw/` doesn't bit-reproduce
  `LCM_*_ALL.csv`, but the driver is the LCModel version (6.3-1N) shifting overlapping-region fits,
  not the pipeline (GABA unbiased, ~0.13 mM scatter, mean Delta~=0). Treat `LCM_*_ALL.csv` as a historical
  reference. Documented in `docs/discussion-benchmark.md`.

## Basis distribution (`external/basis-dist`, repo `data-mrsnet-basis`)

- Reorganised `lcmodel/` **by sequence**: `megapress/` (Purdue vendor bases + converted Osprey-MM) and
  the official Provencher provided sets under `press/`, `steam/`, `gamma-press/` (each by field
  strength 1.5t/3t/7t/9.4t, + extended `all/` variants), with `notes/README-<field>.txt` and
  `provided_provenance.json`. `tools/basis_tool.py` tracks both (`record`/`check` for the pipeline
  bases; `provided-record`/`provided-check` for the official sets, incl. the download manifest).
  Consumers set `MRS_BASIS_ROOT` to `lcmodel/megapress`.
