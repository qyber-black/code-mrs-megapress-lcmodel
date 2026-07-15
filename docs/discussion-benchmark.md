# Benchmark discussion - MEGA-PRESS phantom LCModel quantification

This summarises the final benchmark results (`results/quant_benchmark_megapress/`, run
`quant_benchmark_megapress`) and the findings behind them. It is the human narrative over the
machine-generated CSVs/plots.

## What is quantified

22 phantom series (E1-E16, with a/b/c/d sub-samples) of GABA-edited MEGA-PRESS spectra, each a
titration or gel mixture with known `concentrations` (in `info.json`). Three input sources are
compared per series and per edit variant (OFF = edit-off, DIFF = ON-OFF):

- **archived_raw** - the preserved original LCModel `.RAW` inputs (historical reference);
- **dicom** - the scanner's own reconstruction, exported as DICOM/IMA/DCM/CSV
  (normally the native `MEGA_Combi` export, with `MEGA_RAW_Combi` used where it is the usable
  scanner-export source);
- **scanner_dat** - our own reconstruction from Siemens Twix `.dat`, via a pure-Python pipeline
  (coil combine -> optional eddy-current/registration preprocessing -> LCModel `.RAW`).

## Primary metric

Max-normalised concentration mean absolute error (nMAE) vs ground truth, reported per
metabolite, per series, and across series, with std-dev and a 95% CI on the mean
(`metabolite_mae_stats.csv`, `metabolite_mae_across_series.csv`, `mae_summary.md`, and the
`plots/mae_by_metabolite_*.png` charts). Correlation and reconstruction fidelity are secondary.

## Headline results

**Selected best-source per series** (`selected_result_summary.csv`): DIFF mean nMAE **0.156**
(median 0.149), OFF mean **0.167**. DIFF is won by DICOM on 13/22 series and by scanner `.dat`
on 9/22 - the custom `.dat` reconstruction reaches near-parity with the scanner's own export.

**Per-metabolite nMAE across series** (pooled mean +/- std, DICOM / scanner):

| Metabolite | DIFF | OFF |
| --- | --- | --- |
| NAA | 0.025 / 0.021 | 0.07 / 0.05 |
| Cr | - (edited) | 0.12 / 0.10 |
| Gln | 0.14 / 0.13 | 0.12 / 0.14 |
| GABA | 0.18 / 0.20 | 0.24 / 0.27 |
| Glu | **0.38 / 0.40** | **0.39 / 0.44** |

NAA/Cr/Gln quantify tightly; GABA is moderate; **Glu is the accuracy ceiling** (highest error
and widest spread, ~+/-0.23) due to its heavy spectral overlap with Gln and the GABA/Glx region.
Per-series correlation (secondary) is median r ~= 0.98 for GABA/NAA/Cr, ~= 0.9 for Gln, ~= 0.8-0.9
for Glu - consistent with the MAE picture.

## Key findings

- **OFF and DIFF want opposite preprocessing.** OFF benefits from robust per-transient
  registration + referencing (`dat-realign-full`) - it roughly halves OFF error on the WS-heavy
  scanner-only series. DIFF is best with `none`: extra alignment injects artifacts because the
  ON/OFF pair is either already aligned or intrinsically noise-limited. Per-variant selection is
  therefore essential.
- **Scanner `.dat` reconstruction reaches DICOM parity** once the water reference is wired
  through for eddy-current correction, residual water is HLSVD-removed, OFF is NAA-referenced,
  and the control frees the first-order phase (`megapress-fit-phase`).
- **Coil combine (`MEGA_Combi` vs `MEGA_RAW_Combi`) is statistically equivalent** for LCModel
  quantification; the pipeline uses the native `MEGA_Combi` where usable and falls back to
  `MEGA_RAW_Combi` for series such as E16 where the display DICOMs lack spectroscopy data.

## Known limitations / hard cases

- **Glu** is the dominant residual error across all sources - a basis/overlap limit, not a
  reconstruction issue.
- **E10** is the hardest series (DIFF nMAE 0.318): only 5 samples, WS-heavy, no better source.
  A genuine floor.
- **E6** has a near-absent edit in its `.dat` (ON/OFF correlation 0.999), so scanner `.dat` DIFF
  GABA is unrecoverable; it is quantified from DICOM instead (GABA r 0.994). Handled by source
  selection.
- **E15** was a data-labelling bug (scanner `.dat` acquired in reverse GEL order; DICOM folders
  labelled in acquisition order), now fixed in code + the benchmark repo - E15 DIFF GABA went
  from r -0.85 to +0.95/+0.96.
- Two truncated `.dat` samples (`E12a/NAA_0020`, `E5a/GLN00`) are skipped gracefully.
- The gel phantoms (E12/E13/E15) also contain myo-inositol and taurine; these are now scored for
  those series in the OFF variant (LCModel's OFF basis quantifies them). The DIFF basis lacks
  them.

## Archive reproducibility

Re-running the preserved `raw/` inputs through this pipeline does **not** bit-reproduce the
archived `LCM_OFF_ALL.csv` / `LCM_DIFF_ALL.csv`, but the cause is not the reconstruction: 265/266
preserved controls use the standard bases (the `kaiser`->`kasier` filename difference is the same
Kaiser-windowed basis; one row used a non-standard `test-auto.basis`). The residual difference is
driven by the **LCModel version** (this build is 6.3-1N vs the archive's), which shifts the
overlapping-region fits (NAA/NAAG, Gln/Glu) systematically while leaving GABA unbiased
(~0.13 mM scatter, mean Delta ~= 0). Treat `LCM_*_ALL.csv` as a historical reference, not a bit-exact
target.

## Reproduce

```sh
make quant_benchmark_megapress      # settled arm set -> results/quant_benchmark_megapress/
```
