# Fitting-challenge discussion - ground-truth PRESS quantification

Companion to `docs/discussion-benchmark.md` (phantom) and `docs/discussion-biggaba.md` (in-vivo).
This covers the **ISMRM 2016 MRS fitting-challenge** subsystem: 28 synthetic short-TE PRESS spectra
with **known ground-truth concentrations**, quantified with LCModel and scored against truth. Like
the phantom benchmark (and unlike Big GABA), this is a *ground-truth* accuracy test - but of the
LCModel fit alone, on data where the true answer is exactly known.

## What is quantified

`external/data-fitchallenge` mirrors the official challenge (28 datasets, TE = 30 ms, 123.2 MHz,
2048 pts / 4000 Hz, GM 60% / WM 40%), sourced from the University of Minnesota DRUM archive (DOI
10.13020/kw61-3j13) - the ismrm.org zips are long dead. The data ships as LCModel `.RAW`/`.H2O`, so
**no reconstruction is needed**: the pipeline (`mrs_megapress_lcmodel/fitchallenge.py`) writes a
control per dataset against the challenge's own `press3T_30ms.BASIS`, runs LCModel, and compares to
the ground truth (`ground_truth/concentrations.csv`, extracted from the organiser's answer key -
their own submission = the true simulated values). The datasets deliberately span a wide range of
SNR, lineshape, GABA/GSH/MM levels, and tumor-mimicking artifacts/lipids.

## Primary metric - and why it is tCr-referenced

The repo's primary metric is the **max-normalised concentration MAE**. But each of the 28 datasets
was simulated with an *independent* absolute scale (per-dataset water scaling), so - exactly as Big
GABA does with GABA+/Cr - the MAE is taken on the scale-invariant **metab/tCr ratio**, not raw
concentrations (a single max-normalisation cancels one global scale, not 28 independent ones). Fits
are **CRLB-gated (<= 50 %)** to drop the deliberate blow-ups on the hard datasets (e.g. Glu fits that
run to 285 on low-SNR/artifact cases). Because max-normalised MAE is a *mean normalised by the max*,
one surviving high fit can still inflate it, so the **median tCr-referenced relative error** is
reported alongside as the outlier-robust companion.

## Headline results

**Core-metabolite mean max-normalised MAE: 0.184** (GABA, Gln, Glu, NAA on metab/tCr).

| Metabolite | max-norm MAE | median rel err | median CRLB | n |
| --- | --- | --- | --- | --- |
| NAA | 0.078 | 4 % | 4 % | 26 |
| Gln | 0.032 | 17 % | 21 % | 20 |
| Glu | 0.459 | 11 % | 6 % | 27 |
| GABA | 0.167 | 15 % | 32 % | 5 |
| Ins | 0.508 | 8 % | 12 % | 24 |
| GSH | 0.158 | 23 % | 26 % | 16 |
| NAA+NAAG | 0.544 | 2 % | 2 % | 26 |
| Glu+Gln | 0.213 | 12 % | 6 % | 27 |
| Cr+PCr | 0.000 | 0 % | 4 % | 27 |

## Key findings

- **Well-determined singlets are excellent, coupled/small metabolites are hard** - NAA and total NAA
  fit to 2-4 % relative error; GABA, GSH, NAAG, PE reach 15-80 %. This matches the published
  fitting-challenge result (Marjanska et al., *Magn Reson Med* 2022;87:11-32): the challenge is
  deliberately difficult, and real fitting packages showed comparable spread on the small/overlapping
  metabolites.
- **The two aggregate views disagree by design, and both are needed.** Glu and Ins show a large
  max-norm MAE (0.46, 0.51) but a small median relative error (11 %, 8 %): a single blow-up dataset
  that clears the CRLB gate becomes the max and inflates the mean. NAA+NAAG shows the same (0.54 vs
  2 %). The median relative error is the honest per-fit accuracy; the max-norm MAE flags that at least
  one dataset fit badly. Reporting both is deliberate.
- **GABA has low n (5).** Under the CRLB <= 50 % gate only 5 of 28 datasets yield a confident unedited
  GABA - the raison d'etre of edited MEGA-PRESS (cf. Big GABA), even on synthetic data.

## Reproduce

```
make quant_fitchallenge_press   # -> runs/quant_fitchallenge_press/ (fitchallenge_report.md,
                                #    fitchallenge_metabolite_accuracy.csv, fitchallenge_quantification_long.csv)
```

Data + ground truth are fetched/verified by `external/data-fitchallenge/tools/check_dataset.py` and
`extract_ground_truth.py`. The fit uses the challenge's provided basis; the metric only reads/joins
LCModel output against the answer key (no recomputation of truth).
