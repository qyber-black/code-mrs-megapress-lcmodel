# Relative-concentration baseline (phantom + Big GABA + fitting challenge + WAND)

Reproducible via `make quant` (or regenerate this doc alone with `make relative-baseline`). It joins the quant pipelines' relative-concentration outputs; every number is read from a source CSV, not recomputed here.

The repo's philosophy is **relative** concentrations (max-normalised MAE). Four complementary pieces of evidence make the baseline trustworthy: the **phantom** and the **fitting challenge** prove relative-concentration *accuracy* against known truth (in-vitro and synthetic); **Big GABA** proves the same pipeline *generalises* in vivo across vendors/sites (GABA+/Cr matches the published consensus); and **WAND** shows tight single-site reproducibility across four brain regions (GABA+/Cr CV 6-7%).

## Phantom benchmark - relative-concentration accuracy vs known truth

Source: `results/quant_benchmark_megapress/metabolite_mae_across_series.csv`. Max-normalised concentration MAE per metabolite (pooled across series, best preprocess arm **within each reconstruction source**). Reported per source because reproducibility differs: **DICOM** and **scanner-`.dat`** regenerate end-to-end from the scanner data (fully reproducible); **archived-raw** replays preserved LCModel RAW and is *not* bit-reproducible (LCModel-version drift) - a historical reference. On the edited GABA (the target) the reproducible DICOM source is typically best.

### DIFF spectrum (nMAE per source)

| Metabolite | DICOM | scanner-`.dat` | archived-raw |
| --- | --- | --- | --- |
| NAA | 0.025 | 0.021 | 0.003 |
| GABA | 0.182 | 0.197 | 0.251 |
| Glu | 0.382 | 0.397 | 0.402 |
| Gln | 0.138 | 0.126 | 0.095 |

### OFF spectrum (nMAE per source)

| Metabolite | DICOM | scanner-`.dat` | archived-raw |
| --- | --- | --- | --- |
| NAA | 0.065 | 0.050 | 0.003 |
| Cr | 0.123 | 0.102 | 0.091 |
| GABA | 0.244 | 0.266 | 0.249 |
| Glu | 0.393 | 0.436 | 0.369 |
| Gln | 0.131 | 0.139 | 0.100 |
| mI | 0.115 | 0.104 | - |
| Tau | 0.126 | 0.133 | - |

_archived-raw is a replay of preserved LCModel RAW - **not bit-reproducible**; the reproducible baseline is DICOM / scanner-`.dat`. Per-source best-arm + Pearson r are in the flat CSV._

## Big GABA (in-vivo) - relative-concentration consistency + published agreement

Source: `results/quant_biggaba_megapress/biggaba_metabolite_relative.csv` (+ `biggaba_reference_match.json`). There is no per-subject truth in vivo, so relative concentrations are judged by their physiological plausibility (median metab/Cr within a 3T literature band - the edit-off medians are tissue-molar, e.g. NAA/Cr ~1.3) and their **consistency** (CV across subjects, the scale-invariant reproducibility). The one metabolite with a published value, **GABA+/Cr**, is scored formally against the Big GABA consensus.

**GABA+/Cr vs published Big GABA (Mikkelsen 2017/2019):** global calibration x0.437, max-normalised MAE 0.124, 3/3 scored vendors match -> **overall PASS**. (Calibration removes a single global scale offset; it does not affect the relative pattern or the CVs.)

Medians are tissue-molar (NAA/Cr ~1.3). **in range** = median within a physiological 3T literature band; **consistent** = metab/Cr CV within the reproducibility ceiling.

### Per-vendor relative concentrations (edit-off fit)

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| GE | NAA | 66 | 1.33 (5%) | 1 (0%) | [ok] | [ok] |
| GE | Glu | 67 | 0.766 (10%) | 0.567 (8%) | [ok] | [ok] |
| GE | Gln | 56 | 0.19 (14%) | 0.145 (15%) | [ok] | [ok] |
| GE | mI | 67 | 0.64 (16%) | 0.48 (17%) | [ok] | [ok] |
| GE | GSH | 0 | - | - | - | - |
| GE | GABA | 67 | 0.379 (16%) | 0.28 (17%) | - | [ok] |
| Philips | NAA | 97 | 1.3 (8%) | 1 (0%) | [ok] | [ok] |
| Philips | Glu | 98 | 0.717 (10%) | 0.551 (7%) | [ok] | [ok] |
| Philips | Gln | 74 | 0.174 (22%) | 0.132 (19%) | [ok] | [ok] |
| Philips | mI | 95 | 0.624 (12%) | 0.478 (11%) | [ok] | [ok] |
| Philips | GSH | 1 | 0.27 (0%) | 0.2 (0%) | [ok] | - |
| Philips | GABA | 101 | 0.254 (17%) | 0.195 (14%) | - | [ok] |
| Siemens | NAA | 60 | 1.35 (8%) | 1 (0%) | [ok] | [ok] |
| Siemens | Glu | 59 | 0.765 (11%) | 0.576 (8%) | [ok] | [ok] |
| Siemens | Gln | 57 | 0.19 (24%) | 0.142 (19%) | [ok] | [ok] |
| Siemens | mI | 60 | 0.778 (11%) | 0.584 (16%) | [ok] | [ok] |
| Siemens | GSH | 0 | - | - | - | - |
| Siemens | GABA | 50 | 0.209 (18%) | 0.157 (16%) | - | [ok] |

## Big GABA (in-vivo) - short-TE PRESS relative concentrations

Source: `results/quant_biggaba_press/biggaba_press_metabolite_relative.csv`. Unedited PRESS (TE=35 ms) has no GABA+ difference; per-vendor median +/- CV of each metabolite relative to tCr and NAA (tissue-molar, e.g. NAA/Cr ~1.4). Short-TE resolves the coupled metabolites better than the MEGA edit-off (Glu/tCr runs higher); GABA is not reliably quantifiable unedited.

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| GE | NAA | 57 | 1.42 (6%) | 1 (0%) | [ok] | [ok] |
| GE | Glu | 56 | 1.41 (12%) | 1.01 (10%) | [ok] | [ok] |
| GE | Gln | 45 | 0.426 (22%) | 0.297 (22%) | [ok] | [ok] |
| GE | mI | 56 | 0.791 (12%) | 0.549 (9%) | [ok] | [ok] |
| GE | GSH | 45 | 0.196 (40%) | 0.136 (40%) | [ok] | [x] |
| GE | Tau | 35 | 0.269 (18%) | 0.189 (22%) | [ok] | [ok] |
| GE | GABA | 16 | 0.199 (15%) | 0.145 (15%) | [ok] | [ok] |
| Philips | NAA | 104 | 1.37 (7%) | 1 (0%) | [ok] | [ok] |
| Philips | Glu | 104 | 1.35 (10%) | 0.977 (8%) | [ok] | [ok] |
| Philips | Gln | 101 | 0.416 (19%) | 0.307 (19%) | [ok] | [ok] |
| Philips | mI | 104 | 0.765 (9%) | 0.557 (11%) | [ok] | [ok] |
| Philips | GSH | 100 | 0.204 (18%) | 0.151 (18%) | [ok] | [ok] |
| Philips | Tau | 92 | 0.288 (17%) | 0.206 (20%) | [ok] | [ok] |
| Philips | GABA | 27 | 0.183 (11%) | 0.139 (12%) | [ok] | [ok] |
| Siemens | NAA | 43 | 1.45 (10%) | 1 (0%) | [ok] | [ok] |
| Siemens | Glu | 40 | 1.28 (10%) | 0.907 (9%) | [ok] | [ok] |
| Siemens | Gln | 41 | 0.566 (25%) | 0.374 (24%) | [x] | [x] |
| Siemens | mI | 41 | 0.797 (8%) | 0.547 (13%) | [ok] | [ok] |
| Siemens | GSH | 40 | 0.209 (19%) | 0.149 (20%) | [ok] | [ok] |
| Siemens | Tau | 33 | 0.246 (22%) | 0.169 (29%) | [ok] | [ok] |
| Siemens | GABA | 11 | 0.197 (11%) | 0.136 (17%) | [ok] | [ok] |

## Fitting challenge (synthetic) - ground-truth PRESS accuracy

Source: `results/quant_fitchallenge_press/fitchallenge_metabolite_accuracy.csv`. 28 synthetic short-TE PRESS spectra with known truth (ISMRM 2016 challenge). Like the phantom, this is a ground-truth accuracy test - **max-normalised MAE on the scale-invariant metab/tCr ratio** (each dataset has an independent scale), CRLB-gated, with the outlier-robust median relative error alongside.

**Core-metabolite mean max-normalised MAE: 0.184** (GABA, Gln, Glu, NAA on metab/tCr).

| Metabolite | tier | n | max-norm MAE | median rel err | median CRLB |
| --- | --- | --- | --- | --- | --- |
| Cr | core | 24 | 0.3991 | 18% | 19% |
| GABA | core | 5 | 0.1671 | 15% | 32% |
| Gln | core | 20 | 0.0323 | 17% | 21% |
| Glu | core | 27 | 0.4593 | 11% | 6% |
| NAA | core | 26 | 0.0781 | 4% | 4% |
| Ins | extended | 24 | 0.5082 | 8% | 12% |
| GSH | extended | 16 | 0.1579 | 23% | 26% |
| NAAG | extended | 20 | 0.4304 | 42% | 19% |
| Tau | extended | 15 | 0.0930 | 11% | 41% |
| Asp | extended | 16 | 0.1346 | 21% | 39% |
| Asc | extended | 4 | 0.1923 | 14% | 41% |
| PCr | extended | 26 | 0.1988 | 22% | 20% |
| GPC | extended | 13 | 0.1197 | 38% | 29% |
| PCho | extended | 7 | 0.1085 | 32% | 28% |
| sIns | extended | 16 | 0.3945 | 17% | 31% |
| Lac | extended | 7 | 0.1838 | 30% | 27% |
| Ala | extended | 10 | 0.0127 | 19% | 36% |
| Glc | extended | 12 | 0.3504 | 23% | 40% |
| Gly | extended | 10 | 0.1285 | 17% | 34% |
| PE | extended | 15 | 0.6095 | 80% | 29% |
| NAA+NAAG | combination | 26 | 0.5441 | 2% | 2% |
| Glu+Gln | combination | 27 | 0.2130 | 12% | 6% |
| Cr+PCr | combination | 27 | 0.0000 | 0% | 4% |
| Ins+Gly | combination | 27 | 0.5076 | 4% | 5% |

## WAND (in-vivo, single-site) - multi-region MEGA-PRESS GABA+/Cr reproducibility

Source: `results/quant_wand_megapress/biggaba_reproducibility.csv`. WAND ses-05 (Cardiff/CUBRIC, Siemens Prisma TE68) reuses the Big GABA Siemens pipeline. Single-site, four voxels - isolates within-cohort reproducibility (GABA+/Cr CV) from cross-site variance; occipital carries the highest GABA.

| Voxel | n | QC-pass | GABA+/Cr median | GABA+/Cr CV |
| --- | --- | --- | --- | --- |
| anteriorcingulate | 158 | 153 | 0.299 | 7.2% |
| occipital | 157 | 151 | 0.346 | 6.9% |
| rightauditory | 138 | 60 | 0.366 | 6.2% |
| smleft | 158 | 133 | 0.314 | 6.8% |

## How to read this as a baseline

- **Phantom + fitting challenge = accuracy.** Max-normalised MAE per metabolite against known concentrations (in-vitro phantom, and synthetic ground-truth PRESS) is the anchor for relative-concentration accuracy; the well-determined singlets (NAA, tNAA) fit to a few %, the small/coupled metabolites (GABA, GSH) are harder - as in the published challenge.
- **Big GABA = cross-vendor/site generalisation.** No per-subject truth, but GABA+/Cr matches the published consensus (scored, calibration-independent pattern), the other metabolite/Cr medians are physiological, and they reproduce at CV ~10-20%, tracking the published within-cohort reproducibility.
- **WAND = single-site reproducibility.** The same Siemens pipeline on a single-scanner four-region cohort gives GABA+/Cr CV 6-7% (below Big GABA's within-site 9.5%, as expected without cross-site variance), with the occipital-highest regional pattern.
- **Caveats.** Raw GABA+/Cr carries a calibrated Gannet offset (removed by the single global factor); absolute GABA+/water still needs a per-vendor water calibration; the fitting-challenge max-norm MAE keeps residual outlier sensitivity (median rel-err is the robust companion); the WAND right-auditory voxel is low-yield (43% QC-pass, an acquisition-difficulty issue).
