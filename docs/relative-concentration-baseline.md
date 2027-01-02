# Relative-concentration baseline (phantom + Big GABA + fitting challenge + WAND)

Reproducible via `make quant` (or regenerate this doc alone with `make relative-baseline`). It joins the quant pipelines' relative-concentration outputs; every number is read from a source CSV, not recomputed here.

All results are **relative** concentrations. The **phantom** and the **fitting challenge** have a known truth and give the accuracy. **Big GABA** and **WAND** have none: they give the spread across vendors, sites and brain regions, and the agreement with published vendor means.

## Phantom benchmark - relative-concentration accuracy vs known truth

Source: `results/quant_benchmark_megapress/metabolite_mae_across_series.csv`. Max-normalised concentration MAE per metabolite (pooled across series, best preprocess arm **within each reconstruction source**). Reported per source because reproducibility differs: **DICOM** and **scanner-`.dat`** regenerate end-to-end from the scanner data (fully reproducible); **archived-raw** replays preserved LCModel RAW and is *not* bit-reproducible (LCModel-version drift) - a historical reference. On the edited GABA (the target) the reproducible DICOM source is typically best.

### DIFF spectrum (nMAE per source)

| Metabolite | DICOM | scanner-`.dat` | archived-raw |
| --- | --- | --- | --- |
| NAA | 0.023 | 0.018 | 0.003 |
| GABA | 0.176 | 0.187 | 0.251 |
| Glu | 0.369 | 0.385 | 0.402 |
| Gln | 0.128 | 0.132 | 0.095 |

### OFF spectrum (nMAE per source)

| Metabolite | DICOM | scanner-`.dat` | archived-raw |
| --- | --- | --- | --- |
| NAA | 0.068 | 0.040 | 0.003 |
| Cr | 0.119 | 0.092 | 0.091 |
| GABA | 0.237 | 0.262 | 0.249 |
| Glu | 0.378 | 0.410 | 0.369 |
| Gln | 0.118 | 0.123 | 0.100 |
| mI | 0.095 | 0.094 | - |
| Tau | 0.111 | 0.126 | - |

_archived-raw is a replay of preserved LCModel RAW - **not bit-reproducible**; the reproducible baseline is DICOM / scanner-`.dat`. Per-source best-arm + Pearson r are in the flat CSV._

## Big GABA (in-vivo) - relative-concentration consistency + published agreement

Source: `results/quant_biggaba_megapress/biggaba_metabolite_relative.csv` (+ `biggaba_reference_match.json`). There is no per-subject truth in vivo, so relative concentrations are judged by their physiological plausibility (median metab/Cr within a 3T literature band - the edit-off medians are tissue-molar, e.g. NAA/Cr ~1.3) and their **consistency** (CV across subjects, the scale-invariant reproducibility). The one metabolite with a published value, **GABA+/Cr**, is scored formally against the Big GABA consensus.

**GABA+/Cr vs published Big GABA (Mikkelsen 2017/2019)**, for both difference bases. Calibration removes one scale for all vendors; it does not affect the pattern or the CVs. Cells: calibrated mean (fits of CRLB <= 20%, CV).

| Basis | calibration | max-normalised MAE | GE | Philips | Siemens | vendors that match | overall |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Kaiser | x0.417 | 0.154 | 0.156 (n=67, 17%) | 0.109 (n=101, 17%) | 0.095 (n=54, 22%) | 2/3 | FAIL |
| Govindaraju | x0.320 | 0.115 | 0.147 (n=67, 14%) | 0.108 (n=101, 15%) | 0.101 (n=54, 18%) | 3/3 | PASS |

Medians are tissue-molar (NAA/Cr ~1.3). **in range** = median within a physiological 3T literature band; **consistent** = metab/Cr CV within the reproducibility ceiling.

### Per-vendor relative concentrations (edit-off fit)

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| GE | NAA | 66 | 1.33 (5%) | 1 (0%) | [ok] | [ok] |
| GE | Glu | 67 | 0.766 (10%) | 0.567 (8%) | [ok] | [ok] |
| GE | Gln | 56 | 0.19 (14%) | 0.145 (15%) | [ok] | [ok] |
| GE | mI | 67 | 0.64 (16%) | 0.48 (17%) | [ok] | [ok] |
| GE | GSH | 64 | 0.116 (14%) | 0.0862 (14%) | [ok] | [ok] |
| GE | GABA | 67 | 0.379 (17%) | 0.28 (18%) | - | [ok] |
| Philips | NAA | 100 | 1.3 (9%) | 1 (0%) | [ok] | [ok] |
| Philips | Glu | 98 | 0.716 (10%) | 0.551 (7%) | [ok] | [ok] |
| Philips | Gln | 74 | 0.174 (22%) | 0.132 (19%) | [ok] | [ok] |
| Philips | mI | 95 | 0.624 (12%) | 0.478 (11%) | [ok] | [ok] |
| Philips | GSH | 87 | 0.135 (24%) | 0.108 (24%) | [ok] | [ok] |
| Philips | GABA | 101 | 0.257 (17%) | 0.196 (14%) | - | [ok] |
| Siemens | NAA | 60 | 1.35 (8%) | 1 (0%) | [ok] | [ok] |
| Siemens | Glu | 59 | 0.765 (11%) | 0.576 (8%) | [ok] | [ok] |
| Siemens | Gln | 57 | 0.19 (24%) | 0.142 (19%) | [ok] | [ok] |
| Siemens | mI | 60 | 0.778 (11%) | 0.584 (16%) | [ok] | [ok] |
| Siemens | GSH | 59 | 0.165 (15%) | 0.124 (19%) | [ok] | [ok] |
| Siemens | GABA | 53 | 0.218 (20%) | 0.163 (17%) | - | [ok] |

## Big GABA (in-vivo) - short-TE PRESS relative concentrations

Source: `results/quant_biggaba_press/biggaba_press_metabolite_relative.csv`. Unedited PRESS (TE=35 ms) has no GABA+ difference; per-vendor median +/- CV of each metabolite relative to tCr and NAA (tissue-molar, e.g. NAA/Cr ~1.4). Short-TE resolves the coupled metabolites better than the MEGA edit-off (Glu/tCr runs higher); GABA is not reliably quantifiable unedited.

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| GE | NAA | 66 | 1.42 (6%) | 1 (0%) | [ok] | [ok] |
| GE | Glu | 67 | 1.41 (10%) | 1 (9%) | [ok] | [ok] |
| GE | Gln | 63 | 0.438 (20%) | 0.306 (20%) | [ok] | [ok] |
| GE | mI | 67 | 0.794 (9%) | 0.557 (10%) | [ok] | [ok] |
| GE | GSH | 55 | 0.173 (36%) | 0.12 (32%) | [ok] | [x] |
| GE | Tau | 51 | 0.269 (19%) | 0.19 (21%) | [ok] | [ok] |
| GE | GABA | 23 | 0.209 (16%) | 0.153 (18%) | [ok] | [ok] |
| Philips | NAA | 104 | 1.37 (7%) | 1 (0%) | [ok] | [ok] |
| Philips | Glu | 104 | 1.35 (10%) | 0.977 (8%) | [ok] | [ok] |
| Philips | Gln | 101 | 0.416 (19%) | 0.307 (19%) | [ok] | [ok] |
| Philips | mI | 104 | 0.765 (9%) | 0.557 (11%) | [ok] | [ok] |
| Philips | GSH | 100 | 0.204 (18%) | 0.151 (18%) | [ok] | [ok] |
| Philips | Tau | 92 | 0.288 (18%) | 0.206 (20%) | [ok] | [ok] |
| Philips | GABA | 26 | 0.184 (11%) | 0.14 (12%) | [ok] | [ok] |
| Siemens | NAA | 43 | 1.45 (10%) | 1 (0%) | [ok] | [ok] |
| Siemens | Glu | 40 | 1.28 (10%) | 0.907 (9%) | [ok] | [ok] |
| Siemens | Gln | 41 | 0.566 (25%) | 0.376 (24%) | [x] | [ok] |
| Siemens | mI | 41 | 0.797 (8%) | 0.547 (13%) | [ok] | [ok] |
| Siemens | GSH | 40 | 0.209 (19%) | 0.149 (20%) | [ok] | [ok] |
| Siemens | Tau | 33 | 0.246 (22%) | 0.168 (29%) | [ok] | [ok] |
| Siemens | GABA | 11 | 0.197 (11%) | 0.136 (17%) | [ok] | [ok] |

## Fitting challenge (synthetic) - ground-truth PRESS accuracy

Source: `results/quant_fitchallenge_press/fitchallenge_metabolite_accuracy.csv`. 28 synthetic short-TE PRESS spectra with known truth (ISMRM 2016 challenge). Like the phantom, this is a ground-truth accuracy test - **max-normalised MAE in the metric of the phantoms** for the five main metabolites, over all fits, and the median relative error of metab/tCr over the fits with CRLB <= 50%.

**Max-normalised MAE: 0.089** (Cr+PCr, GABA, Gln, Glu, NAA).

| Metabolite | tier | n | max-norm MAE | median rel err | median CRLB |
| --- | --- | --- | --- | --- | --- |
| Cr | core | 24 | 0.0738 | 18% | 19% |
| GABA | core | 5 | 0.0325 | 15% | 32% |
| Gln | core | 20 | 0.1526 | 17% | 21% |
| Glu | core | 27 | 0.1055 | 11% | 6% |
| NAA | core | 26 | 0.0789 | 4% | 4% |
| Ins | extended | 24 | - | 8% | 12% |
| GSH | extended | 16 | - | 23% | 26% |
| NAAG | extended | 20 | - | 42% | 19% |
| Tau | extended | 15 | - | 11% | 41% |
| Asp | extended | 16 | - | 21% | 39% |
| Asc | extended | 4 | - | 14% | 41% |
| PCr | extended | 26 | - | 22% | 20% |
| GPC | extended | 13 | - | 38% | 29% |
| PCho | extended | 7 | - | 32% | 28% |
| sIns | extended | 16 | - | 17% | 31% |
| Lac | extended | 7 | - | 30% | 27% |
| Ala | extended | 10 | - | 19% | 36% |
| Glc | extended | 12 | - | 23% | 40% |
| Gly | extended | 10 | - | 17% | 34% |
| PE | extended | 15 | - | 80% | 29% |
| NAA+NAAG | combination | 26 | - | 2% | 2% |
| Glu+Gln | combination | 27 | - | 12% | 6% |
| Cr+PCr | combination | 27 | - | 0% | 4% |
| GPC+PCho | combination | 16 | - | 4% | 30% |
| Ins+Gly | combination | 27 | - | 4% | 5% |
| Glc+Tau | combination | 13 | - | 10% | 37% |

## WAND (in-vivo, single-site) - multi-region MEGA-PRESS GABA+/Cr reproducibility

Source: `results/quant_wand_megapress/biggaba_reproducibility.csv` and the same file in `govindaraju/`. WAND ses-05 (Cardiff/CUBRIC, Siemens Prisma TE68) reuses the Big GABA Siemens pipeline. One site and four voxels, so the CV of GABA+/Cr has no variance between sites. The two bases have different scales. Cells: median, robust CV (fits of CRLB <= 20%).

| Voxel | n | Kaiser | Govindaraju |
| --- | --- | --- | --- |
| anteriorcingulate | 158 | 0.231, 8.9% (153) | 0.324, 8.2% (153) |
| occipital | 157 | 0.238, 7.3% (148) | 0.339, 7.2% (148) |
| rightauditory | 138 | 0.363, 20.6% (138) | 0.419, 14.3% (138) |
| smleft | 158 | 0.23, 13.2% (116) | 0.317, 14.3% (124) |

## How to read this as a baseline

- **Phantom and fitting challenge:** error against known concentrations. The metric divides each spectrum by its largest metabolite, so the error of NAA is 0 wherever NAA is the largest in both.
- **Big GABA:** the comparison with published GABA+/Cr removes one factor for all vendors, which is fitted to the same vendor means. It tests the pattern across vendors, not the scale.
- **WAND:** one scanner and four regions, so its CV has no variance between sites.
- **QC:** a fit counts when LCModel's CRLB of GABA+ is at most 20%. The fitted values are not limited.
- **Water scale:** absolute values are referenced to creatine for each vendor (`biggaba_water_calibration.csv`).
