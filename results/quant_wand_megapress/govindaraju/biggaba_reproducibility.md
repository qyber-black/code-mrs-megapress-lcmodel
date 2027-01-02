# Big GABA - in-vivo MEGA-PRESS reproducibility

GABA+/water is the water-scaled GABA from the edited-difference fit, tissue- and relaxation-corrected per subject where voxel tissue fractions are available (Gasparovic/Osprey; uncalibrated pure-WM WCONC otherwise). GABA+/Cr divides it by total creatine from the co-registered edit-off fit. Statistics pool the **QC-passing** subjects per group (Big GABA reports after excluding failed fits): CRLB <= 20 %SD. The fitted values are not limited. The robust CV is 1.4826 MAD over the median. The last column has the median over all fits, whatever their CRLB.

Subjects: 611, QC-pass 563/611. Exclusions - crlb>20: 48.

## Per vendor / site (QC-passing GABA+ mean +/- std, CV%)

| Grouping | Group | Vendor | n | QC-pass | GABA+/water mean+/-std (CV%) | GABA+/Cr mean+/-std (CV%) | GABA+/Cr median (robust CV%) | all fits: GABA+/Cr median (n) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| site | anteriorcingulate | Siemens | 158 | 153/158 | 4.7 +/- 0.54 (11%) | 0.323 +/- 0.029 (9%) | 0.324 (8%) | 0.322 (158) |
| site | occipital | Siemens | 157 | 148/157 | 5.73 +/- 0.57 (10%) | 0.338 +/- 0.032 (9%) | 0.339 (7%) | 0.337 (157) |
| site | rightauditory | Siemens | 138 | 138/138 | 5.93 +/- 0.7 (12%) | 0.42 +/- 0.061 (15%) | 0.419 (14%) | 0.419 (138) |
| site | smleft | Siemens | 158 | 124/158 | 4.71 +/- 0.96 (20%) | 0.3 +/- 0.063 (21%) | 0.317 (14%) | 0.298 (158) |
| vendor | Siemens | Siemens | 611 | 563/611 | 5.27 +/- 0.9 (17%) | 0.346 +/- 0.065 (19%) | 0.34 (13%) | 0.336 (611) |

## All-metabolite relative concentrations (edit-off fit, per vendor)

Robust **median +/- CV%** of each metabolite relative to total creatine and to NAA, over subjects whose own fit is confident (CRLB <= 20 %SD), with MAD-based outlier rejection so a few wild fits do not inflate a vendor's CV. The edit-off basis is proton-normalised, so the medians are **tissue-molar** (NAA/Cr ~1.3, the physiological value). **`in range`** flags the metab/Cr median against a physiological 3T literature band (a plausibility check, not a Big-GABA-official metric); **`consistent`** flags metab/Cr CV <= 25% (the scale-invariant within-cohort reproducibility, tracking the published Big GABA ~10-20%). GABA+/Cr is scored formally in `biggaba_reference_match.md`.

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| Siemens | NAA | 611 | 1.32 (10%) | 1 (0%) | [ok] | [ok] |
| Siemens | Glu | 606 | 0.75 (12%) | 0.554 (14%) | [ok] | [ok] |
| Siemens | Gln | 526 | 0.187 (22%) | 0.141 (20%) | [ok] | [ok] |
| Siemens | mI | 607 | 0.83 (9%) | 0.627 (15%) | [ok] | [ok] |
| Siemens | GSH | 589 | 0.14 (17%) | 0.103 (22%) | [ok] | [ok] |
| Siemens | GABA | 539 | 0.34 (16%) | 0.25 (16%) | - | [ok] |

## Per-vendor absolute water calibration

The water-scaled edit-off Cr differs between vendors. Each vendor's scale is therefore set so that its median Cr, corrected for the relaxation of creatine, is 8 mM: **factor = accepted tCr / median(cr_off)**, applied to GABA+/water -> `gaba_water_cal` (mM). These values are referenced to creatine and say nothing about the water scale itself. GABA+/Cr is the ratio of the signals, without relaxation correction.

| Vendor | n | median cr_off | factor | calibrated GABA+/water (median, mM) |
| --- | --- | --- | --- | --- |
| Siemens | 563 | 15.29 | 0.5232 | 2.78 |
