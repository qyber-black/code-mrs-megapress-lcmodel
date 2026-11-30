# Big GABA - in-vivo MEGA-PRESS reproducibility

GABA+/water is the water-scaled GABA from the edited-difference fit, tissue- and relaxation-corrected per subject where voxel tissue fractions are available (Gasparovic/Osprey; uncalibrated pure-WM WCONC otherwise). GABA+/Cr divides it by total creatine from the co-registered edit-off fit. Statistics pool the **QC-passing** subjects per group (Big GABA reports after excluding failed fits): CRLB <= 20 %SD, 0.01 <= GABA+/Cr <= 0.4, 5 <= edit-off Cr <= 25.

Subjects: 228, QC-pass 198/228. Exclusions - cr_off_implausible: 1, crlb>20: 6, gaba_cr_out_of_range: 23.

## Per vendor / site (QC-passing GABA+ mean +/- std, CV%)

| Grouping | Group | Vendor | n | QC-pass | GABA+/water mean+/-std (CV%) | GABA+/Cr mean+/-std (CV%) |
| --- | --- | --- | --- | --- | --- | --- |
| site | G1_MP | GE | 7 | 3/7 | 8.76 +/- 0.05 (1%) | 0.381 +/- 0.0077 (2%) |
| site | G4_MP | GE | 12 | 6/12 | 7.19 +/- 0.3 (4%) | 0.367 +/- 0.01 (3%) |
| site | G5_MP | GE | 12 | 8/12 | 6.97 +/- 0.48 (7%) | 0.363 +/- 0.034 (9%) |
| site | G6_MP | GE | 12 | 12/12 | 5.26 +/- 1.1 (20%) | 0.292 +/- 0.044 (15%) |
| site | G7_MP | GE | 12 | 8/12 | 7.56 +/- 0.69 (9%) | 0.361 +/- 0.027 (8%) |
| site | G8_MP | GE | 12 | 8/12 | 7.27 +/- 0.51 (7%) | 0.347 +/- 0.029 (8%) |
| site | P10_MP | Philips | 12 | 12/12 | 3.78 +/- 0.54 (14%) | 0.24 +/- 0.047 (20%) |
| site | P1_MP | Philips | 9 | 9/9 | 3.7 +/- 0.27 (7%) | 0.274 +/- 0.028 (10%) |
| site | P3_MP | Philips | 12 | 12/12 | 3.73 +/- 0.59 (16%) | 0.261 +/- 0.036 (14%) |
| site | P4_MP | Philips | 12 | 12/12 | 3.26 +/- 0.36 (11%) | 0.217 +/- 0.021 (10%) |
| site | P5_MP | Philips | 8 | 8/8 | 3.77 +/- 0.35 (9%) | 0.239 +/- 0.026 (11%) |
| site | P6_MP | Philips | 12 | 12/12 | 4.13 +/- 0.26 (6%) | 0.24 +/- 0.024 (10%) |
| site | P7_MP | Philips | 12 | 12/12 | 4.49 +/- 0.5 (11%) | 0.327 +/- 0.039 (12%) |
| site | P8_MP | Philips | 12 | 12/12 | 3.74 +/- 0.32 (8%) | 0.243 +/- 0.028 (12%) |
| site | P9_MP | Philips | 12 | 12/12 | 3.78 +/- 0.32 (8%) | 0.272 +/- 0.023 (8%) |
| site | S1_MP | Siemens | 12 | 9/12 | 3.57 +/- 1.3 (35%) | 0.247 +/- 0.094 (38%) |
| site | S3_MP | Siemens | 12 | 10/12 | 3.02 +/- 0.41 (14%) | 0.201 +/- 0.029 (15%) |
| site | S5_MP | Siemens | 12 | 11/12 | 3.82 +/- 0.66 (17%) | 0.262 +/- 0.031 (12%) |
| site | S6_MP | Siemens | 12 | 12/12 | 2.95 +/- 0.41 (14%) | 0.223 +/- 0.031 (14%) |
| site | S8_MP | Siemens | 12 | 10/12 | 3.09 +/- 0.29 (9%) | 0.192 +/- 0.018 (9%) |
| vendor | GE | GE | 67 | 45/67 | 6.82 +/- 1.2 (18%) | 0.343 +/- 0.044 (13%) |
| vendor | Philips | Philips | 101 | 101/101 | 3.83 +/- 0.51 (13%) | 0.257 +/- 0.043 (17%) |
| vendor | Siemens | Siemens | 60 | 52/60 | 3.28 +/- 0.73 (22%) | 0.225 +/- 0.052 (23%) |

## All-metabolite relative concentrations (edit-off fit, per vendor)

Robust **median +/- CV%** of each metabolite relative to total creatine and to NAA, over subjects whose own fit is confident (CRLB <= 20 %SD), with MAD-based outlier rejection so a few wild fits do not inflate a vendor's CV. The edit-off basis is proton-normalised, so the medians are **tissue-molar** (NAA/Cr ~1.3, the physiological value). **`in range`** flags the metab/Cr median against a physiological 3T literature band (a plausibility check, not a Big-GABA-official metric); **`consistent`** flags metab/Cr CV <= 25% (the scale-invariant within-cohort reproducibility, tracking the published Big GABA ~10-20%). GABA+/Cr is scored formally in `biggaba_reference_match.md`.

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| GE | NAA | 65 | 1.35 (6%) | 1 (0%) | [ok] | [ok] |
| GE | Glu | 67 | 0.773 (10%) | 0.573 (9%) | [ok] | [ok] |
| GE | Gln | 43 | 0.19 (15%) | 0.143 (14%) | [ok] | [ok] |
| GE | mI | 67 | 0.645 (16%) | 0.479 (17%) | [ok] | [ok] |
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

## Per-vendor absolute water calibration

The raw water-scaled edit-off Cr carries a per-vendor amplitude offset from the vendor water-reference conventions (Philips ~40x, GE/Siemens ~2x high). The short-TE **PRESS** acquisition reaches the physiological tissue tCr (~8 mM) directly, confirming that is the correct scale, so each vendor's absolute scale is anchored to it (creatine-referenced): **factor = accepted tCr / median(cr_off)**, applied to GABA+/water -> `gaba_water_cal` (mM). GABA+/Cr and the CVs are scale-invariant and unaffected.

| Vendor | n | median cr_off | factor | calibrated GABA+/water (median, mM) |
| --- | --- | --- | --- | --- |
| GE | 45 | 19.80 | 0.404 | 2.84 |
| Philips | 101 | 15.07 | 0.5307 | 1.99 |
| Siemens | 53 | 14.61 | 0.5476 | 1.74 |
