# Big GABA - in-vivo MEGA-PRESS reproducibility

GABA+/water is the water-scaled GABA from the edited-difference fit, tissue- and relaxation-corrected per subject where voxel tissue fractions are available (Gasparovic/Osprey; uncalibrated pure-WM WCONC otherwise). GABA+/Cr divides it by total creatine from the co-registered edit-off fit. Statistics pool the **QC-passing** subjects per group (Big GABA reports after excluding failed fits): CRLB <= 20 %SD, 0.01 <= GABA+/Cr <= 0.4, 5 <= edit-off Cr <= 25.

Subjects: 611, QC-pass 497/611. Exclusions - cr_off_implausible: 3, crlb>20: 24, gaba_cr_out_of_range: 87.

## Per vendor / site (QC-passing GABA+ mean +/- std, CV%)

| Grouping | Group | Vendor | n | QC-pass | GABA+/water mean+/-std (CV%) | GABA+/Cr mean+/-std (CV%) |
| --- | --- | --- | --- | --- | --- | --- |
| site | anteriorcingulate | Siemens | 158 | 153/158 | 5.04 +/- 0.56 (11%) | 0.299 +/- 0.022 (7%) |
| site | occipital | Siemens | 157 | 151/157 | 6.36 +/- 0.55 (9%) | 0.346 +/- 0.024 (7%) |
| site | rightauditory | Siemens | 138 | 60/138 | 7.72 +/- 0.86 (11%) | 0.366 +/- 0.023 (6%) |
| site | smleft | Siemens | 158 | 133/158 | 5.44 +/- 0.44 (8%) | 0.314 +/- 0.021 (7%) |
| vendor | Siemens | Siemens | 611 | 497/611 | 5.87 +/- 1 (18%) | 0.325 +/- 0.033 (10%) |

## All-metabolite relative concentrations (edit-off fit, per vendor)

Robust **median +/- CV%** of each metabolite relative to total creatine and to NAA, over subjects whose own fit is confident (CRLB <= 20 %SD), with MAD-based outlier rejection so a few wild fits do not inflate a vendor's CV. The edit-off basis is proton-normalised, so the medians are **tissue-molar** (NAA/Cr ~1.3, the physiological value). **`in range`** flags the metab/Cr median against a physiological 3T literature band (a plausibility check, not a Big-GABA-official metric); **`consistent`** flags metab/Cr CV <= 25% (the scale-invariant within-cohort reproducibility, tracking the published Big GABA ~10-20%). GABA+/Cr is scored formally in `biggaba_reference_match.md`.

| Vendor | Metabolite | n | metab/Cr median (CV%) | metab/NAA median (CV%) | in range | consistent |
| --- | --- | --- | --- | --- | --- | --- |
| Siemens | NAA | 467 | 1.06 (13%) | 1 (0%) | [x] | [ok] |
| Siemens | Glu | 97 | 0.838 (16%) | 52.9 (54%) | [ok] | [ok] |
| Siemens | Gln | 293 | 0.542 (10%) | 0.476 (10%) | [x] | [ok] |
| Siemens | mI | 8 | 1.76 (113%) | 10.4 (74%) | [x] | [x] |
| Siemens | GSH | 2 | 0.806 (7%) | - | [x] | [ok] |
| Siemens | GABA | 572 | 0.33 (14%) | 0.305 (11%) | - | [ok] |

## Per-vendor absolute water calibration

The raw water-scaled edit-off Cr carries a per-vendor amplitude offset from the vendor water-reference conventions (Philips ~40x, GE/Siemens ~2x high). The short-TE **PRESS** acquisition reaches the physiological tissue tCr (~8 mM) directly, confirming that is the correct scale, so each vendor's absolute scale is anchored to it (creatine-referenced): **factor = accepted tCr / median(cr_off)**, applied to GABA+/water -> `gaba_water_cal` (mM). GABA+/Cr and the CVs are scale-invariant and unaffected.

| Vendor | n | median cr_off | factor | calibrated GABA+/water (median, mM) |
| --- | --- | --- | --- | --- |
| Siemens | 500 | 17.76 | 0.4504 | 2.56 |
