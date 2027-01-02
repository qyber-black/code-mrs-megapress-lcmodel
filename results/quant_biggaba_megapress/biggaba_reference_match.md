# Big GABA - agreement with the published reference values

Reference: **Mikkelsen et al., Big GABA (NeuroImage 2017) & Big GABA II (2019)**. GABA+/Cr is the **relative** metric we hold ourselves to (a ratio of two LCModel fits - scale-invariant, so unaffected by the per-vendor absolute water scaling). An LCModel edited-difference fit reports GABA+/Cr on a different *absolute* scale from the published Gannet-based values (a known methodological offset), so - matching the repo's max-normalised-MAE philosophy - we remove a **single global calibration factor** and then test the per-vendor pattern and reproducibility (CV).

- **Global calibration factor:** 0.417 (i.e. our scale is ~2.4x the published Gannet scale)
- **Max-normalised MAE (calibrated GABA+/Cr vs published vendor means): 0.154**
- Vendors matching: 2/3 scored  .  **overall: FAIL**

QC: CRLB <= 20 %SD, with no limit on the value of GABA+/Cr. A vendor is *scored* only with >= 8 QC-passing subjects; after calibration it *matches* within +/-2 published SD.

| Vendor | n (QC) | our raw GABA+/Cr +/-SD (CV%) | calibrated | published +/-SD (CV%) | Deltacal (SD) | scored | match |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GE | 67 | 0.374 +/- 0.062 (17%) | 0.156 | 0.123 +/- 0.014 (12%) | +2.4 | yes | [x] |
| Philips | 101 | 0.261 +/- 0.045 (17%) | 0.109 | 0.111 +/- 0.013 (12%) | -0.2 | yes | [ok] |
| Siemens | 54 | 0.227 +/- 0.051 (22%) | 0.095 | 0.116 +/- 0.012 (11%) | -1.8 | yes | [ok] |

The **CV column is the reproducibility metric** (scale-free) and should track the published values directly. Published overall GABA+/Cr: 0.116 +/- 0.014 (cohort CV 12%, within-site 9.5%); GABA+/water reproducibility (Big GABA II): cohort CV 17%, within-site 10%.
