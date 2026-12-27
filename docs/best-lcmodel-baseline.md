# Best LCModel baseline - best option per dataset, and the concentrations it achieves

The reliable, publishable summary: for each dataset we ran the *reasonable* LCModel options
(published as `approach_comparison.md` in each `results/quant_*` dir) and report **what works best,
why, and the best concentration result achievable**. This is the baseline the NN work is measured
against. Primary metric throughout: **max-normalised concentration MAE** - on raw concentrations
where the scale is common (phantom), and on the scale-invariant **metab/tCr ratio** (or GABA+/Cr)
where each acquisition has its own scale (Big GABA, WAND, fitting challenge).

`runs/` holds the per-subject LCModel computation (git-ignored, temporary); `results/` holds the
committed summaries + the approach comparisons.

## Summary - best option and headline result per dataset

| Dataset | Sequence | Best (reliable) option | Key metric | Headline result |
| --- | --- | --- | --- | --- |
| Phantom benchmark | MEGA-PRESS | per-metabolite best source (`quant_config`) | max-norm MAE vs known | reproducible DICOM/`.dat`: GABA 0.18/0.20, Glu 0.38/0.40; archived-raw tighter on singlets (not bit-reproducible) |
| Big GABA | MEGA-PRESS | **`megapress-biggaba`** (stiff baseline) | max-norm MAE vs published GABA+/Cr | **0.124**, 3/3 vendors match |
| Big GABA | short-TE PRESS | `press-biggaba` | metab/tCr median +/- CV | NAA/tCr 1.37-1.45, Glu 1.28-1.41 |
| Fitting challenge | PRESS (synthetic) | `fitchallenge-press` | max-norm MAE on metab/tCr | core **0.184** (NAA 4% rel-err) |
| WAND | MEGA-PRESS | **`megapress-biggaba`** (stiff baseline) | GABA+/Cr CV (single-site) | **CV 6-7%** / region |

## Phantom benchmark - ground-truth accuracy (in-vitro)

**Option that wins: the best reconstruction source *per metabolite*, baked per series by
`select-quant-config`** (`results/quant_benchmark_megapress/` has the full sourcexpreprocess arms).
Reported **per source** because reproducibility differs - **DICOM** and **scanner-`.dat`** regenerate
end-to-end from the scanner data (fully reproducible), whereas **archived-raw** replays preserved
LCModel RAW and is *not* bit-reproducible (LCModel-version drift), so it is a historical reference.
Best per-source concentration accuracy (max-normalised MAE); see `docs/quantification-results.md` for
the full DIFF/OFF per-source tables.

| Metabolite | DICOM DIFF | scanner-`.dat` DIFF | archived-raw DIFF\* |
| --- | --- | --- | --- |
| NAA | 0.025 | 0.021 | 0.003 |
| GABA | **0.182** | 0.197 | 0.251 |
| Glu | 0.382 | 0.397 | 0.402 |
| Gln | 0.138 | 0.126 | 0.095 |

\*archived-raw not bit-reproducible. On the **edited GABA** (the target), reproducible DICOM (0.182)
is best of all three; archived-raw only leads on the clean singlets (NAA/Cr). So the reproducible
DICOM / scanner-`.dat` results are the ones to publish.

## Big GABA - MEGA-PRESS GABA+ (in-vivo, cross-vendor)

**Approaches compared** (`results/quant_biggaba_megapress/approach_comparison.md` + the per-spectrum
`predicted_concentrations.csv`; all share the reconstruction + edit-off fit). Two dimensions: the
**difference basis** (kasier vs govindaraju) and the **MM handling** (stiff baseline vs explicit-MM3co
fixedGauss vs `-gsoft` = fixedGauss + soft `GABA/MM30` prior).

| Approach | published-agreement MAE | QC-scored n (GE/Phil/Sie) | note |
| --- | --- | --- | --- |
| **stiff-baseline, kasier (adopted)** | **0.124** | 45 / 101 / 53 | robust QC, works on all datasets |
| stiff-baseline, **govindaraju** | **0.047** | **12** / 92 / 49 | closest per vendor, but low GE yield |
| mm3co-fixedGauss, kasier | 0.060 | 59 / 93 / 58 | GABA-only collapses (collinear) |
| mm3co-gsoft, kasier | 0.069 | 59 / 97 / 58 | recovers GABA-only + Philips yield |

**Two levers, two tradeoffs - and why stiff/kasier is the reliable default:**
- **Basis (kasier vs govindaraju):** the govindaraju difference basis reproduces the published
  per-vendor pattern almost exactly (GE 0.127 vs pub 0.123, Philips 0.115 vs 0.111, Siemens 0.107 vs
  0.116 -> MAE **0.047**) - but rejects most GE subjects (n 45->12), so it trades agreement for yield.
  On single-site WAND the two bases are *identical* (same CV and yield), so the tradeoff is a
  cross-vendor effect. **Decision: kasier stays the default, govindaraju is kept as the documented
  alternative** - the GE QC-yield drop (45->12) outweighs the agreement gain for a general-purpose
  baseline. The per-variant `predicted_concentrations.csv` + `approach_comparison.md` make the tradeoff
  explicit so it can be revisited per study.
- **MM handling (gsoft):** genuinely lowers the cross-vendor MAE (0.124 -> 0.069) and lifts QC yield,
  but reports GABA+ as the combined **`GABA+MM30`** (whole-peak) value on a higher scale that overshoots
  the fixed GABA+/Cr QC ceiling on WAND (QC collapse, ~3/611) - needs per-dataset QC re-tuning.

The stiff-baseline / kasier default is physiologically consistent and robustly QC-gated across *all*
MEGA-PRESS datasets; the other levers are documented refinements with the tradeoffs above.

**Best concentration result (adopted stiff baseline) - calibrated GABA+/Cr vs published Big GABA**
(x0.437 single global scale removed; CVs are the scale-free reproducibility):

| Vendor | n | our GABA+/Cr (calibrated) | published | our CV / pub CV | match |
| --- | --- | --- | --- | --- | --- |
| GE | 45 | 0.150 | 0.123 | 13 % / 11.5 % | [ok] |
| Philips | 101 | 0.113 | 0.111 | 17 % / 11.6 % | [ok] |
| Siemens | 53 | 0.098 | 0.116 | 23 % / 10.7 % | [ok] |

(With the gsoft refinement, GE/Philips/Siemens yield rises to 59/97/58 and the MAE drops to 0.069 - the better
*Big-GABA-only* result, at the cost of the WAND-QC caveat above.)

## Big GABA - short-TE PRESS (in-vivo, unedited)

**Best option: `press-biggaba`** (standard PRESS fit, official LCModel 3T PRESS basis, default
flexible baseline). Metab/tCr medians (+/- CV), physiological and reproducible across vendors:

| Metabolite | GE | Philips | Siemens |
| --- | --- | --- | --- |
| NAA/tCr | 1.42 (6%) | 1.37 (7%) | 1.45 (10%) |
| Glu/tCr | 1.41 (12%) | 1.35 (10%) | 1.28 (10%) |
| Gln/tCr | 0.43 (22%) | 0.42 (19%) | 0.57 (25%) |
| Tau/tCr | 0.27 (18%) | 0.29 (17%) | 0.25 (22%) |

GABA is not reliably quantifiable unedited (n = 11-27). Only reasonable approach - the official basis;
no profile A/B applies.

## Fitting challenge - synthetic ground-truth PRESS

**Best option: `fitchallenge-press`** (the challenge's own basis, standard PRESS). **Core max-normalised
MAE 0.184** (GABA, Gln, Glu, NAA on metab/tCr). Per-metabolite median relative error: NAA 4 %, Glu
11 %, Gln 17 %, GABA 15 %; combinations excellent (NAA+NAAG 2 %). Small/coupled metabolites reach
15-80 %, matching the published challenge difficulty. Max-norm MAE keeps residual outlier sensitivity,
so the robust median relative error is reported alongside. Only reasonable approach - the provided
basis; no profile A/B applies.

## WAND - single-site MEGA-PRESS reproducibility

**Best option: `megapress-biggaba`** (stiff baseline - same as Big GABA). The gsoft refinement
collapses QC here (whole-peak GABA+/Cr overshoots the 0.4 ceiling -> 3/611 pass), so the stiff baseline
is the only viable default (`results/quant_wand_megapress/approach_comparison.md`). Single-site,
single-scanner reproducibility:

| Voxel | n | QC-pass | GABA+/Cr CV |
| --- | --- | --- | --- |
| occipital | 157 | 151 | 6.9 % |
| anterior-cingulate | 158 | 153 | 7.2 % |
| sensorimotor-left | 158 | 133 | 6.8 % |
| right-auditory | 138 | 60 | 6.2 % |

CV 6-7 % is below Big GABA's published within-site 9.5 % (expected without cross-site variance);
occipital carries the highest GABA; right-auditory is low-yield (acquisition difficulty, not pipeline).

## Recommended configuration (the reliable baseline to publish)

- **Edited MEGA-PRESS GABA+ (Big GABA, WAND):** `megapress-biggaba` (stiff baseline) - robust QC and
  physiologically consistent across all datasets. `megapress-biggaba-mm3co-gsoft` is a documented
  refinement that improves Big GABA's cross-vendor agreement (MAE 0.069) and GABA-only interpretability,
  but needs a per-dataset QC re-tuning for its whole-peak GABA+ scale before it can be a default.
- **Short-TE PRESS (Big GABA):** `press-biggaba` with the official 3T PRESS basis.
- **Synthetic PRESS (fitting challenge):** `fitchallenge-press` with the provided basis.
- **Phantom:** the per-metabolite best-source `quant_config`.
- **Metric:** max-normalised MAE - on raw concentrations for the common-scale phantom, on metab/tCr
  (or GABA+/Cr) for the independent-scale in-vivo/synthetic sets; report the robust median relative
  error alongside where blow-ups are possible.
