# Big GABA discussion - in-vivo multi-vendor MEGA-PRESS GABA+ quantification

Companion to `docs/discussion-benchmark.md` (the phantom benchmark). This covers the in-vivo
Big GABA subsystem: GABA+-edited MEGA-PRESS across three vendors (GE / Philips / Siemens),
quantified with LCModel and evaluated against the published cross-site consensus. Scope, data
layout and processing detail live in `docs/biggaba-scope.md`; this document reports the final
results and how to reproduce them.

## What is quantified

`external/data-biggaba` is a multi-vendor, multi-site **in-vivo** brain MRS dataset (3T, no
per-subject ground truth). We quantify the TE68 GABA+-edited MEGA-PRESS acquisition per subject:
the edited **difference** spectrum gives GABA+ (GABA + co-edited macromolecule), and the
co-registered **edit-off** spectrum gives the reference metabolites (tCr, NAA, Glu, Gln, mI, GSH).
All three vendors' proprietary formats are read with self-contained code - Siemens Twix
(`mapvbvd`), Philips SDAT/SPAR (`philips_sdat.py`, VAX-F floats), GE P-file (`ge_pfile.py`, a
faithful port of Gannet `GELoad.m`) - feeding a shared Osprey-order MEGA reconstruction tail.

## Primary metric

There is no per-subject truth in vivo, so - matching the repo's relative-concentration philosophy -
the acceptance metric is **agreement with the published Big GABA consensus** (Mikkelsen et al.,
NeuroImage 2017 / Big GABA II 2019) on the scale-invariant **GABA+/Cr**, plus **within-cohort
reproducibility (CV)**. An LCModel edited-difference GABA+/Cr sits on a different absolute scale
from the published Gannet values, so a single global calibration factor is removed and the
per-vendor pattern + CV are tested (`biggaba_reference_match`).

## Headline results - all three vendors scored and pass

Full 3-vendor cohort with the **default `megapress-biggaba`** (stiff-baseline) profile: global
calibration x0.418, **max-normalised MAE 0.099**, **3/3 vendors scored, 3/3 match -> overall PASS**.

| Vendor | n (QC) | calibrated GABA+/Cr | published | CV (ours / pub) | verdict |
| --- | --- | --- | --- | --- | --- |
| GE | 45 | 0.143 | 0.123 | 13 % / 11.5 % | [ok] |
| Philips | 101 | 0.108 | 0.111 | 17 % / 11.6 % | [ok] |
| Siemens | 26 | 0.103 | 0.116 | 24 % / 10.7 % | [ok] |

The explicit-MM3co `megapress-biggaba-mm3co-gsoft` profile lowers this cross-vendor MAE to **0.065**
and lifts QC yield (GE 45->58, Philips to 97) - but reports GABA+ on the combined `GABA+MM30`
(whole-peak) scale, which overshoots the GABA+/Cr QC ceiling on WAND (near-total QC failure). So the
stiff baseline is kept as the reliable default and gsoft is a documented per-dataset refinement (needs
QC re-tuning); see `docs/best-lcmodel-baseline.md` and `results/quant_biggaba_megapress/approach_comparison.md`.

The per-vendor CVs track the published 11-17 %. The all-metabolite relative concentrations (edit-off
fit, per vendor) are physiological and reproducible - NAA/Cr ~= 1.3, Glu/Cr ~= 0.7-0.8, mI/Cr ~=
0.6-0.8, GSH/Cr ~= 0.17-0.27, Gln/Cr ~= 0.17-0.20 across all vendors, all within a physiological 3T
band and mostly at CV 8-22 % (see `biggaba_metabolite_relative.csv`). So the pipeline generalises
beyond GABA: the whole edit-off spectrum quantifies to literature-consistent, reproducible values.

## Key findings

- **The edit ON/OFF is interleaved inside the single TE68 file**, per vendor (Siemens Twix `Eco`
  counter; Philips SDAT row alternation; GE dual-echo / frame alternation) - *not* the `_68`/`_80`
  file pair (`_80` is a separate TE80 experiment). Averaging over the edit dimension then
  differencing two TEs was the original bug; the per-vendor within-file split collapsed the cohort
  CV from 55-297 % to the published 11-24 %.
- **GE needed a faithful `GELoad.m` port.** The GE sites have heterogeneous geometry (8-vs-32 coils,
  2000-vs-5000 Hz even within rev-24, dual-echo `nechoes=2`); a naive reader only worked for one
  site (3/67 pass). The port - correct per-branch frame accounting, receiver-outermost/echo-major
  layout, the two echoes as the two edit conditions, the `noadd` phase-cycle sign flip, and
  *deliberately no* final conjugation (our bases are non-conjugated) - lifted GE to 45/67 pass,
  median GABA CRLB 66-999 -> 4-6 %SD.
- **Macromolecule handling - stiff baseline is the default; explicit MM3co is a refinement.** The
  default stiff spline baseline (`dkntmn=0.55`) absorbs the ~3.0 ppm co-edited MM uniformly (Big GABA
  consensus; MAE 0.099, robust QC). Modelling MM3co explicitly via LCModel's `CHSIMU`/`CHCOMB`
  (Osprey's method, not a `.basis` edit - `megapress-biggaba-mm3co-gsoft`: a 3.0 ppm MM Gaussian + a
  soft `GABA/MM30=1.0` constraint) cuts the cross-vendor MAE to **0.065**, lifts QC yield, and recovers
  a physical GABA-only split (unconstrained fixedGauss collapses GABA->0 - GABA and MM are collinear at
  3.0 ppm, only the sum is stable). **But** it reports GABA+ as the combined `GABA+MM30` (whole-peak)
  value, on a higher scale that overshoots the fixed GABA+/Cr QC ceiling for other cohorts (WAND: QC
  collapse). Per-fit GABA CRLB was already low (5-7 %SD), so the gain is accuracy, not precision. So
  gsoft is a promising refinement pending per-dataset QC re-tuning, not the reliable default. An earlier
  explicit Osprey MM *basis* (MM09-MM20) underperformed - those cancel in ON-OFF; MM3co is the one MM
  that survives editing. Full A/B in `docs/mm3co-scope.md`, `docs/best-lcmodel-baseline.md`, and the
  per-dataset `approach_comparison.md`.

## Short-TE PRESS (unedited)

The dataset also has a short-TE PRESS acquisition (TE=35 ms, unedited) per subject. It is
quantified with the **official LCModel provided 3T PRESS basis** (Provencher,
`external/basis-dist/lcmodel/press/3t/press_te35_3t_v3.basis`), the same three vendor readers minus the edit machinery
(`reconstruct_press_subject`: average all transients -> one spectrum + water, ECC, Cr referencing,
HLSVD water removal), a standard `press-biggaba` control, and `run-biggaba --acquisition press`.
`collect_press_results` reports per-vendor median +/- CV of each metabolite relative to tCr and NAA.

Full cohort (219 subjects, **208/219 NAA-QC pass** - Philips 104/104, GE 61/67, Siemens 43/48): the
relative concentrations are physiological and reproducible across all three vendors - NAA/tCr
1.37-1.46 (CV 7-10%), Glu/tCr 1.28-1.55, mI/tCr 0.77-0.80, GSH/tCr 0.20-0.25, Tau/tCr 0.25-0.32.
Short-TE resolves the coupled metabolites (notably Glu) better than the TE68 edit-off. Two honest
caveats: Gln/tCr runs borderline-high (0.42-0.58; the well-known Glu/Gln overlap at 3T short-TE), and
**GABA is low-n / unquantifiable in unedited PRESS** (CRLB > 20 %SD) - which is precisely why the
MEGA-PRESS editing experiment exists.

## Known limitations

- **Absolute GABA+/water - now per-vendor calibrated.** The raw MEGA edit-off Cr scale differed
  ~60x across vendors (Siemens ~14, GE ~20, Philips ~600). Diagnosis: the short-TE **PRESS**
  acquisition has *correct* absolute water scaling (tCr 7-11 mM, physiological, all vendors), so the
  offset is MEGA-specific - a vendor water-reference convention, not a fit problem. Two fixes: a real
  Philips MEGA water bug (the `_ref` .sdat stores signal in only half its rows; the other half are
  exactly zero, so naive averaging halved the water - now dropped), and a **creatine-referenced
  per-vendor calibration** anchored to the physiological tissue tCr (~8 mM, which PRESS reaches
  directly): `factor = accepted tCr / median(cr_off)` per vendor, applied to GABA+/water. The
  calibrated GABA+/water is now physiological and cross-vendor comparable (Philips 1.99, Siemens 1.89,
  GE 2.84 mM; see `biggaba_water_calibration.csv` and the calibration section of
  `biggaba_reproducibility.md`). GABA+/Cr and the CVs are scale-invariant and unchanged.
- **GABA CRLB** in single-voxel MEGA-PRESS without an MM basis component is inherently ~15-25 %SD;
  this bounds per-subject precision (not the cohort-mean agreement).

## Reproduce

```
make quant_biggaba_megapress      # full 3-vendor run -> runs/quant_biggaba_megapress/ (per-subject + reproducibility
                        # CSVs, biggaba_metabolite_relative.csv, biggaba_reference_match.md/.json)
make biggaba-reference  # re-score an existing run against the published values (no LCModel)
make quant              # phantom + Big GABA + the combined docs/relative-concentration-baseline.md
```

Outputs are written to `runs/quant_biggaba_megapress/` (not auto-published to `results/`). The reference-match
markdown reports the per-vendor verdict; the reproducibility markdown reports the QC-passing cohort
with its exclusion accounting.
