# MM3co difference-basis scope - the Big GABA GABA-CRLB lever

Scope + plan for adding an explicit **co-edited macromolecule at 3.0 ppm (MM3co)** to the Big GABA
MEGA-PRESS difference fit, so LCModel separates GABA from the overlapping MM instead of a stiff
spline baseline absorbing it - the co-edited-MM GABA-CRLB lever. **Implemented and compared** (see the
A/B below, `docs/best-lcmodel-baseline.md`, and each `results/quant_*_megapress/approach_comparison.md`);
a variant of the two fits that are reported in full. Companion to
`docs/biggaba-scope.md` (which describes the default stiff-baseline MM handling).

## Why

In the current `megapress-biggaba` control profile the vendor difference basis has **no MM template**,
so a stiff spline baseline (`dkntmn=0.55`) absorbs the ~3.0 ppm macromolecule uniformly (the Big GABA
consensus substitute). The baseline then takes up signal that an MM shape would describe. An explicit
MM3co basis function lets LCModel model GABA and MM separately and lowers the GABA CRLB.

## The physics - MM3co is NOT the MM09-MM20 set (why the earlier attempt failed)

A prior attempt added Osprey's standard MM/lipid set (`MM09, MM12, MM14, MM17, MM20`) as basis
components (`MEGAPRESS_difference_Siemens_3T_osprey-mm.basis`). It **underperformed and was dropped**:
those are *edit-OFF* macromolecules that largely **cancel in ON-OFF**, so they add free parameters
without explaining difference-spectrum signal.

**MM3co is the one MM that does not cancel.** The 1.9 ppm editing pulse co-inverts a macromolecular
resonance whose coupled partner sits at ~3.0 ppm; that partner survives the ON-OFF subtraction and
overlaps GABA at 3.0 ppm. This is exactly why the difference peak is called **GABA+ = GABA + MM3co**.
Modelling this single co-edited Gaussian is the correct, targeted fix.

## The approach - LCModel `CHSIMU`, not a basis-FID injection

Osprey's LCModel path (`local/osprey/fit/code/osp_fitInitialise.m`, lines ~610-635) does **not** append
an FID block to the `.basis`. It has LCModel synthesise the MM3co Gaussian at fit time via the
**`CHSIMU`** control parameter, plus `CHCOMB`/`CHRATO` for the GABA+ combination and constraints. That
is a *control-file* change - the same mechanism our `controls.py` already uses (`sptype`, `dkntmn`,
`nsimul`) - and it sidesteps the LCModel `.basis` binary/namelist format entirely. **This is the
recommended route** (Approach A). Injecting a synthesised MM3co FID into the `.basis` (Approach B) is
more work, more risk, and not what Osprey does.

Our control writer emits `name=value` per option, so the indexed array keys are expressible directly by
encoding the index in the name, e.g. `("chsimu(1)", "'...'")`, `("chcomb(6)", "'GABA+MM30'")`.

### Exact parameters (ported from Osprey, difference variant)

`FWHMcoMM3 = 14 Hz`; convert to ppm per vendor as `FWHM_ppm = 14 / HZPPPM`:
Siemens 123.26 -> 0.114, GE 128.0 -> 0.109, Philips 127.78 -> 0.110 (~= 0.11 ppm).

Osprey exposes four `coMM3` models; the two worth trying:

- **`3to2MM` (Osprey default)** - one two-peak simulated MM tied 3:2 between 0.915 and 3.0 ppm:
  ```
  chsimu(1)='MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3. @ 3.0 FWHM= <FWHM_ppm> AMP= 2.'
  ```
- **`fixedGauss`** - a single free Gaussian at 3.0 ppm, with GABA+ reported as the combination:
  ```
  chsimu(1)='MM30 @ 3.0 +- .02 FWHM= .085 < <FWHM_ppm> +- .35 AMP= 2.'
  chcomb(6)='GABA+MM30'
  ```
  Optional soft constraints: `1to1GABAsoft` adds `chrato(1)='GABA/MM30 = 1.0 +- .1'`;
  `3to2MMsoft` adds `chrato(1)='MM30/MM09 = 0.66 +- .2'`.

`NSIMUL` must be set so LCModel includes the custom simulated component(s) and does not *also* append its
built-in MM set - mirror Osprey's NSIMUL/CHSIMU pairing (the existing `megapress-biggaba-mm` profile
already uses `nsimul=0` to suppress the built-in set; here NSIMUL counts the CHSIMU entries).

## Result

`results/quant_biggaba_megapress/approach_comparison.md` and
`results/quant_wand_megapress/approach_comparison.md` compare both models with the fits without it. `controls.py` has
the profiles `megapress-biggaba-mm3co` and `megapress-biggaba-mm3co-gsoft`, and `refit-megapress` applies them
to an existing run. GABA+ is then the sum `GABA+MM30`.

## Risks / notes

- **Collinearity** at 3.0 ppm is the main risk; the soft `chrato` constraints exist precisely for it.
- **Per-vendor HZPPPM** must be used for `FWHM_ppm` (GE/Philips ~= 128/127.8, Siemens 123.26).
- This changes **GABA CRLB / per-subject precision**, not necessarily the cohort-mean agreement - so the
  deliverable framing stays "lower CRLB at equal cohort accuracy."
- Licensing: the CHSIMU/CHCOMB/CHRATO strings are a faithful port of Osprey (`osp_fitInitialise.m`,
  GPL/BSD per Osprey) - credit Osprey in the profile comment; our profile wiring is AGPL-3.0-or-later.
