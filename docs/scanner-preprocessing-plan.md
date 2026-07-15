# Scanner `.dat` Preprocessing Plan

The scanner-derived LCModel path currently reads Siemens Twix `.dat` files with
`mapvbvd`, combines coils, splits the MEGA-PRESS edit states, averages each
state, and writes OFF and DIFF LCModel `.RAW` files. The reproducible baseline
now uses conjugated RAW export, an explicit `3e8` FID scale, and the benchmark
edit-state mapping `OFF=Ide 1`, `DIFF=Ide 0 - Ide 1`.

The DIFF route is now close to the scanner-export DICOM/CSV performance on phantom series
where archive overlap exists. OFF remains worse on **WS-heavy phantom series**
(E6-E14), even after correcting edit-state mapping. Diagnostics show:

- E1-E4 OFF RAW matches archive well (`corr>0.99`, `residual<0.10`).
- E7/E8 fail archive RAW gates on OFF.
- E6/E14 Twix `.dat` exports correlate poorly with scanner-export DICOM/CSV exports
  (`corr~0.05-0.12` on OFF); see the tri-source diagnostics described in
  [comparison-tiers.md](comparison-tiers.md).

The remaining mismatch is therefore unlikely to be LCModel control-file tuning
alone. The likely missing layer is Twix export fidelity and transient-level
preprocessing before averaging, especially on WS-heavy phantom series.

## Reference Processing Order

The local Osprey/FID-A code indicates the relevant processing stages:

1. combine receiver coils using water/reference data when available;
2. align and average water/reference scans;
3. optionally apply Klose eddy-current correction from the water/reference FID;
4. perform transient-level frequency and phase correction before averaging;
5. downweight or reject unstable transients;
6. use the benchmark ON/OFF order and polarity (`OFF=Ide 1`, `ON=Ide 0`);
7. align edit subspectra to each other;
8. construct DIFF and SUM spectra;
9. write LCModel RAW inputs.

Osprey has a phantom branch, but it should not be copied wholesale for this
benchmark. The reproducible path here should adapt only the defensible parts
needed for these MEGA-PRESS phantom spectra and keep every processing choice
recorded in `meta.json`.

## Supported Profiles

### Legacy scanner profiles (first benchmark matrix)

- `none`: plain transient average.
- `basic-align`: align OFF and ON transients independently before averaging.
- `phantom-megapress`: ECC + registration + rejection + ON-to-OFF alignment.
- `phantom-megapress-no-ecc`: same without ECC.

### Named `.dat` profiles (quantifier handoff)

Canonical source: Siemens `.dat` under `<SERIES>/RAW/`. Each profile writes
LCModel `.RAW` + full provenance in `meta.json`.

- `dat-b0-correct`: per-state frequency/phase alignment (3 iterations) before average.
- `dat-off-only-align`: align OFF transients only; plain-mean ON; no ON-to-OFF registration.
- `dat-water-svd-hybrid`: water coil weights when a reference exists; edit-OFF-aware SVD otherwise.
- `dat-combi-ws`: on `MEGA_Combi_WS*` sequences, applies `dat-off-only-align`; otherwise `dat-b0-correct`.
- `dat-megapress-cleanup`: ECC when a water reference exists, robust registration,
  pair-preserving rejection, ON-to-OFF alignment, and common zero-order phase.

Water-reference pairing: [water-reference-audit.md](water-reference-audit.md).

Run the profile LCModel matrix:

```sh
make run RUN_ID=<run-id>
# or explicitly:
make benchmark-dat-profiles RUN_ID=<run-id>
```

## Validation

Validation should proceed in this order:

1. keep conjugation, `3e8` scaling, and the corrected edit-state mapping fixed;
2. run `none` and the preprocessing profiles on a small representative subset
   including E1, E6, E14, and at least one poor archive-match case;
3. compare generated RAW files with archived RAW files using complex
   correlation, residual norm, and scale ratio;
4. inspect preprocessing diagnostics: frequency shifts, phase shifts, residuals,
   rejected transient counts, ECC status, final ON-to-OFF shift;
5. run LCModel on the same subset and compare against benchmark ground truth;
6. only then run the full 144-spectrum benchmark for the best defended profile.

The archived RAW/control replay remains the paper LCModel reference until the
source `.dat` route reproduces it or a documented preprocessing difference is
identified.
