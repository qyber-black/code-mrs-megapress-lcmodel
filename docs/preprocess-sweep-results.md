# Preprocess Sweep Results (E1, E6, E14)

Run directory: `runs/preprocess-sweep/preprocess-sweep`

This sweep compares scanner `.dat` preprocessing profiles on series E1, E6, and E14
(34 spectra, 68 LCModel jobs per profile). RAW fidelity is measured against the
preserved archive `raw/` files on the 13 archive rows that match this subset.

## Summary

| Profile | OFF RAW corr | OFF RAW residual | DIFF RAW corr | DIFF RAW residual | OFF GT overall | DIFF GT overall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `none` | 0.9994 | 0.0338 | 0.9812 | 0.1843 | 0.3491 | 0.1163 |
| `basic-align` | 0.9883 | 0.1397 | 0.9319 | 0.3573 | 0.3522 | 0.1160 |
| `phantom-megapress` | 0.7217 | 0.6098 | 0.7529 | 0.6279 | 0.3527 | 0.1173 |
| `phantom-megapress-no-ecc` | 0.9884 | 0.1397 | 0.9318 | 0.3576 | 0.3522 | 0.1163 |

Gate targets (from [comparison-tiers.md](comparison-tiers.md)): complex correlation > 0.95
and relative residual after scale < 0.15.

## Interpretation

- **`none` gives the best OFF RAW match** on this subset (corr 0.999, residual 0.034).
  The richer alignment profiles move scanner RAW *away* from the archived reference,
  suggesting archived RAW was not produced by the current `phantom-megapress` pipeline.
- **Ground-truth LCModel errors are essentially unchanged** across profiles on this
  subset (~0.35 OFF overall, ~0.12 DIFF overall). Preprocessing changes RAW shape
  more than it improves quantification here.
- **DIFF RAW residual remains above gate** (0.18) even for `none`; only 13 archive
  rows match in this subset, so full-benchmark comparison remains necessary.
- **Next step:** run the full 144-spectrum benchmark with `none` as baseline; treat
  `phantom-megapress` as experimental until RAW fidelity vs archive improves.

Reproduce:

```sh
make preprocess-sweep RUN_ID=preprocess-sweep LCMODEL=.cache/lcmodel/bin/lcmodel
```
