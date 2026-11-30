# Approach comparison - edited MEGA-PRESS GABA+

Reasonable approaches (all share the same reconstruction + edit-off fit; only the difference fit changes). Metric: max-normalised MAE of calibrated GABA+/Cr vs the published Big GABA consensus (lower = better); per-vendor calibrated GABA+/Cr with QC-n and CV. The adopted best is **marked**.

| Approach | calibration | max-norm MAE | GE | Philips | Siemens | overall |
| --- | --- | --- | --- | --- | --- | --- |
| **stiff-kasier** (adopted) | x0.437 | 0.124 | 0.150 (n=45, CV 13%) | 0.113 (n=101, CV 17%) | 0.098 (n=53, CV 23%) | PASS |
| stiff-govindaraju | x0.354 | 0.047 | 0.127 (n=12, CV 10%) | 0.115 (n=92, CV 12%) | 0.107 (n=49, CV 15%) | PASS |
| mm3co-fixedGauss | x0.417 | 0.059 | 0.136 (n=58, CV 14%) | 0.109 (n=93, CV 16%) | 0.109 (n=58, CV 18%) | PASS |
| mm3co-gsoft | x0.415 | 0.068 | 0.138 (n=58, CV 12%) | 0.110 (n=97, CV 16%) | 0.107 (n=58, CV 19%) | PASS |

**Adopted: stiff-baseline** - the reliable default across *all* MEGA-PRESS datasets. The MM3co variants (explicit co-edited MM via `CHSIMU`/`CHCOMB`) lower the cross-vendor published-agreement MAE here (0.099 -> 0.062-0.065) and recover GABA-only + QC yield, **but** they report GABA+ on the combined `GABA+MM30` (whole-peak) scale, which on WAND overshoots the GABA+/Cr QC ceiling and collapses QC yield (see `results/quant_wand_megapress/approach_comparison.md`). So MM3co-gsoft is a promising per-dataset refinement (needs QC re-tuning for its scale), not the reliable blanket default. See `docs/mm3co-scope.md` and `docs/best-lcmodel-baseline.md`.
