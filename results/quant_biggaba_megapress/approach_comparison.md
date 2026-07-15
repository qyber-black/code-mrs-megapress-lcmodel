# Approach comparison - edited MEGA-PRESS GABA+

Reasonable approaches (all share the same reconstruction + edit-off fit; only the difference fit changes). Metric: max-normalised MAE of calibrated GABA+/Cr vs the published Big GABA consensus (lower = better); per-vendor calibrated GABA+/Cr with QC-n and CV. The adopted best is **marked**.

| Approach | calibration | max-norm MAE | GE | Philips | Siemens | overall |
| --- | --- | --- | --- | --- | --- | --- |
| **stiff-kasier** (adopted) | x0.418 | 0.099 | 0.143 (n=45, CV 13%) | 0.108 (n=101, CV 17%) | 0.103 (n=26, CV 24%) | PASS |
| stiff-govindaraju | x0.344 | 0.018 | 0.124 (n=12, CV 10%) | 0.112 (n=92, CV 12%) | 0.111 (n=23, CV 16%) | PASS |
| mm3co-fixedGauss | x0.413 | 0.062 | 0.134 (n=58, CV 14%) | 0.108 (n=93, CV 16%) | 0.107 (n=29, CV 19%) | PASS |
| mm3co-gsoft | x0.408 | 0.065 | 0.135 (n=58, CV 12%) | 0.108 (n=97, CV 16%) | 0.107 (n=29, CV 19%) | PASS |

**Adopted: stiff-baseline** - the reliable default across *all* MEGA-PRESS datasets. The MM3co variants (explicit co-edited MM via `CHSIMU`/`CHCOMB`) lower the cross-vendor published-agreement MAE here (0.099 -> 0.062-0.065) and recover GABA-only + QC yield, **but** they report GABA+ on the combined `GABA+MM30` (whole-peak) scale, which on WAND overshoots the GABA+/Cr QC ceiling and collapses QC yield (see `results/quant_wand_megapress/approach_comparison.md`). So MM3co-gsoft is a promising per-dataset refinement (needs QC re-tuning for its scale), not the reliable blanket default. See `docs/mm3co-scope.md` and `docs/best-lcmodel-baseline.md`.
