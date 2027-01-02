# Approach comparison - edited MEGA-PRESS GABA+

Reasonable approaches (all share the same reconstruction + edit-off fit; only the difference fit changes). Metric: max-normalised MAE of calibrated GABA+/Cr vs the published Big GABA consensus (lower = better); per-vendor calibrated GABA+/Cr with the number of fits of CRLB <= 20% and the CV. The fitted values are not limited. The Kaiser (stiff-kasier) and the Govindaraju basis are both reported in full; the other rows are variants.

| Approach | calibration | max-norm MAE | GE | Philips | Siemens | overall |
| --- | --- | --- | --- | --- | --- | --- |
| **stiff-kasier** | x0.417 | 0.154 | 0.156 (n=67, CV 17%) | 0.109 (n=101, CV 17%) | 0.095 (n=54, CV 22%) | FAIL |
| **stiff-govindaraju** | x0.320 | 0.115 | 0.147 (n=67, CV 14%) | 0.108 (n=101, CV 15%) | 0.101 (n=54, CV 18%) | PASS |
| mm3co-fixedGauss | x0.398 | 0.075 | 0.136 (n=67, CV 22%) | 0.112 (n=101, CV 29%) | 0.103 (n=58, CV 19%) | PASS |
| mm3co-gsoft | x0.402 | 0.083 | 0.140 (n=67, CV 19%) | 0.111 (n=101, CV 19%) | 0.102 (n=58, CV 19%) | PASS |

The MM3co approaches report GABA+ as the sum `GABA+MM30`, so their scale differs from that of the others; each approach has its own calibration factor. Three vendor means and one free factor are a weak test, so a small difference in the MAE does not rank the approaches.
