# Approach comparison - WAND MEGA-PRESS (single-site reproducibility)

Per region: median GABA+/Cr, its robust CV (1.4826 MAD over the median), and the number of fits of CRLB <= 20%. The fitted values are not limited. The Kaiser (stiff-kasier) and the Govindaraju basis are both reported in full; the last row is a variant.

| Approach | occipital | anteriorcingulate | smleft | rightauditory | total QC |
| --- | --- | --- | --- | --- | --- |
| **stiff-kasier** | 0.238, 7.3% (n=148) | 0.231, 8.9% (n=153) | 0.230, 13.2% (n=116) | 0.363, 20.6% (n=138) | 555 |
| **stiff-govindaraju** | 0.339, 7.2% (n=148) | 0.324, 8.2% (n=153) | 0.317, 14.3% (n=124) | 0.419, 14.3% (n=138) | 563 |
| mm3co-gsoft | 0.774, 8.5% (n=154) | 0.693, 9.2% (n=156) | 0.681, 19.1% (n=132) | 0.715, 13.4% (n=138) | 580 |

`mm3co-gsoft` reports GABA+ as the sum `GABA+MM30`, so its values are on another scale.
