# Approach comparison - WAND MEGA-PRESS (single-site reproducibility)

Per-region GABA+/Cr CV (reproducibility, lower = better) and QC-pass across the reasonable MM-handling approaches. The adopted best is **marked**.

| Approach | occipital | anteriorcingulate | smleft | rightauditory | total QC |
| --- | --- | --- | --- | --- | --- |
| **stiff-kasier** (adopted) | 6.9% (n=151) | 7.2% (n=153) | 6.8% (n=133) | 6.2% (n=60) | 497 |
| stiff-govindaraju | 1.0% (n=4) | 4.2% (n=47) | 4.7% (n=26) | 2.2% (n=4) | 81 |
| mm3co-gsoft | - | 3.8% (n=2) | 0.0% (n=1) | - | 3 |

**Adopted: stiff-baseline.** On WAND, mm3co-gsoft reports GABA+ on the combined `GABA+MM30` (whole-peak) scale - GABA+/Cr ~= 0.52-0.56, which exceeds the 0.4 QC ceiling and collapses QC yield to near zero (the total-QC column). The stiff baseline keeps GABA+/Cr in the physiological QC range (497 pass, CV 6-7 %). MM3co-gsoft would need its QC ceiling re-tuned for the whole-peak scale before it could be a default here.
