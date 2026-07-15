# ISMRM 2016 fitting-challenge - ground-truth PRESS quantification

LCModel fit of the 28 synthetic short-TE PRESS datasets (`external/data-fitchallenge`, provided basis), scored against the published ground-truth concentrations. Primary metric (as elsewhere in the repo): **max-normalised concentration MAE** per metabolite. Each synthetic dataset has an *independent* absolute scale (per-dataset water scaling), so - exactly as Big GABA does with GABA+/Cr - the MAE is taken on the scale-invariant **metab/tCr ratio** (raw-concentration max-norm cannot rescale 28 independent scales). Fits are CRLB-gated (<= 50%) to drop the deliberate blow-ups on the hard datasets; the median tCr-referenced relative error is reported alongside as an interpretable %.

**Core-metabolite mean max-normalised MAE: 0.184** (GABA, Gln, Glu, NAA on metab/tCr).

| Metabolite | tier | n scored | max-norm MAE | median rel err | median CRLB |
| --- | --- | --- | --- | --- | --- |
| Cr | core | 24 | 0.3991 | 18% | 19% |
| GABA | core | 5 | 0.1671 | 15% | 32% |
| Gln | core | 20 | 0.0323 | 17% | 21% |
| Glu | core | 27 | 0.4593 | 11% | 6% |
| NAA | core | 26 | 0.0781 | 4% | 4% |
| Ins | extended | 24 | 0.5082 | 8% | 12% |
| GSH | extended | 16 | 0.1579 | 23% | 26% |
| NAAG | extended | 20 | 0.4304 | 42% | 19% |
| Tau | extended | 15 | 0.0930 | 11% | 41% |
| Asp | extended | 16 | 0.1346 | 21% | 39% |
| Asc | extended | 4 | 0.1923 | 14% | 41% |
| PCr | extended | 26 | 0.1988 | 22% | 20% |
| GPC | extended | 13 | 0.1197 | 38% | 29% |
| PCho | extended | 7 | 0.1085 | 32% | 28% |
| sIns | extended | 16 | 0.3945 | 17% | 31% |
| Lac | extended | 7 | 0.1838 | 30% | 27% |
| Ala | extended | 10 | 0.0127 | 19% | 36% |
| Glc | extended | 12 | 0.3504 | 23% | 40% |
| Gly | extended | 10 | 0.1285 | 17% | 34% |
| PE | extended | 15 | 0.6095 | 80% | 29% |
| NAA+NAAG | combination | 26 | 0.5441 | 2% | 2% |
| Glu+Gln | combination | 27 | 0.2130 | 12% | 6% |
| Cr+PCr | combination | 27 | 0.0000 | 0% | 4% |
| Ins+Gly | combination | 27 | 0.5076 | 4% | 5% |
