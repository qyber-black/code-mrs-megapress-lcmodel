# ISMRM 2016 fitting-challenge - ground-truth PRESS quantification

LCModel fit of the 28 synthetic short-TE PRESS datasets (`external/data-fitchallenge`, provided basis), scored against the published concentrations.

- **max-norm MAE** is the metric of the phantoms: fit and truth of each spectrum are divided by their largest metabolite (of Cr+PCr, GABA, Gln, Glu and NAA). All fits count.
- **median rel err** is the median of the relative error of metab/tCr over the fits with CRLB <= 50%.
- **across datasets** divides metab/tCr by its maximum over the datasets, with the same limit of the CRLB. A single failed fit sets this scale, so it is no measure of the typical error.

**Max-normalised MAE over 28 spectra and the five metabolites: 0.089** (median over spectra 0.058; largest 0.323, dataset 28).

| Metabolite | tier | n (CRLB) | max-norm MAE | median rel err | across datasets | median CRLB |
| --- | --- | --- | --- | --- | --- | --- |
| Cr | core | 24 | 0.0738 | 18% | 0.3991 | 19% |
| GABA | core | 5 | 0.0325 | 15% | 0.1671 | 32% |
| Gln | core | 20 | 0.1526 | 17% | 0.0323 | 21% |
| Glu | core | 27 | 0.1055 | 11% | 0.4593 | 6% |
| NAA | core | 26 | 0.0789 | 4% | 0.0781 | 4% |
| Ins | extended | 24 | - | 8% | 0.5082 | 12% |
| GSH | extended | 16 | - | 23% | 0.1579 | 26% |
| NAAG | extended | 20 | - | 42% | 0.4304 | 19% |
| Tau | extended | 15 | - | 11% | 0.0930 | 41% |
| Asp | extended | 16 | - | 21% | 0.1346 | 39% |
| Asc | extended | 4 | - | 14% | 0.1923 | 41% |
| PCr | extended | 26 | - | 22% | 0.1988 | 20% |
| GPC | extended | 13 | - | 38% | 0.1197 | 29% |
| PCho | extended | 7 | - | 32% | 0.1085 | 28% |
| sIns | extended | 16 | - | 17% | 0.3945 | 31% |
| Lac | extended | 7 | - | 30% | 0.1838 | 27% |
| Ala | extended | 10 | - | 19% | 0.0127 | 36% |
| Glc | extended | 12 | - | 23% | 0.3504 | 40% |
| Gly | extended | 10 | - | 17% | 0.1285 | 34% |
| PE | extended | 15 | - | 80% | 0.6095 | 29% |
| NAA+NAAG | combination | 26 | - | 2% | 0.5441 | 2% |
| Glu+Gln | combination | 27 | - | 12% | 0.2130 | 6% |
| Cr+PCr | combination | 27 | - | 0% | 0.0000 | 4% |
| GPC+PCho | combination | 16 | - | 4% | 0.0563 | 30% |
| Ins+Gly | combination | 27 | - | 4% | 0.5076 | 5% |
| Glc+Tau | combination | 13 | - | 10% | 0.0969 | 37% |
