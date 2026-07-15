# Benchmark concentration MAE (max-normalised)

Primary metric: max-normalised concentration mean absolute error (nMAE) vs benchmark
`info.json` `concentrations`. Lower is better. Errors reported as mean +/- std with a
normal-approximation 95% CI on the mean.

## Selected result (best source per series)

| Variant | Series | Mean nMAE | Median nMAE | Winning source counts |
| --- | ---: | ---: | ---: | --- |
| diff | 22 | 0.1562 | 0.1494 | dicom:13;scanner_dat:9 |
| off | 22 | 0.1673 | 0.1627 | archived_raw:4;dicom:15;scanner_dat:3 |

## Per-metabolite nMAE across series (reference arms)

Pooled over all spectra (mean +/- std, 95% CI) and as the mean/std of per-series nMAE.

| Arm | Variant | Metabolite | Pooled nMAE +/- std | 95% CI | Series mean +/- std | n |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `dicom-none` | diff | GABA | 0.1825 +/- 0.1532 | [0.1621, 0.2028] | 0.1566 +/- 0.083 | 218 |
| `dicom-none` | diff | Gln | 0.1382 +/- 0.1566 | [0.1166, 0.1599] | 0.1549 +/- 0.149 | 201 |
| `dicom-none` | diff | Glu | 0.382 +/- 0.2203 | [0.3515, 0.4124] | 0.3696 +/- 0.1658 | 201 |
| `dicom-none` | diff | NAA | 0.0246 +/- 0.0781 | [0.0145, 0.0347] | 0.0312 +/- 0.057 | 230 |
| `dicom-none` | off | Cr | 0.1257 +/- 0.1571 | [0.1054, 0.1461] | 0.1514 +/- 0.1613 | 228 |
| `dicom-none` | off | GABA | 0.2441 +/- 0.1708 | [0.2214, 0.2668] | 0.2269 +/- 0.0732 | 218 |
| `dicom-none` | off | Gln | 0.1307 +/- 0.1268 | [0.1132, 0.1483] | 0.1232 +/- 0.0587 | 201 |
| `dicom-none` | off | Glu | 0.4012 +/- 0.2357 | [0.3686, 0.4338] | 0.4098 +/- 0.1887 | 201 |
| `dicom-none` | off | NAA | 0.0655 +/- 0.1826 | [0.0419, 0.0891] | 0.0973 +/- 0.2113 | 230 |
| `dicom-none` | off | Tau | 0.1264 +/- 0.1393 | [0.0857, 0.1671] | 0.0974 +/- 0.0716 | 45 |
| `dicom-none` | off | mI | 0.1232 +/- 0.1474 | [0.0801, 0.1662] | 0.1226 +/- 0.0467 | 45 |
| `scanner-none` | diff | GABA | 0.1971 +/- 0.1685 | [0.1745, 0.2197] | 0.1712 +/- 0.091 | 213 |
| `scanner-none` | diff | Gln | 0.1261 +/- 0.1145 | [0.1101, 0.1421] | 0.1248 +/- 0.059 | 196 |
| `scanner-none` | diff | Glu | 0.398 +/- 0.2303 | [0.3657, 0.4302] | 0.3713 +/- 0.182 | 196 |
| `scanner-none` | diff | NAA | 0.0247 +/- 0.0901 | [0.0129, 0.0364] | 0.0306 +/- 0.0659 | 225 |
| `scanner-none` | off | Cr | 0.1024 +/- 0.1309 | [0.0852, 0.1197] | 0.1151 +/- 0.1216 | 222 |
| `scanner-none` | off | GABA | 0.2664 +/- 0.1774 | [0.2425, 0.2902] | 0.2364 +/- 0.0887 | 212 |
| `scanner-none` | off | Gln | 0.1445 +/- 0.1438 | [0.1243, 0.1647] | 0.1355 +/- 0.0993 | 195 |
| `scanner-none` | off | Glu | 0.4361 +/- 0.2335 | [0.4033, 0.4689] | 0.4233 +/- 0.2156 | 195 |
| `scanner-none` | off | NAA | 0.0501 +/- 0.1688 | [0.028, 0.0722] | 0.0613 +/- 0.1305 | 224 |
| `scanner-none` | off | Tau | 0.1332 +/- 0.1387 | [0.0908, 0.1756] | 0.086 +/- 0.085 | 41 |
| `scanner-none` | off | mI | 0.1036 +/- 0.1039 | [0.0718, 0.1354] | 0.0932 +/- 0.0238 | 41 |
| `archived-raw` | diff | GABA | 0.2512 +/- 0.1802 | [0.2184, 0.284] | 0.2332 +/- 0.0731 | 116 |
| `archived-raw` | diff | Gln | 0.0946 +/- 0.0502 | [0.0846, 0.1046] | 0.0976 +/- 0.0355 | 97 |
| `archived-raw` | diff | Glu | 0.4015 +/- 0.1765 | [0.3663, 0.4366] | 0.377 +/- 0.1407 | 97 |
| `archived-raw` | diff | NAA | 0.0028 +/- 0.0198 | [-0.0006, 0.0063] | 0.0019 +/- 0.0064 | 126 |
| `archived-raw` | off | Cr | 0.0912 +/- 0.0896 | [0.0755, 0.107] | 0.0966 +/- 0.0856 | 124 |
| `archived-raw` | off | GABA | 0.2488 +/- 0.1711 | [0.2177, 0.28] | 0.2324 +/- 0.0848 | 116 |
| `archived-raw` | off | Gln | 0.1002 +/- 0.0463 | [0.091, 0.1095] | 0.096 +/- 0.0413 | 97 |
| `archived-raw` | off | Glu | 0.3687 +/- 0.1541 | [0.3381, 0.3994] | 0.3513 +/- 0.1069 | 97 |
| `archived-raw` | off | NAA | 0.0028 +/- 0.0198 | [-0.0006, 0.0063] | 0.0019 +/- 0.0064 | 126 |
