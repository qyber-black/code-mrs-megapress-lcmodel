# Benchmark concentration MAE (max-normalised)

Primary metric: max-normalised concentration mean absolute error (nMAE) vs benchmark
`info.json` `concentrations`. Lower is better. Errors reported as mean +/- std with a
normal-approximation 95% CI on the mean.

NAA is the largest metabolite of most spectra and of their truth, so its error is then
exactly 0 by the normalisation; the other metabolites carry the information.

## Fixed arms on the same spectra

Each arm is one reconstruction for all series, on the spectra that all DICOM and scanner
arms have. This is the figure to compare another method with.

| Arm | Variant | Series | Spectra | Mean over series | Mean over spectra |
| --- | --- | ---: | ---: | ---: | ---: |
| `archived-raw` | diff | 12 | 125 | 0.1631 | 0.167 |
| `dicom-b0-correct` | diff | 22 | 225 | 0.1622 | 0.1682 |
| `dicom-dicom-realign-full` | diff | 22 | 225 | 0.1606 | 0.1671 |
| `dicom-none` | diff | 22 | 225 | 0.1622 | 0.1682 |
| `dicom-on-to-off-align` | diff | 22 | 225 | 0.1589 | 0.1654 |
| `scanner-dat-b0-correct` | diff | 22 | 225 | 0.1619 | 0.1679 |
| `scanner-dat-off-reference` | diff | 22 | 225 | 0.1656 | 0.1712 |
| `scanner-dat-pair-diff` | diff | 22 | 225 | 0.1935 | 0.1979 |
| `scanner-dat-realign-full` | diff | 22 | 225 | 0.1667 | 0.1722 |
| `scanner-none` | diff | 22 | 225 | 0.1621 | 0.1681 |
| `archived-raw` | off | 12 | 125 | 0.1434 | 0.1438 |
| `dicom-b0-correct` | off | 22 | 225 | 0.1683 | 0.1675 |
| `dicom-dicom-realign-full` | off | 22 | 225 | 0.1824 | 0.168 |
| `dicom-none` | off | 22 | 225 | 0.1683 | 0.1675 |
| `dicom-on-to-off-align` | off | 22 | 225 | 0.169 | 0.168 |
| `scanner-dat-b0-correct` | off | 22 | 225 | 0.1703 | 0.1694 |
| `scanner-dat-off-reference` | off | 22 | 225 | 0.1748 | 0.1726 |
| `scanner-dat-pair-diff` | off | 22 | 225 | 0.1733 | 0.1719 |
| `scanner-dat-realign-full` | off | 22 | 225 | 0.1748 | 0.1726 |
| `scanner-none` | off | 22 | 225 | 0.1696 | 0.1691 |

## Best arm per series (best case)

The arm of lowest error in each series, among those with all its spectra. It is chosen on
the spectra it is scored on, so the mean is a best case. With leave-one-out, the arm for
each spectrum is chosen on the others of its series.

| Variant | Series | Best case: mean (median) | Leave-one-out: mean (median) | Chosen sources |
| --- | ---: | ---: | ---: | --- |
| diff | 22 | 0.1586 (0.1426) | 0.1617 (0.1435) | dicom:12;scanner_dat:10 |
| off | 22 | 0.1707 (0.1621) | 0.1724 (0.1655) | archived_raw:4;dicom:14;scanner_dat:4 |

## Per-metabolite nMAE across series (reference arms)

Pooled over all spectra (mean +/- std, 95% CI) and as the mean/std of per-series nMAE.

| Arm | Variant | Metabolite | Pooled nMAE +/- std | 95% CI | Series mean +/- std | n |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `dicom-none` | diff | GABA | 0.1768 +/- 0.1449 | [0.1577, 0.1958] | 0.1537 +/- 0.0873 | 222 |
| `dicom-none` | diff | Gln | 0.1283 +/- 0.1343 | [0.1099, 0.1467] | 0.1424 +/- 0.1537 | 205 |
| `dicom-none` | diff | Glu | 0.3797 +/- 0.2222 | [0.3492, 0.4101] | 0.3689 +/- 0.1754 | 205 |
| `dicom-none` | diff | NAA | 0.0236 +/- 0.0687 | [0.0147, 0.0324] | 0.0273 +/- 0.0457 | 234 |
| `dicom-none` | off | Cr | 0.1242 +/- 0.1594 | [0.1037, 0.1447] | 0.1402 +/- 0.137 | 232 |
| `dicom-none` | off | GABA | 0.2372 +/- 0.1647 | [0.2155, 0.2589] | 0.2212 +/- 0.0811 | 222 |
| `dicom-none` | off | Gln | 0.119 +/- 0.0992 | [0.1054, 0.1325] | 0.1088 +/- 0.0602 | 205 |
| `dicom-none` | off | Glu | 0.3873 +/- 0.2375 | [0.3547, 0.4198] | 0.3958 +/- 0.1979 | 205 |
| `dicom-none` | off | NAA | 0.0685 +/- 0.1844 | [0.0449, 0.0922] | 0.0931 +/- 0.2041 | 234 |
| `dicom-none` | off | Tau | 0.1113 +/- 0.1345 | [0.0736, 0.1489] | 0.085 +/- 0.0834 | 49 |
| `dicom-none` | off | mI | 0.0947 +/- 0.1331 | [0.0574, 0.1319] | 0.0866 +/- 0.039 | 49 |
| `scanner-none` | diff | GABA | 0.1871 +/- 0.1425 | [0.1679, 0.2062] | 0.1593 +/- 0.0805 | 213 |
| `scanner-none` | diff | Gln | 0.1315 +/- 0.1342 | [0.1127, 0.1502] | 0.1416 +/- 0.1527 | 196 |
| `scanner-none` | diff | Glu | 0.3875 +/- 0.214 | [0.3575, 0.4174] | 0.3602 +/- 0.1806 | 196 |
| `scanner-none` | diff | NAA | 0.0182 +/- 0.0584 | [0.0106, 0.0258] | 0.02 +/- 0.0358 | 225 |
| `scanner-none` | off | Cr | 0.0942 +/- 0.1125 | [0.0794, 0.109] | 0.1067 +/- 0.1061 | 223 |
| `scanner-none` | off | GABA | 0.2625 +/- 0.1685 | [0.2399, 0.2851] | 0.2334 +/- 0.0925 | 213 |
| `scanner-none` | off | Gln | 0.1226 +/- 0.0981 | [0.1089, 0.1363] | 0.1061 +/- 0.0628 | 196 |
| `scanner-none` | off | Glu | 0.4098 +/- 0.2201 | [0.379, 0.4406] | 0.4005 +/- 0.2117 | 196 |
| `scanner-none` | off | NAA | 0.0398 +/- 0.1373 | [0.0218, 0.0577] | 0.0587 +/- 0.1762 | 225 |
| `scanner-none` | off | Tau | 0.1287 +/- 0.1395 | [0.086, 0.1714] | 0.0792 +/- 0.0939 | 41 |
| `scanner-none` | off | mI | 0.094 +/- 0.0971 | [0.0642, 0.1237] | 0.0834 +/- 0.0383 | 41 |
| `archived-raw` | diff | GABA | 0.2512 +/- 0.1802 | [0.2184, 0.284] | 0.2332 +/- 0.0731 | 116 |
| `archived-raw` | diff | Gln | 0.0946 +/- 0.0502 | [0.0846, 0.1046] | 0.0976 +/- 0.0355 | 97 |
| `archived-raw` | diff | Glu | 0.4015 +/- 0.1765 | [0.3663, 0.4366] | 0.377 +/- 0.1407 | 97 |
| `archived-raw` | diff | NAA | 0.0028 +/- 0.0198 | [-0.0006, 0.0063] | 0.0019 +/- 0.0064 | 126 |
| `archived-raw` | off | Cr | 0.0912 +/- 0.0896 | [0.0755, 0.107] | 0.0966 +/- 0.0856 | 124 |
| `archived-raw` | off | GABA | 0.2488 +/- 0.1711 | [0.2177, 0.28] | 0.2324 +/- 0.0848 | 116 |
| `archived-raw` | off | Gln | 0.1002 +/- 0.0463 | [0.091, 0.1095] | 0.096 +/- 0.0413 | 97 |
| `archived-raw` | off | Glu | 0.3687 +/- 0.1541 | [0.3381, 0.3994] | 0.3513 +/- 0.1069 | 97 |
| `archived-raw` | off | NAA | 0.0028 +/- 0.0198 | [-0.0006, 0.0063] | 0.0019 +/- 0.0064 | 126 |
