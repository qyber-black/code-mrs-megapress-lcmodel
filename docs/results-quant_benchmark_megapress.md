# Benchmark matrix results - `quant_benchmark_megapress`

Generated 2027-01-01 23:58 UTC from [`results/quant_benchmark_megapress/`](../results/quant_benchmark_megapress/).

## Run metadata

- **Run ID:** `quant_benchmark_megapress`
- **LCModel control profile:** `megapress-archive-refined`
- **Published arms:** 10
- **Concentration ground truth:** benchmark `info.json` `concentrations`
- **Spectral reconstruction reference:** archived LCModel RAW where matching archive RAW exists

Errors are **max-normalised mean absolute errors** per spectrum. Lower is better.

Per-spectrum errors include only metabolites with defined values in `concentrations` of `info.json`; undefined metabolites are left blank (unlike the legacy `ground-truth-comparison/` tables in `runs/`, which treat missing truth as zero).

## Key findings

- **Best archive-RAW fidelity (OFF):** `dicom-none` (residual 0.7208, correlation 0.6089, 116 matched spectra).
- **Best archive-RAW fidelity (DIFF):** `dicom-none` (residual 0.1188, correlation 0.9808, 116 matched spectra).
- **Best overall:** `archived-raw` off (MAE 0.1440, 126 matched spectra).
- **DICOM OFF arms cluster tightly** around MAE 0.1685-0.1691; DICOM preprocessing barely moves LCModel accuracy on OFF.
- **DICOM DIFF arms** span MAE 0.1626-0.1652 (spread 0.0026). `dicom-on-to-off-align` is marginally best.
- **Scanner `.dat` OFF is the main failure mode:** `scanner-dat-off-reference` OFF MAE 0.1726 vs DIFF 0.1712 (gap ~= 0.00).
- **WS-heavy phantom series drive scanner OFF errors** (`E11`, `E14`, `E7`, `E6`): `scanner-none` OFF is 1.1x worse than `dicom-none` on `E11` (0.1682 vs 0.1596). Phantom series E1-E4 are much closer across arms.
- **`archived-raw` matches only 126 spectra** with benchmark truth labels (vs 234 for DICOM/scanner arms). Use archive RAW as the spectral-fidelity reference where it exists, and benchmark `info.json` `concentrations` as the concentration ground truth.

## Overall ranking (arm x variant)

| Rank | Arm | Variant | Overall MAE | Matched spectra |
| ---: | --- | --- | ---: | ---: |
| 1 | `archived-raw` | off | 0.1440 | 126 |
| 2 | `dicom-on-to-off-align` | diff | 0.1626 | 234 |
| 3 | `dicom-dicom-realign-full` | diff | 0.1642 | 234 |
| 4 | `dicom-b0-correct` | diff | 0.1652 | 234 |
| 5 | `dicom-none` | diff | 0.1652 | 234 |
| 6 | `archived-raw` | diff | 0.1668 | 126 |
| 7 | `scanner-dat-b0-correct` | diff | 0.1679 | 225 |
| 8 | `scanner-none` | diff | 0.1681 | 225 |
| 9 | `dicom-b0-correct` | off | 0.1685 | 234 |
| 10 | `dicom-none` | off | 0.1685 | 234 |
| 11 | `scanner-none` | off | 0.1691 | 225 |
| 12 | `dicom-on-to-off-align` | off | 0.1691 | 234 |
| 13 | `dicom-dicom-realign-full` | off | 0.1693 | 234 |
| 14 | `scanner-dat-b0-correct` | off | 0.1694 | 225 |
| 15 | `scanner-dat-off-reference` | diff | 0.1712 | 225 |
| 16 | `scanner-dat-pair-diff` | off | 0.1719 | 225 |
| 17 | `scanner-dat-realign-full` | diff | 0.1722 | 225 |
| 18 | `scanner-dat-off-reference` | off | 0.1726 | 225 |
| 19 | `scanner-dat-realign-full` | off | 0.1726 | 225 |
| 20 | `scanner-dat-pair-diff` | diff | 0.1979 | 225 |

## Per-metabolite highlights

| Metabolite | Best arm | Best MAE | Worst arm | Worst MAE |
| --- | --- | ---: | --- | ---: |
| Cr | `archived-raw` | 0.0912 | `dicom-on-to-off-align` | 0.1264 |
| GABA | `dicom-on-to-off-align` | 0.1760 | `scanner-dat-pair-diff` | 0.2638 |
| Gln | `archived-raw` | 0.0946 | `scanner-dat-pair-diff` | 0.1628 |
| Glu | `archived-raw` | 0.3687 | `scanner-dat-pair-diff` | 0.4561 |
| NAA | `archived-raw` | 0.0028 | `dicom-dicom-realign-full` | 0.0719 |

## Per-series error drivers

Highest overall MAE arms per benchmark series (top 3 per series):

### E1

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `archived-raw` | diff | `archived` | 0.0657 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.0472 |
| `scanner-none` | diff | `none` | 0.0455 |

### E10

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5092 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5092 |
| `scanner-dat-realign-full` | off | `dat-realign-full` | 0.5092 |

### E11

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-b0-correct` | diff | `b0-correct` | 0.2154 |
| `dicom-none` | diff | `none` | 0.2154 |
| `dicom-on-to-off-align` | diff | `on-to-off-align` | 0.2122 |

### E12a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | off | `dicom-realign-full` | 0.2203 |
| `dicom-b0-correct` | off | `b0-correct` | 0.1773 |
| `dicom-none` | off | `none` | 0.1773 |

### E12b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-on-to-off-align` | off | `on-to-off-align` | 0.2066 |
| `dicom-dicom-realign-full` | off | `dicom-realign-full` | 0.1964 |
| `dicom-b0-correct` | off | `b0-correct` | 0.1947 |

### E13

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2606 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2354 |
| `dicom-b0-correct` | diff | `b0-correct` | 0.2349 |

### E14

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.1555 |
| `dicom-on-to-off-align` | diff | `on-to-off-align` | 0.1507 |
| `scanner-none` | diff | `none` | 0.1473 |

### E15

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2875 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2516 |
| `dicom-on-to-off-align` | diff | `on-to-off-align` | 0.2474 |

### E16

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2448 |
| `scanner-none` | diff | `none` | 0.1980 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.1962 |

### E2

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `archived-raw` | diff | `archived` | 0.1181 |
| `scanner-none` | off | `none` | 0.1078 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.1073 |

### E3

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.1849 |
| `archived-raw` | diff | `archived` | 0.1735 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.1683 |

### E4a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2103 |
| `archived-raw` | diff | `archived` | 0.1684 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.1564 |

### E4b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2220 |
| `archived-raw` | diff | `archived` | 0.1833 |
| `dicom-b0-correct` | diff | `b0-correct` | 0.1644 |

### E4c

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2108 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.1836 |
| `scanner-dat-realign-full` | off | `dat-realign-full` | 0.1836 |

### E4d

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.1938 |
| `archived-raw` | diff | `archived` | 0.1794 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.1444 |

### E5a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.1866 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.1865 |
| `scanner-dat-realign-full` | off | `dat-realign-full` | 0.1865 |

### E5b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.1853 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.1853 |
| `scanner-dat-realign-full` | off | `dat-realign-full` | 0.1853 |

### E6

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `archived-raw` | diff | `archived` | 0.2085 |
| `archived-raw` | off | `archived` | 0.1932 |
| `scanner-none` | off | `none` | 0.1929 |

### E7

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `archived-raw` | diff | `archived` | 0.3023 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2889 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2885 |

### E8

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `archived-raw` | diff | `archived` | 0.1711 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.1618 |
| `dicom-b0-correct` | diff | `b0-correct` | 0.1588 |

### E9a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2059 |
| `scanner-none` | off | `none` | 0.2002 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.1995 |

### E9b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2568 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2370 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2369 |

## Per-metabolite scanner_dat vs DICOM gaps (DIFF)

Using `scanner_dat`/`dat-b0-correct` vs `dicom`/`b0-correct` where available.

### E1

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.1066 | 0.1057 | +0.0009 |
| NAA | 0.0000 | 0.0000 | +0.0000 |

### E10

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.1351 | 0.1159 | +0.0192 |
| NAA | 0.0848 | 0.0879 | -0.0031 |
| Gln | 0.7440 | 0.7500 | -0.0060 |
| Glu | 0.5583 | 0.5727 | -0.0144 |

### E11

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Glu | 0.5242 | 0.5347 | -0.0105 |
| Gln | 0.0952 | 0.1128 | -0.0176 |
| GABA | 0.1990 | 0.2177 | -0.0187 |

### E12a

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.0313 | 0.0146 | +0.0166 |
| Gln | 0.0000 | 0.0277 | -0.0277 |
| Glu | 0.0000 | 0.1269 | -0.1269 |
| NAA | 0.0000 | 0.1461 | -0.1461 |

### E12b

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.0189 | 0.0179 | +0.0010 |
| Glu | 0.1230 | 0.1234 | -0.0004 |
| Gln | 0.0202 | 0.0235 | -0.0033 |
| NAA | 0.1273 | 0.1373 | -0.0100 |

### E13

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| NAA | 0.0344 | 0.0344 | +0.0000 |
| GABA | 0.2343 | 0.2498 | -0.0155 |
| Gln | 0.1580 | 0.1802 | -0.0222 |
| Glu | 0.4189 | 0.4754 | -0.0565 |

### E14

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.3085 | 0.2903 | +0.0181 |
| GABA | 0.2075 | 0.2028 | +0.0047 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.0683 | 0.0703 | -0.0019 |

### E15

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.0822 | 0.0580 | +0.0242 |
| Gln | 0.1014 | 0.0942 | +0.0072 |
| NAA | 0.0225 | 0.0225 | +0.0000 |
| Glu | 0.7565 | 0.7951 | -0.0387 |

### E16

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.3014 | 0.2911 | +0.0103 |
| GABA | 0.3174 | 0.3122 | +0.0052 |
| Gln | 0.1541 | 0.1492 | +0.0049 |
| NAA | 0.0088 | 0.0088 | +0.0000 |

### E2

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.2313 | 0.2142 | +0.0172 |
| NAA | 0.0000 | 0.0000 | +0.0000 |

### E3

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.0709 | 0.0631 | +0.0078 |
| GABA | 0.2188 | 0.2146 | +0.0042 |
| Glu | 0.3082 | 0.3075 | +0.0007 |
| NAA | 0.0000 | 0.0000 | +0.0000 |

### E4a

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.3327 | 0.2881 | +0.0446 |
| Gln | 0.1152 | 0.1105 | +0.0047 |
| GABA | 0.1209 | 0.1178 | +0.0031 |
| NAA | 0.0000 | 0.0000 | +0.0000 |

### E4b

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.1465 | 0.1371 | +0.0094 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| GABA | 0.1485 | 0.1563 | -0.0078 |
| Glu | 0.3093 | 0.3649 | -0.0557 |

### E4c

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.1008 | 0.0450 | +0.0558 |
| Glu | 0.2894 | 0.2650 | +0.0244 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.1218 | 0.1258 | -0.0040 |

### E4d

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.1042 | 0.0776 | +0.0266 |
| Glu | 0.3093 | 0.2951 | +0.0142 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.1330 | 0.1346 | -0.0016 |

### E5a

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.1076 | 0.0819 | +0.0257 |
| GABA | 0.1237 | 0.1194 | +0.0043 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Glu | 0.1906 | 0.2170 | -0.0263 |

### E5b

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.0513 | 0.0344 | +0.0168 |
| GABA | 0.1175 | 0.1082 | +0.0093 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Glu | 0.1390 | 0.1466 | -0.0076 |

### E6

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.0708 | 0.0697 | +0.0011 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Glu | 0.4519 | 0.4586 | -0.0067 |
| GABA | 0.2245 | 0.2316 | -0.0071 |

### E7

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.1280 | 0.1167 | +0.0113 |
| Glu | 0.6584 | 0.6494 | +0.0090 |
| GABA | 0.3421 | 0.3342 | +0.0079 |
| NAA | 0.0223 | 0.0223 | +0.0000 |

### E8

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.1270 | 0.1320 | -0.0050 |
| GABA | 0.1465 | 0.1523 | -0.0058 |
| Glu | 0.3467 | 0.3529 | -0.0062 |

### E9a

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.4045 | 0.3815 | +0.0231 |
| NAA | 0.0659 | 0.0659 | +0.0000 |
| GABA | 0.1401 | 0.1473 | -0.0072 |
| Gln | 0.1677 | 0.1837 | -0.0159 |

### E9b

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.4441 | 0.4418 | +0.0023 |
| Gln | 0.2525 | 0.2514 | +0.0011 |
| NAA | 0.0754 | 0.0754 | +0.0000 |
| GABA | 0.1627 | 0.1691 | -0.0064 |

## Published artifacts

- [`manifest.json`](../results/quant_benchmark_megapress/manifest.json)
- [`benchmark_mae_summary.csv`](../results/quant_benchmark_megapress/benchmark_mae_summary.csv)
- [`reconstruction_selection_summary.csv`](../results/quant_benchmark_megapress/reconstruction_selection_summary.csv)
- [`archive_raw_fidelity_summary.csv`](../results/quant_benchmark_megapress/archive_raw_fidelity_summary.csv)
- [`metabolite_mae_by_series.csv`](../results/quant_benchmark_megapress/metabolite_mae_by_series.csv)
- Per-arm wide CSVs under [`variants/`](../results/quant_benchmark_megapress/variants/)

## Interpretation notes

- Primary LCModel inputs are scanner-export spectra and Siemens `.dat` reconstructions; MRSNet is not a benchmark-matrix source.
- Scanner `.dat` OFF spectra are typically worse than DIFF because edit-state export and preprocessing affect OFF more strongly.
- Archive RAW is the primary spectral-fidelity reference where it exists; it is still not the concentration ground truth.
