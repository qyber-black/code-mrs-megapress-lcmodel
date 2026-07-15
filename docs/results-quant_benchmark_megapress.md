# Benchmark matrix results - `quant_benchmark_megapress`

Generated 2026-07-15 06:18 UTC from [`results/quant_benchmark_megapress/`](../results/quant_benchmark_megapress/).

## Run metadata

- **Run ID:** `quant_benchmark_megapress`
- **LCModel control profile:** `megapress-archive-refined`
- **Published arms:** 10
- **Concentration ground truth:** benchmark `info.json` `concentrations`
- **Spectral reconstruction reference:** archived LCModel RAW where matching archive RAW exists

Errors are **max-normalised mean absolute errors** per spectrum. Lower is better.

Per-spectrum errors include only metabolites with defined values in `concentrations.json`; undefined metabolites are left blank (unlike the legacy `ground-truth-comparison/` tables in `runs/`, which treat missing truth as zero).

## Key findings

- **Best archive-RAW fidelity (OFF):** `dicom-none` (residual 0.7208, correlation 0.6089, 116 matched spectra).
- **Best archive-RAW fidelity (DIFF):** `dicom-none` (residual 0.2865, correlation 0.9285, 116 matched spectra).
- **Best overall:** `archived-raw` off (MAE 0.1440, 126 matched spectra).
- **DICOM OFF arms cluster tightly** around MAE 0.1732-0.1738; DICOM preprocessing barely moves LCModel accuracy on OFF.
- **DICOM DIFF arms** span MAE 0.1689-0.1726 (spread 0.0037). `dicom-on-to-off-align` is marginally best.
- **Scanner `.dat` OFF is the main failure mode:** `scanner-dat-pair-diff` OFF MAE 0.3571 vs DIFF 0.3315 (gap ~= 0.03).
- **WS-heavy phantom series drive scanner OFF errors** (`E6`, `E14`, `E11`, `E7`): `scanner-none` OFF is 1.8x worse than `dicom-none` on `E6` (0.3484 vs 0.1916). Phantom series E1-E4 are much closer across arms.
- **`archived-raw` matches only 126 spectra** with benchmark truth labels (vs 230 for DICOM/scanner arms). Use archive RAW as the spectral-fidelity reference where it exists, and benchmark `info.json` `concentrations` as the concentration ground truth.

## Overall ranking (arm x variant)

| Rank | Arm | Variant | Overall MAE | Matched spectra |
| ---: | --- | --- | ---: | ---: |
| 1 | `archived-raw` | off | 0.1440 | 126 |
| 2 | `archived-raw` | diff | 0.1668 | 126 |
| 3 | `dicom-none` | diff | 0.1689 | 230 |
| 4 | `dicom-on-to-off-align` | diff | 0.1699 | 230 |
| 5 | `scanner-none` | diff | 0.1723 | 225 |
| 6 | `dicom-b0-correct` | diff | 0.1726 | 230 |
| 7 | `dicom-b0-correct` | off | 0.1732 | 230 |
| 8 | `dicom-on-to-off-align` | off | 0.1738 | 230 |
| 9 | `dicom-none` | off | 0.1738 | 230 |
| 10 | `scanner-dat-b0-correct` | diff | 0.1763 | 225 |
| 11 | `dicom-dicom-realign-full` | off | 0.1796 | 230 |
| 12 | `scanner-none` | off | 0.1805 | 224 |
| 13 | `scanner-dat-realign-full` | off | 0.1845 | 224 |
| 14 | `scanner-dat-off-reference` | diff | 0.2407 | 225 |
| 15 | `scanner-dat-realign-full` | diff | 0.2485 | 225 |
| 16 | `dicom-dicom-realign-full` | diff | 0.2791 | 229 |
| 17 | `scanner-dat-pair-diff` | diff | 0.3315 | 225 |
| 18 | `scanner-dat-off-reference` | off | 0.3489 | 225 |
| 19 | `scanner-dat-b0-correct` | off | 0.3530 | 225 |
| 20 | `scanner-dat-pair-diff` | off | 0.3571 | 225 |

## Per-metabolite highlights

| Metabolite | Best arm | Best MAE | Worst arm | Worst MAE |
| --- | --- | ---: | --- | ---: |
| Cr | `archived-raw` | 0.0912 | `scanner-dat-pair-diff` | 0.3099 |
| GABA | `dicom-none` | 0.1825 | `scanner-dat-pair-diff` | 0.3929 |
| Gln | `archived-raw` | 0.0946 | `scanner-dat-pair-diff` | 0.2786 |
| Glu | `archived-raw` | 0.3687 | `scanner-dat-pair-diff` | 0.6830 |
| NAA | `archived-raw` | 0.0028 | `scanner-dat-pair-diff` | 0.5423 |

## Per-series error drivers

Highest overall MAE arms per benchmark series (top 3 per series):

### E1

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.1081 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.0796 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.0795 |

### E10

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.6151 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5299 |
| `scanner-dat-realign-full` | off | `dat-realign-full` | 0.5086 |

### E11

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5274 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5181 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.4753 |

### E12a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | off | `dicom-realign-full` | 0.3392 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.3265 |
| `dicom-b0-correct` | off | `b0-correct` | 0.2617 |

### E12b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.4585 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.4250 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.4240 |

### E13

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5088 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.4727 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.4644 |

### E14

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5226 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5222 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5165 |

### E15

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.4217 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.4205 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.4145 |

### E16

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5752 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5750 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5732 |

### E2

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.1459 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.1269 |
| `archived-raw` | diff | `archived` | 0.1181 |

### E3

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2705 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2462 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2279 |

### E4a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2548 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2480 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2361 |

### E4b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2789 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2695 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2405 |

### E4c

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2403 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2371 |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.2259 |

### E4d

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2195 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2184 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2025 |

### E5a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.3326 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2396 |
| `scanner-dat-realign-full` | diff | `dat-realign-full` | 0.2395 |

### E5b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.3103 |
| `dicom-dicom-realign-full` | diff | `dicom-realign-full` | 0.2768 |
| `scanner-dat-off-reference` | diff | `dat-off-reference` | 0.2246 |

### E6

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-pair-diff` | diff | `dat-pair-diff` | 0.5867 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5351 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5336 |

### E7

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.6367 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.6040 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5790 |

### E8

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5652 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5525 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5117 |

### E9a

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.5009 |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.4808 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.4668 |

### E9b

| Arm | Variant | Preprocess | Series MAE |
| --- | --- | --- | ---: |
| `scanner-dat-b0-correct` | off | `dat-b0-correct` | 0.5637 |
| `scanner-dat-pair-diff` | off | `dat-pair-diff` | 0.5465 |
| `scanner-dat-off-reference` | off | `dat-off-reference` | 0.4944 |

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
| Glu | 0.5243 | 0.5347 | -0.0104 |
| Gln | 0.0952 | 0.1128 | -0.0176 |
| GABA | 0.1990 | 0.2177 | -0.0187 |

### E12a

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.0313 | 0.0153 | +0.0159 |
| NAA | 0.0000 | 0.1566 | -0.1566 |
| Gln | 0.0000 | 0.1827 | -0.1827 |
| Glu | 0.0000 | 0.2844 | -0.2844 |

### E12b

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.2156 | 0.2160 | -0.0004 |
| GABA | 0.1187 | 0.1194 | -0.0007 |
| Gln | 0.1720 | 0.1757 | -0.0037 |
| NAA | 0.2014 | 0.2114 | -0.0100 |

### E13

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| NAA | 0.0344 | 0.0344 | +0.0000 |
| GABA | 0.2343 | 0.2498 | -0.0155 |
| Gln | 0.1580 | 0.1802 | -0.0222 |
| Glu | 0.4188 | 0.4754 | -0.0565 |

### E14

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Glu | 0.3083 | 0.2903 | +0.0180 |
| GABA | 0.2074 | 0.2028 | +0.0046 |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.0684 | 0.0703 | -0.0018 |

### E15

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| GABA | 0.0826 | 0.0580 | +0.0246 |
| Gln | 0.1015 | 0.0942 | +0.0073 |
| NAA | 0.0225 | 0.0225 | +0.0000 |
| Glu | 0.7566 | 0.7951 | -0.0385 |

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
| GABA | 0.4100 | 0.2316 | +0.1784 |
| Glu | 0.6009 | 0.4586 | +0.1423 |
| Gln | 0.1158 | 0.0697 | +0.0461 |
| NAA | 0.0000 | 0.0000 | +0.0000 |

### E7

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| Gln | 0.1279 | 0.1167 | +0.0113 |
| Glu | 0.6586 | 0.6494 | +0.0092 |
| GABA | 0.3420 | 0.3342 | +0.0078 |
| NAA | 0.0223 | 0.0223 | +0.0000 |

### E8

| Metabolite | scanner_dat MAE | dicom MAE | Gap (scanner - dicom) |
| --- | ---: | ---: | ---: |
| NAA | 0.0000 | 0.0000 | +0.0000 |
| Gln | 0.1270 | 0.1320 | -0.0050 |
| GABA | 0.1466 | 0.1523 | -0.0057 |
| Glu | 0.3470 | 0.3529 | -0.0059 |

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
| Gln | 0.2525 | 0.2514 | +0.0012 |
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
