# Benchmark Overview - `quant_benchmark_megapress`

Generated 2027-01-01 23:58 UTC from [`results/quant_benchmark_megapress/overview_table.csv`](../results/quant_benchmark_megapress/overview_table.csv).

This table links three layers for each arm: input source and preprocessing, spectral reconstruction fidelity against archived LCModel RAW where available, and concentration performance against benchmark relative concentrations.
The primary input sources are scanner-processed DICOM and Siemens `.dat`; archived RAW is retained as a historical LCModel replay/reference, not as a primary source.

Lower concentration MAE and RAW residual are better. Higher complex correlation is better. The comparison-grid metrics repeat the spectral comparison after max-magnitude normalisation and interpolation to a shared frequency grid.

## Key Conclusions

- **Best OFF concentration:** `archived-raw` (MAE 0.1440, 126 spectra).
- **Closest OFF reconstruction to archive RAW:** `dicom-none` (RAW residual 0.7208, correlation 0.6089).
- **OFF concentration and spectral fidelity select different arms:** `archived-raw` is best against benchmark concentrations, while `dicom-none` is closest to archived RAW.
- **Best DIFF concentration:** `dicom-on-to-off-align` (MAE 0.1626, 234 spectra).
- **Closest DIFF reconstruction to archive RAW:** `dicom-none` (RAW residual 0.1188, correlation 0.9808).
- **DIFF concentration and spectral fidelity select different arms:** `dicom-on-to-off-align` is best against benchmark concentrations, while `dicom-none` is closest to archived RAW.
- **Scanner `.dat` remains asymmetric:** best OFF MAE is 0.1691 (`scanner-none`), while best DIFF MAE is 0.1679 (`scanner-dat-b0-correct`).

## Source Summary

| Variant | Source | Best concentration MAE | Worst concentration MAE | Arms |
| --- | --- | ---: | ---: | ---: |
| diff | archived_raw | 0.1668 | 0.1668 | 1 |
| diff | scanner .dat reconstruction | 0.1679 | 0.1979 | 5 |
| diff | scanner export | 0.1626 | 0.1652 | 4 |
| off | archived_raw | 0.1440 | 0.1440 | 1 |
| off | scanner .dat reconstruction | 0.1691 | 0.1726 | 5 |
| off | scanner export | 0.1685 | 0.1693 | 4 |

## OFF Overview

| Rank | Arm | Source | Preprocess | Conc. MAE | Conc. n | RAW rank | RAW resid. | RAW corr. | Grid resid. | Grid corr. | RAW n |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `archived-raw` | archived_raw | `archived` | 0.1440 | 126 |  |  |  |  |  |  |
| 2 | `dicom-b0-correct` | scanner export | `b0-correct` | 0.1685 | 234 |  |  |  |  |  |  |
| 3 | `dicom-none` | scanner export | `none` | 0.1685 | 234 | 1 | 0.7208 | 0.6089 | 0.7208 | 0.6089 | 116 |
| 4 | `scanner-none` | scanner .dat reconstruction | `none` | 0.1691 | 225 | 2 | 0.9914 | 0.0896 | 0.9913 | 0.0907 | 115 |
| 5 | `dicom-on-to-off-align` | scanner export | `on-to-off-align` | 0.1691 | 234 |  |  |  |  |  |  |
| 6 | `dicom-dicom-realign-full` | scanner export | `dicom-realign-full` | 0.1693 | 234 |  |  |  |  |  |  |
| 7 | `scanner-dat-b0-correct` | scanner .dat reconstruction | `dat-b0-correct` | 0.1694 | 225 |  |  |  |  |  |  |
| 8 | `scanner-dat-pair-diff` | scanner .dat reconstruction | `dat-pair-diff` | 0.1719 | 225 |  |  |  |  |  |  |
| 9 | `scanner-dat-off-reference` | scanner .dat reconstruction | `dat-off-reference` | 0.1726 | 225 |  |  |  |  |  |  |
| 10 | `scanner-dat-realign-full` | scanner .dat reconstruction | `dat-realign-full` | 0.1726 | 225 |  |  |  |  |  |  |

| Arm | vs DICOM resid. | vs DICOM corr. | vs scanner-none resid. | vs scanner-none corr. |
| --- | ---: | ---: | ---: | ---: |
| `archived-raw` | 0.7421 | 0.5722 | 0.9920 | 0.0851 |
| `dicom-b0-correct` | 0.0000 | 1.0000 | 0.9853 | 0.1280 |
| `dicom-none` |  |  | 0.9853 | 0.1280 |
| `scanner-none` | 0.9853 | 0.1280 |  |  |
| `dicom-on-to-off-align` | 0.0000 | 1.0000 | 0.9853 | 0.1280 |
| `dicom-dicom-realign-full` | 0.9749 | 0.1584 | 0.4686 | 0.8340 |
| `scanner-dat-b0-correct` | 0.9854 | 0.1271 | 0.3526 | 0.9102 |
| `scanner-dat-pair-diff` | 0.9823 | 0.1344 | 0.4554 | 0.8523 |
| `scanner-dat-off-reference` | 0.9823 | 0.1344 | 0.4630 | 0.8418 |
| `scanner-dat-realign-full` | 0.9823 | 0.1344 | 0.4630 | 0.8418 |

## DIFF Overview

| Rank | Arm | Source | Preprocess | Conc. MAE | Conc. n | RAW rank | RAW resid. | RAW corr. | Grid resid. | Grid corr. | RAW n |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `dicom-on-to-off-align` | scanner export | `on-to-off-align` | 0.1626 | 234 |  |  |  |  |  |  |
| 2 | `dicom-dicom-realign-full` | scanner export | `dicom-realign-full` | 0.1642 | 234 |  |  |  |  |  |  |
| 3 | `dicom-b0-correct` | scanner export | `b0-correct` | 0.1652 | 234 |  |  |  |  |  |  |
| 4 | `dicom-none` | scanner export | `none` | 0.1652 | 234 | 1 | 0.1188 | 0.9808 | 0.1188 | 0.9808 | 116 |
| 5 | `archived-raw` | archived_raw | `archived` | 0.1668 | 126 |  |  |  |  |  |  |
| 6 | `scanner-dat-b0-correct` | scanner .dat reconstruction | `dat-b0-correct` | 0.1679 | 225 |  |  |  |  |  |  |
| 7 | `scanner-none` | scanner .dat reconstruction | `none` | 0.1681 | 225 | 2 | 0.9806 | 0.1518 | 0.9805 | 0.1533 | 115 |
| 8 | `scanner-dat-off-reference` | scanner .dat reconstruction | `dat-off-reference` | 0.1712 | 225 |  |  |  |  |  |  |
| 9 | `scanner-dat-realign-full` | scanner .dat reconstruction | `dat-realign-full` | 0.1722 | 225 |  |  |  |  |  |  |
| 10 | `scanner-dat-pair-diff` | scanner .dat reconstruction | `dat-pair-diff` | 0.1979 | 225 |  |  |  |  |  |  |

| Arm | vs DICOM resid. | vs DICOM corr. | vs scanner-none resid. | vs scanner-none corr. |
| --- | ---: | ---: | ---: | ---: |
| `dicom-on-to-off-align` | 0.2669 | 0.9440 | 0.9850 | 0.1320 |
| `dicom-dicom-realign-full` | 0.9779 | 0.1536 | 0.4504 | 0.8468 |
| `dicom-b0-correct` | 0.0000 | 1.0000 | 0.9844 | 0.1346 |
| `dicom-none` |  |  | 0.9844 | 0.1346 |
| `archived-raw` | 0.1139 | 0.9822 | 0.9795 | 0.1609 |
| `scanner-dat-b0-correct` | 0.9844 | 0.1351 | 0.5119 | 0.8268 |
| `scanner-none` | 0.9844 | 0.1346 |  |  |
| `scanner-dat-off-reference` | 0.9839 | 0.1370 | 0.5783 | 0.7774 |
| `scanner-dat-realign-full` | 0.9838 | 0.1375 | 0.5757 | 0.7787 |
| `scanner-dat-pair-diff` | 0.9882 | 0.1179 | 0.6584 | 0.6919 |

## Artifacts

- [`overview_table.csv`](../results/quant_benchmark_megapress/overview_table.csv)
- [`reconstruction_selection_summary.csv`](../results/quant_benchmark_megapress/reconstruction_selection_summary.csv)
- [`archive_raw_fidelity_summary.csv`](../results/quant_benchmark_megapress/archive_raw_fidelity_summary.csv)
- [`benchmark_mae_summary.csv`](../results/quant_benchmark_megapress/benchmark_mae_summary.csv)
- [`pairwise_raw_summary.csv`](../results/quant_benchmark_megapress/pairwise_raw_summary.csv)
- [`pairwise_raw_comparison.csv`](../results/quant_benchmark_megapress/pairwise_raw_comparison.csv)
