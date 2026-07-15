# Benchmark Overview - `quant_benchmark_megapress`

Generated 2026-07-15 06:18 UTC from [`results/quant_benchmark_megapress/overview_table.csv`](../results/quant_benchmark_megapress/overview_table.csv).

This table links three layers for each arm: input source and preprocessing, spectral reconstruction fidelity against archived LCModel RAW where available, and concentration performance against benchmark relative concentrations.
The primary input sources are scanner-processed DICOM and Siemens `.dat`; archived RAW is retained as a historical LCModel replay/reference, not as a primary source.

Lower concentration MAE and RAW residual are better. Higher complex correlation is better. The comparison-grid metrics repeat the spectral comparison after max-magnitude normalisation and interpolation to a shared frequency grid.

## Key Conclusions

- **Best OFF concentration:** `archived-raw` (MAE 0.1440, 126 spectra).
- **Closest OFF reconstruction to archive RAW:** `dicom-none` (RAW residual 0.7208, correlation 0.6089).
- **OFF concentration and spectral fidelity select different arms:** `archived-raw` is best against benchmark concentrations, while `dicom-none` is closest to archived RAW.
- **Best DIFF concentration:** `archived-raw` (MAE 0.1668, 126 spectra).
- **Closest DIFF reconstruction to archive RAW:** `dicom-none` (RAW residual 0.2865, correlation 0.9285).
- **DIFF concentration and spectral fidelity select different arms:** `archived-raw` is best against benchmark concentrations, while `dicom-none` is closest to archived RAW.
- **Scanner `.dat` remains asymmetric:** best OFF MAE is 0.1805 (`scanner-none`), while best DIFF MAE is 0.1723 (`scanner-none`).

## Source Summary

| Variant | Source | Best concentration MAE | Worst concentration MAE | Arms |
| --- | --- | ---: | ---: | ---: |
| diff | archived_raw | 0.1668 | 0.1668 | 1 |
| diff | scanner .dat reconstruction | 0.1723 | 0.3315 | 5 |
| diff | scanner export | 0.1689 | 0.2791 | 4 |
| off | archived_raw | 0.1440 | 0.1440 | 1 |
| off | scanner .dat reconstruction | 0.1805 | 0.3571 | 5 |
| off | scanner export | 0.1732 | 0.1796 | 4 |

## OFF Overview

| Rank | Arm | Source | Preprocess | Conc. MAE | Conc. n | RAW rank | RAW resid. | RAW corr. | Grid resid. | Grid corr. | RAW n |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `archived-raw` | archived_raw | `archived` | 0.1440 | 126 |  |  |  |  |  |  |
| 2 | `dicom-b0-correct` | scanner export | `b0-correct` | 0.1732 | 230 |  |  |  |  |  |  |
| 3 | `dicom-on-to-off-align` | scanner export | `on-to-off-align` | 0.1738 | 230 |  |  |  |  |  |  |
| 4 | `dicom-none` | scanner export | `none` | 0.1738 | 230 | 1 | 0.7208 | 0.6089 | 0.7208 | 0.6089 | 116 |
| 5 | `dicom-dicom-realign-full` | scanner export | `dicom-realign-full` | 0.1796 | 230 |  |  |  |  |  |  |
| 6 | `scanner-none` | scanner .dat reconstruction | `none` | 0.1805 | 224 | 2 | 0.9915 | 0.0907 | 0.9915 | 0.0917 | 115 |
| 7 | `scanner-dat-realign-full` | scanner .dat reconstruction | `dat-realign-full` | 0.1845 | 224 |  |  |  |  |  |  |
| 8 | `scanner-dat-off-reference` | scanner .dat reconstruction | `dat-off-reference` | 0.3489 | 225 |  |  |  |  |  |  |
| 9 | `scanner-dat-b0-correct` | scanner .dat reconstruction | `dat-b0-correct` | 0.3530 | 225 |  |  |  |  |  |  |
| 10 | `scanner-dat-pair-diff` | scanner .dat reconstruction | `dat-pair-diff` | 0.3571 | 225 |  |  |  |  |  |  |

| Arm | vs DICOM resid. | vs DICOM corr. | vs scanner-none resid. | vs scanner-none corr. |
| --- | ---: | ---: | ---: | ---: |
| `archived-raw` | 0.7421 | 0.5722 | 0.9921 | 0.0871 |
| `dicom-b0-correct` | 0.0000 | 1.0000 | 0.9855 | 0.1277 |
| `dicom-on-to-off-align` | 0.0000 | 1.0000 | 0.9855 | 0.1277 |
| `dicom-none` |  |  | 0.9855 | 0.1277 |
| `dicom-dicom-realign-full` | 0.9749 | 0.1598 | 0.5425 | 0.7730 |
| `scanner-none` | 0.9855 | 0.1277 |  |  |
| `scanner-dat-realign-full` | 0.9837 | 0.1336 | 0.1539 | 0.9319 |
| `scanner-dat-off-reference` | 0.9832 | 0.1201 | 0.6437 | 0.4678 |
| `scanner-dat-b0-correct` | 0.9868 | 0.1125 | 0.6175 | 0.4761 |
| `scanner-dat-pair-diff` | 0.9798 | 0.1272 | 0.7107 | 0.4046 |

## DIFF Overview

| Rank | Arm | Source | Preprocess | Conc. MAE | Conc. n | RAW rank | RAW resid. | RAW corr. | Grid resid. | Grid corr. | RAW n |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `archived-raw` | archived_raw | `archived` | 0.1668 | 126 |  |  |  |  |  |  |
| 2 | `dicom-none` | scanner export | `none` | 0.1689 | 230 | 1 | 0.2865 | 0.9285 | 0.2865 | 0.9285 | 116 |
| 3 | `dicom-on-to-off-align` | scanner export | `on-to-off-align` | 0.1699 | 230 |  |  |  |  |  |  |
| 4 | `scanner-none` | scanner .dat reconstruction | `none` | 0.1723 | 225 | 2 | 0.9809 | 0.1468 | 0.9808 | 0.1474 | 115 |
| 5 | `dicom-b0-correct` | scanner export | `b0-correct` | 0.1726 | 230 |  |  |  |  |  |  |
| 6 | `scanner-dat-b0-correct` | scanner .dat reconstruction | `dat-b0-correct` | 0.1763 | 225 |  |  |  |  |  |  |
| 7 | `scanner-dat-off-reference` | scanner .dat reconstruction | `dat-off-reference` | 0.2407 | 225 |  |  |  |  |  |  |
| 8 | `scanner-dat-realign-full` | scanner .dat reconstruction | `dat-realign-full` | 0.2485 | 225 |  |  |  |  |  |  |
| 9 | `dicom-dicom-realign-full` | scanner export | `dicom-realign-full` | 0.2791 | 229 |  |  |  |  |  |  |
| 10 | `scanner-dat-pair-diff` | scanner .dat reconstruction | `dat-pair-diff` | 0.3315 | 225 |  |  |  |  |  |  |

| Arm | vs DICOM resid. | vs DICOM corr. | vs scanner-none resid. | vs scanner-none corr. |
| --- | ---: | ---: | ---: | ---: |
| `archived-raw` | 0.2783 | 0.9308 | 0.9807 | 0.1483 |
| `dicom-none` |  |  | 0.9856 | 0.1210 |
| `dicom-on-to-off-align` | 0.0831 | 0.9846 | 0.9858 | 0.1201 |
| `scanner-none` | 0.9856 | 0.1210 |  |  |
| `dicom-b0-correct` | 0.1838 | 0.9594 | 0.9853 | 0.1218 |
| `scanner-dat-b0-correct` | 0.9869 | 0.1190 | 0.3538 | 0.7449 |
| `scanner-dat-off-reference` | 0.9925 | 0.0887 | 0.8586 | 0.3320 |
| `scanner-dat-realign-full` | 0.9940 | 0.0872 | 0.8591 | 0.2999 |
| `dicom-dicom-realign-full` | 0.9935 | 0.0901 | 0.9177 | 0.2784 |
| `scanner-dat-pair-diff` | 0.9939 | 0.0798 | 0.9071 | 0.2812 |

## Artifacts

- [`overview_table.csv`](../results/quant_benchmark_megapress/overview_table.csv)
- [`reconstruction_selection_summary.csv`](../results/quant_benchmark_megapress/reconstruction_selection_summary.csv)
- [`archive_raw_fidelity_summary.csv`](../results/quant_benchmark_megapress/archive_raw_fidelity_summary.csv)
- [`benchmark_mae_summary.csv`](../results/quant_benchmark_megapress/benchmark_mae_summary.csv)
- [`pairwise_raw_summary.csv`](../results/quant_benchmark_megapress/pairwise_raw_summary.csv)
- [`pairwise_raw_comparison.csv`](../results/quant_benchmark_megapress/pairwise_raw_comparison.csv)
