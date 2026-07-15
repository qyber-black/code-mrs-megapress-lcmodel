# Benchmark Matrix Results

Canonical published results: **[results-quant_benchmark_megapress.md](results-quant_benchmark_megapress.md)** (`RUN_ID=quant_benchmark_megapress`).

Quick summary from that run (max-normalised MAE, metabolites with defined truth only):

| Tier | Best arms (DIFF) | Overall MAE | Notes |
| --- | --- | ---: | --- |
| Scanner export | `dicom-*` | 0.169-0.173 | DICOM/CSV preprocessing has minimal impact |
| Scanner `.dat` | `scanner-none` / `scanner-dat-b0-correct` | 0.172-0.176 | DIFF usable; OFF remains the weaker scanner-derived variant |
| Archive replay | `archived-raw` | 0.167 | 126 matched spectra only; continuity check, not ground truth |

Scanner `.dat` OFF failures concentrate on in vivo series (`E6`, `E7`, `E11`,
`E14`), where `.dat` reconstruction remains substantially worse than the
scanner-export arm.

Published CSVs: [`results/quant_benchmark_megapress/`](../results/quant_benchmark_megapress/).
