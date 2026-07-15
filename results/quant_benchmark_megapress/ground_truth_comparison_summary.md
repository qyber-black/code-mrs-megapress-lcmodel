# LCModel ground-truth comparison matrix

Errors are max-normalised mean absolute errors against benchmark `info.json` `concentrations`.

| Arm | Source | Preprocess | Variant | Matched | Overall error | OFF GABA | DIFF GABA |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| `dicom-none` | `dicom` | `none` | diff | 230 | 0.1343 | 0.2318 | 0.1737 |
| `scanner-none` | `scanner_dat` | `none` | diff | 225 | 0.1373 | 0.2532 | 0.1885 |
| `dicom-none` | `dicom` | `none` | off | 230 | 0.1806 | 0.2318 | 0.1737 |
| `scanner-none` | `scanner_dat` | `none` | off | 224 | 0.1852 | 0.2532 | 0.1885 |
