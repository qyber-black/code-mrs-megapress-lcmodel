# LCModel ground-truth comparison matrix

Errors are max-normalised mean absolute errors against benchmark `info.json` `concentrations`.

| Arm | Source | Preprocess | Variant | Matched | Overall error | OFF GABA | DIFF GABA |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| `dicom-none` | `dicom` | `none` | diff | 234 | 0.1309 | 0.2254 | 0.1683 |
| `scanner-none` | `scanner_dat` | `none` | diff | 225 | 0.1331 | 0.2490 | 0.1779 |
| `scanner-none` | `scanner_dat` | `none` | off | 225 | 0.1726 | 0.2490 | 0.1779 |
| `dicom-none` | `dicom` | `none` | off | 234 | 0.1753 | 0.2254 | 0.1683 |
