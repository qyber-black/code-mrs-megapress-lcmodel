# Which LCModel result to use

For each dataset, this page names the configuration to compare another method with, and the files with its numbers.

| Dataset | Configuration | File in `results/` |
| --- | --- | --- |
| Phantoms | `dicom-none` for every series, on the spectra both methods have | `quant_benchmark_megapress/arm_comparison_common_spectra.csv`, `variants/dicom-none.csv` |
| Big GABA, WAND, edited | `megapress-biggaba`, with both the Kaiser and the Govindaraju basis | `quant_biggaba_megapress/`, `quant_wand_megapress/`, and `govindaraju/` in each |
| Big GABA, PRESS | `press-biggaba` with LCModel's 3 T basis | `quant_biggaba_press/biggaba_press_report.md` |
| Fitting challenge | `fitchallenge-press` with the basis of the challenge | `quant_fitchallenge_press/fitchallenge_report.md` |

## Rules for a comparison

- Take one configuration for all spectra, fixed before the errors are seen. The best arm per series is
  a best case, and belongs in a comparison only under that name, with its leave-one-out error.
- Score both methods on the same spectra. The tables give the number of spectra of each arm.
- Give slope and correlation of GABA next to the error; `discussion-benchmark.md` says why.
- In vivo, use medians and the robust CV, and say how many fits the CRLB removes. Do not limit the
  fitted values.
- Do not compare GABA+/Cr between bases or macromolecule models without a calibration: their scales differ.

## The basis for edited spectra in vivo

**Report both the Kaiser and the Govindaraju basis.** They differ in GABA alone: its signal is weaker in
the Govindaraju basis, with 0.77 to 0.78 times the norm, so the fitted amounts are higher. In Big GABA the Kaiser basis does
not reproduce the published pattern for GE, and the Govindaraju basis does for all vendors with the
same subjects. Three vendor means are little evidence, and neither dataset has a known truth, so the
results do not settle which is right. A conclusion that holds with one of them only should be
stated as such.

The files in `quant_biggaba_megapress/` and `quant_wand_megapress/` are for the Kaiser basis, and those
in their subfolder `govindaraju/` for the other. `run-biggaba` and `run-wand` use the Kaiser
basis unless `--basis-tag` is given. `discussion-biggaba.md` has the details.
