# WAND: edited MEGA-PRESS at one site

WAND (Welsh Advanced Neuroimaging Database, CUBRIC, Cardiff) has GABA-edited MEGA-PRESS at 3 T, TE
68 ms, in four voxels: occipital, anterior cingulate, left sensorimotor and right auditory. The
Siemens path of Big GABA reconstructs and fits it; `mrs_megapress_lcmodel/wand.py` only finds the
subjects and voxels. One scanner and one sequence leave out the variation between sites. There
is no known truth, so the result is a spread, not an accuracy.

The numbers are in the generated files of `results/quant_wand_megapress/`:

- `biggaba_reproducibility.md`: GABA+/Cr per voxel;
- `approach_comparison.md`: the same for each basis and macromolecule model;
- `biggaba_metabolite_relative.csv`: the metabolites of the edit-off spectrum.

## Findings

- All 611 voxels are reconstructed and fitted; 555 have a CRLB of GABA+ of at most 20 percent.
- The median GABA+/Cr is 0.24 occipital, 0.23 anterior cingulate, 0.23 sensorimotor and 0.36 right
  auditory, with a robust CV of 7, 9, 13 and 21 percent.
- The sensorimotor voxel loses the most fits to the CRLB, 42 of 158.
- Whether the higher value and the wider spread in the right auditory voxel are physiological or come from
  the quality of its spectra is not established.
- The Govindaraju basis gives a similar robust CV, with 14 percent in the right auditory voxel, and
  values 1.2 to 1.4 times as high. Values from different bases cannot be compared directly.
- `mm3co-gsoft` reports the sum `GABA+MM30`, on a scale two to three times that of the default.

One vendor sets its own calibration factor, so the comparison with the published pattern cannot be
tested here. `biggaba_reference_match.md` says so.

## Results of earlier releases

Do not use the WAND results of releases before 1.1.0. They kept the 26 samples that the Twix files hold
before the echo, which adds a linear phase over the spectrum, and dropped all fits with GABA+/Cr above
0.4.

## Reproduce

```sh
external/data-wand/tools/check_dataset.py sync   # fetch and verify, about 268 GB
make quant_wand_megapress
```
