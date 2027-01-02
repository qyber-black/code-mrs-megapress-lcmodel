# Big GABA: edited MEGA-PRESS and PRESS in vivo

Big GABA has spectra of healthy brains at 3 T from GE, Philips and Siemens scanners at many sites. There
is no known truth for a subject. The results are judged by the spread between subjects, and by the
pattern over vendors that the study published (Mikkelsen et al., NeuroImage 2017 and 2019).
`biggaba-scope.md` describes the data and the processing.

The numbers are in the generated files:

- `results/quant_biggaba_megapress/approach_comparison.md`: each basis and macromolecule model;
- `results/quant_biggaba_megapress/biggaba_reference_match.md`: the comparison with the published values;
- `results/quant_biggaba_megapress/biggaba_reproducibility.md`: per site and vendor;
- `results/quant_biggaba_megapress/govindaraju/`: the same two with the Govindaraju basis;
- `results/quant_biggaba_press/biggaba_press_report.md`: unedited PRESS, TE 35 ms.

## Edited MEGA-PRESS, TE 68 ms

GABA+/Cr is the GABA of the difference spectrum over the creatine of the edit-off spectrum. A fit counts
with a CRLB of at most 20 percent, whatever its value. One calibration factor over all vendors is removed
before the comparison, as LCModel and Gannet have different scales; a vendor matches within 2 published SD.

- All 67 GE, all 101 Philips and 54 of 60 Siemens subjects have an acceptable CRLB with either
  basis.
- **The Kaiser basis does not reproduce the published pattern.** GE is 2.4 SD
  too high after the calibration, and the max-normalised error of the vendor means is 0.154.
- The Govindaraju basis matches all three vendors (0.115), with the same subjects and a smaller spread in
  each vendor. Both models with a macromolecule at 3.0 ppm match as well (0.075 and 0.083).
- **Both bases are reported.** These differences are weak evidence for a ranking: three vendor means are compared after one free
  factor is removed.

Releases before 1.1.0 dropped fits with GABA+/Cr above 0.4. That removed 22 GE subjects with a good CRLB,
brought the GE mean down, and made all vendors match with the Kaiser basis. It also made the Govindaraju
basis, whose values are higher, look as if it failed for most GE subjects.

## Macromolecules

The difference bases have no macromolecule at 3.0 ppm, so the fits with either basis take it up in GABA and a
stiff baseline. `mm3co-fixedGauss` and `mm3co-gsoft` add a Gaussian line there and report the sum
`GABA+MM30`. GABA and that line overlap almost completely, so only the sum is well determined, and its
scale differs from that of the other fits. `mm3co-scope.md` has the details.

## Scale to water

GABA+/water differs between vendors by more than biology allows, as the vendors scale their water
reference differently. `biggaba_water_calibration.csv` has a factor for each vendor that sets
its median creatine to 8 mM. These calibrated values cannot test differences between vendors. GABA+/Cr does
not depend on this scale.

## Unedited PRESS

LCModel's own 3 T basis is used. 214 of 219 subjects have an acceptable NAA. Medians of NAA, Glu, mI, GSH and Tau
over creatine lie in the ranges expected at 3 T; Gln of Siemens is above its range. GABA has an acceptable CRLB in
60 of 219 subjects only, which is why it is measured by editing.

## Reproduce

```sh
make quant_biggaba_megapress
make quant_biggaba_press
make biggaba-reference       # compare an existing run with the published values again
```
