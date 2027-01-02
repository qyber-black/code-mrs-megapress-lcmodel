# Changelog

## 1.1.0

Reconstruction from Siemens Twix files:

- Samples that a sequence records before the echo are dropped. All WAND files have 26 and the
  files of phantom series E6 have 20, which had put a large linear phase into the spectra.
- The edit states of `eja_svs_mpress` are `Eco` 0 for off and 1 for on. They were exchanged in
  the presets, and in the benchmark records of E6 to E11 and E13 to E16. A warning is given when
  NAA is higher with editing on than off.
- Signals are conjugated before the alignment instead of after it, so its windows in ppm cover the
  peaks they are meant for. ON is aligned to OFF on the spectrum, and both states take the
  reference shift of NAA with editing off.
- The edit states are told apart by NAA instead of by their total energy.
- `realign-full` inverts a difference only if NAA has the sign it has in OFF. It had looked at the sign of the
  difference alone, which depends on the phase of the data, and inverted 14 phantom spectra.
- In Big GABA and WAND, ON is aligned to OFF on the residual water or on choline, whichever leaves less
  of the creatine peak at 3.92 ppm. The choice was made on NAA, which editing suppresses, and the fit to
  choline could stop at a wrong peak: 5 WAND acquisitions were shifted by about 20 Hz, which gave
  values of GABA+/Cr of up to 3.6.

Runs:

- The preprocessing profile `none` applies none. It had taken the profile recorded for the series
  in `info.json`, which was chosen on the same phantoms; `auto` now asks for that.
- A fit counts as finished only when LCModel completed it for the present inputs.

Results in vivo:

- GABA+/Cr and creatine are not limited any more. The limit of 0.4 on GABA+/Cr had removed 22 of 67 GE
  subjects of Big GABA with an acceptable CRLB. The reports also have the median over all fits.
- Big GABA and WAND are reported in full with both the Kaiser and the Govindaraju difference basis, the latter in the
  subfolder `govindaraju/` of their results.
- The spread is also given as a robust CV. With one vendor the match with the published pattern is
  reported as not testable, since that vendor sets the calibration.
- Glutathione is reported; it had been looked up under another name.
- Big GABA PRESS has the tissue correction, with its own echo time and the relaxation of creatine.
  The creatine reference of the MEGA-PRESS water scale has the relaxation of creatine.

Results with known truth:

- The best arm of a phantom series is chosen among arms with all its spectra, and its error is also
  given with leave-one-out choice. `arm_comparison_common_spectra.csv` has every arm on the same spectra.
- The fitting challenge is scored in the metric of the phantoms, and has GPC+PCho and Glc+Tau.

Package: `scipy` is listed as a dependency, and Python 3.11 is the oldest version, as NumPy needs it.

## 1.0.3

- GE P-files with one echo and a frame for each excitation (Big GABA PRESS of sites G7 and G8)
  have signals whose sign alternates between frames. The reader now undoes this, as it did for
  two echoes. The average had kept less than 3% of the metabolite and water signals.
- The constant phase of the Philips MEGA-PRESS water reference is removed before the
  eddy-current correction, as for PRESS. It had been put into the edited spectra, which changed
  GABA+/Cr of some subjects by up to 23%, mostly at site P1.

## 1.0.2

- GE data of 5000 Hz (sites G1, G4 and, for PRESS, G5) are resampled to a dwell time of
  0.5 ms, and the ringing that cutting the spectrum put at the end of the signal is left out.
  LCModel fills the signal with zeros, so that ringing had raised the spectrum noise.
- Published manifests have the path of a basis given relative to the repository as it is.

## 1.0.1

- Big GABA MEGA-PRESS reconstruction takes a `condition` argument, `"68"` (TE 68 ms
  GABA+, default) or `"80"` (TE 80 ms MM-suppressed), for all three vendors; the
  reconstruction metadata records it. The LCModel jobs still use TE 68 ms only.
- Siemens Big GABA reconstruction reads the edit state from the Twix `Ide` counter when
  `Eco` does not carry it (Minnesota `svs_edit_859*` sequences, sites S3 and S8), so
  those 24 subjects are no longer skipped.
- Siemens Big GABA reconstruction checks the water reference: one with under 10x the
  metabolite signal (S6_MP S01-S06 TE 68 ms, about 1.5x) is replaced by the subject's
  other-TE reference, and water scaling then uses that reference's echo time. These
  six subjects previously came out as noise and failed QC.

## 1.0.0

- First stable release of the LCModel MEGA-PRESS/PRESS quantification baseline.
- Package entry point: `mrs-megapress-lcmodel`.
- Supports source-checkout workflows and installed-package CLI workflows.
- Adds actionable external-input status and install guidance for public and internal datasets.
- Automatically builds LCModel into `.cache/lcmodel` when a run command needs the default binary.
- Publishes committed summary results for the phantom benchmark, Big GABA MEGA-PRESS/PRESS, ISMRM fitting challenge, and WAND.
