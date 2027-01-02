# Phantom benchmark: LCModel against known concentrations

The benchmark has 22 series of phantoms, E1 to E16, with known concentrations. Each spectrum is fitted
edit-off (OFF) and as the difference (DIFF), from three sources:

- **dicom**: the spectra that the scanner exported;
- **scanner_dat**: our reconstruction of the Siemens Twix files;
- **archived_raw**: the stored input of an early analysis, for 12 series. It cannot be made again from
  the scanner data and is a historical reference.

An *arm* is a source with one preprocessing profile. The numbers are in
`results/quant_benchmark_megapress/mae_summary.md` and the tables beside it, which
`results-guide.md` lists.

## Metric

The error is the max-normalised mean absolute error (MAE). Fit and truth of a spectrum are each divided by their
largest metabolite. Two properties matter when reading it:

- NAA is the largest metabolite of most spectra, so its own error is then exactly 0. A mean over
  metabolites that includes NAA looks better than the others are.
- A low error is not proof of a good fit. Fits that scatter at random around a low value can have a lower
  error than fits that follow the truth with a slope below one. Give slope and correlation of GABA as well.

## Which figure to compare with

Use **one fixed arm for all series, on the spectra that both methods have**. `dicom-none`, the
export of the scanner without further processing, covers all spectra, and no other arm is better by a
margin that matters. `arm_comparison_common_spectra.csv` has every arm on the same spectra.

The best arm of each series is chosen on the spectra it is scored on, so it is a best case. It is given with
the leave-one-out error beside it and is no fair figure for another method.

## Findings

- **Exports and our reconstruction agree.** On the 225 spectra that all arms have, the mean over series is 0.162 for
  both in DIFF, and 0.168 (export) and 0.170 (ours) in OFF.
- **Preprocessing matters little.** Arms of one source differ by less than 0.02. The exception is
  `dat-pair-diff`, which subtracts pair by pair and is worse for DIFF by 0.03.
- **GABA is underestimated** at high concentrations in all arms, with a slope of about 0.4 in OFF and 0.5 in
  DIFF after the normalisation, over the 144 spectra of E1 to E4, E6 to E9, E11 and E14. The correlation is
  about 0.86 and 0.92.
- **Glu has the largest error**, 0.37 to 0.41, as it overlaps with Gln.
- **E10 is the hardest series**, with five samples and an error of 0.39 in DIFF and 0.50 in OFF.

## Results of earlier releases

Do not use the results from raw data of releases before 1.1.0:

- the editing states of `eja_svs_mpress` were exchanged in 11 series (E6 to E11 and E13 to E16), so OFF was ON;
- the files of E6 hold 20 samples before the echo that were not removed;
- spectra were aligned with a mirrored axis;
- the profile `none` applied a profile that had been chosen for the series on these phantoms.

The statements of these releases that OFF and DIFF need opposite preprocessing, and that E6 has almost no editing,
came from these faults. Of the `dicom` arms,
`dicom-dicom-realign-full` had the last two faults, and `dicom-none` changed in E4b, E4c and E4d by 0.01 to 0.03, where it had
used a chosen profile. All arms of E12a and E12b changed, since their known concentrations were corrected.

## Limits of the data

- Raw files of E12a exist for two of its 11 samples, and one of them is truncated. One file of E5a is truncated
  too. These spectra exist as exports only.
- Sample 1 of E2 and sample 2 of E7 have two edited acquisitions; the first is used. Sample 1 of E4d is named
  1250 Hz in a series of 2000 Hz.
- The DIFF basis has no creatine, myo-inositol or taurine.

## Archived results

A repeated run of the archived input does not give `archive/LCM_OFF_ALL.csv` and `archive/LCM_DIFF_ALL.csv` exactly. The basis
sets are the same; the version of LCModel differs (6.3-1N here), which shifts metabolites that overlap.

## Reproduce

```sh
make quant_benchmark_megapress
```
