# Results in brief

`make quant` produces all results. `best-lcmodel-baseline.md` says which to compare with,
`results-guide.md` describes each file, and the `discussion-*.md` pages explain each dataset.

| Dataset | Truth | Result of the recommended configuration |
| --- | --- | --- |
| Phantoms, 22 series | known | max-normalised MAE 0.162 in DIFF and 0.168 in OFF, mean over series |
| Fitting challenge, 28 spectra | known | max-normalised MAE 0.089 |
| Big GABA, edited, 228 subjects | none | 222 subjects with an acceptable CRLB; the published pattern is matched for 2 of 3 vendors with the Kaiser basis, for all with Govindaraju |
| Big GABA, PRESS, 219 subjects | none | 214 subjects with an acceptable NAA; GABA cannot be measured |
| WAND, edited, 611 voxels | none | 555 (Kaiser) and 563 (Govindaraju) voxels with an acceptable CRLB; robust CV of GABA+/Cr 7 to 21 and 7 to 14 percent by region |

The error divides the fit and the truth of each spectrum by their largest metabolite. The numbers are
those of release 1.1.0. `relative-concentration-baseline.md` has all metabolites and is made from
the result files.
