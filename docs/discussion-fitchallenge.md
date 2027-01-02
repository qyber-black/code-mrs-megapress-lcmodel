# ISMRM 2016 fitting challenge: PRESS spectra with known truth

The challenge has 28 synthetic PRESS spectra (TE 30 ms, 123.2 MHz, 2048 points, 4000 Hz; DOI
10.13020/kw61-3j13). They come as LCModel input, so nothing is reconstructed, and the fit
uses the basis of the challenge. The result tests the LCModel fit alone. The sets cover a wide range
of noise, line shape, GABA, GSH and macromolecules, and some imitate artefacts and tumours.

The numbers are in `results/quant_fitchallenge_press/fitchallenge_report.md`.

## Metrics

- **Max-normalised MAE**, the metric of the phantoms: fit and truth of a spectrum are each divided by
  their largest metabolite. Every fit counts, and the unknown scale of each set cancels.
- **Median relative error** of the ratio to total creatine, over fits with a CRLB of at most 50
  percent.
- **Across datasets**: the ratio to total creatine divided by its maximum over the sets. One failed fit
  sets this scale. It was the headline of releases before 1.1.0 (0.184) and is kept for comparison.

## Findings

- The max-normalised MAE over the five metabolites is 0.089, with a median over spectra of 0.058.
- Total creatine, NAA+NAAG, GPC+PCho and Ins+Gly have median relative errors of at most 4 percent. The
  parts of these sums are much less certain: Cr and PCr are about 20 percent off, NAAG 42 percent.
- GABA has a CRLB of at most 50 percent in 5 of 28 spectra. Unedited PRESS does not measure it
  reliably, even with a matching basis.

## Reproduce

```sh
make quant_fitchallenge_press
```

`external/data-fitchallenge/tools/` has the scripts that fetch the data and extract the truth.
