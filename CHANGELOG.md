# Changelog

## Unreleased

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
