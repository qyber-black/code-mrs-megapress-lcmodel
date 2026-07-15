# Support

## Questions and bugs

- Prefer the canonical GitLab project:
  https://qyber.black/mrs/code-mrs-megapress-lcmodel
  (GitHub, if present, is a mirror.)
- Open an issue with the command you ran, package version
  (`mrs-megapress-lcmodel --version` or the git commit), and `check-inputs`
  output when paths matter.
- For reproducible quantification questions, include the `make` target and the
  relevant files under `results/`.

## Documentation

- [`README.md`](README.md) - install, `make quant`, and workflow overview
- [`docs/inputs.md`](docs/inputs.md) - how to obtain external datasets
- [`docs/quantification-results.md`](docs/quantification-results.md) - published
  quantification summaries
- [`CONTRIBUTING.md`](CONTRIBUTING.md) - development and merge-request guidance

## Scope of support

This repository provides reproducible LCModel workflows and committed summary
results. It does not redistribute large external datasets or a prebuilt LCModel
binary; those are obtained via `docs/inputs.md` and `make setup-lcmodel`.

Commercial LCModel licensing and Provencher support are outside the scope of
this project.
