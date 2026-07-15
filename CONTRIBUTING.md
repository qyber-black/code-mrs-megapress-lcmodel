# Contributing

Thank you for considering a contribution to the MRS MEGAPRESS/PRESS LCModel
baseline.

The canonical host is GitLab at
https://qyber.black/mrs/code-mrs-megapress-lcmodel .
Any GitHub copy is a mirror: open issues and merge requests on GitLab.

## Development Workflow

Use a source checkout and install the package in editable mode:

```sh
python -m pip install -e .
make test
reuse lint
```

CI is defined in `.gitlab-ci.yml`. The GitHub Actions workflow under
`.github/workflows/test.yml` mirrors the same checks.

Keep changes focused. Avoid committing generated run directories, local
environment files, LCModel binaries, or external datasets.

## External Inputs

Large benchmark and in-vivo datasets are not stored in this repository. Use:

```sh
mrs-megapress-lcmodel check-inputs
mrs-megapress-lcmodel install-inputs --all-public --dry-run
```

Public users should follow `docs/inputs.md`. Internal mirrors are convenience
routes only and must not be required for public tests or documentation.

## Issues and Merge Requests

Please include:

- the command you ran;
- the package version or commit;
- relevant input paths from `check-inputs`;
- the smallest failing example, if available;
- whether LCModel was auto-built or supplied with `--binary`.

For reproducibility changes, include the output of `make test` and any relevant
dataset validation script.

Issue templates: `.gitlab/issue_templates/` (canonical). Matching GitHub forms
under `.github/ISSUE_TEMPLATE/` are for the mirror only.
