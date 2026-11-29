# Development tools

This directory holds helper files for setting up a development environment for SHEPHARD. Nothing in here is needed to install or use SHEPHARD, and nothing in here is used by continuous integration (CI runs on GitHub Actions and is configured in `.github/workflows/ci.yml`).

## Manifest

* `conda-envs/test_env.yaml`: A minimal conda environment for running the test suite. The testing packages mirror the `test` extra in `pyproject.toml`, so if one changes the other should too.
* `scripts/create_conda_env.py`: Helper script that creates a conda environment from an environment file for a specific Python version.

## Setting up a development environment

SHEPHARD supports Python 3.10 and later. The simplest way to get going is to install SHEPHARD in editable mode with the testing extras into whatever isolated environment you like. From the root of the repository run:

```bash
pip install -e ".[test]"
```

If you prefer conda, the helper script builds an environment with a Python version of your choosing, after which SHEPHARD is installed into it. From the root of the repository run:

```bash
# create an environment called shephard_test that uses Python 3.12
python devtools/scripts/create_conda_env.py -n shephard_test -p 3.12 devtools/conda-envs/test_env.yaml

conda activate shephard_test
pip install -e .
```

The script needs PyYAML (or ruamel.yaml) in the environment it is run from.

## Checking your changes

All of the commands below are run from the root of the repository.

```bash
# run the test suite
pytest

# run the test suite with coverage, as CI does
pytest --cov=shephard --cov-report=term-missing

# run the test suite against every supported Python you have installed
# (needs tox 4.21 or later)
tox

# type-check the package (needs mypy)
mypy
```

Instructions for building the documentation are in `docs/README.md`.

## How to contribute changes

- Clone the repository if you have write access to the main repo, or fork the repository if you don't.
- Make a new branch with `git checkout -b {your branch name}`.
- Make your changes, adding tests and documentation for anything new.
- Make sure the test suite passes.
- Describe your changes in `CHANGELOG.md`.
- Push the branch to the repo (either the main repo or your fork) with `git push -u origin {your branch name}`. Note that `origin` is the default name assigned to the remote, so yours may be different.
- Make a pull request on GitHub with your changes.

## Checklist for a release

SHEPHARD's version number is worked out from the git tags by versioningit, so a release is defined by its tag.

- [ ] Make sure CI passes on the commit that will be released
- [ ] Make sure `CHANGELOG.md` describes the release
- [ ] Tag the commit with the version number and push the tag: `git tag -a vX.Y.Z [commit] && git push --follow-tags`
