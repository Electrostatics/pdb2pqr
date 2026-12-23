# Contributing to PDB2PQR

We are excited to have you contribute to PDB2PQR!
If you have general questions about the code, please see the [documentation](https://pdb2pqr.readthedocs.io/) and/or start a thread in the [discussion forum](https://github.com/Electrostatics/pdb2pqr/discussions). 
Once you have familiarity with the code, you're ready to start contributing:

## Find or create a problem

Find a problem/feature that needs to be resolved in the code [issues](https://github.com/Electrostatics/pdb2pqr/issues).
If the problem you're trying to solve doesn't exist, create a Github issue to resolve some or all of the problem or to add features.
For example, you could
  * Fix a bug
  * Add a new capability with 3 parts - create issue for each part it possible
  * In general, make problem/feature small enough to finish it within a week or two

## Create a branch

Create a git branch using the convention of `github_user`/`issue_#` where `github_user` is your user name and `issue_#` is the issue number from step 2 above.

## Create and pass tests

Create a test that replicates the problem/feature and fails and show how your fix results in a working test.
Work on the code until your test, as well as all previous tests, pass.

### Update CI dependencies

Project and test dependencies are declared in `pyproject.toml`.
`requirements-ci.in` adds build tools needed for editable installations in CI.
Regenerate the exact, hashed CI environment rather than editing
`requirements-ci.txt` directly:

```bash
uv pip compile pyproject.toml requirements-ci.in \
  --extra test \
  --universal \
  --python-version 3.10 \
  --generate-hashes \
  --output-file requirements-ci.txt
```

### Build the documentation

The documentation workflow and Read the Docs use Python 3.13 and a separate set of dependencies from the package test suite.
From the repository root, run these commands in a Python 3.13 virtual environment:

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -b html docs/source docs/_build/html -W
python -m sphinx -b text docs/source docs/_build/text -W
```

## Do not submit messy code

Install the development dependencies and Git pre-commit hook once per clone:

```bash
python -m pip install -e ".[dev,test]"
pre-commit install
```

The hook automatically fixes import ordering and formats Python files before
each commit. To run it across the repository manually:

```bash
pre-commit run --all-files
```

Run your code through the following additional steps:

1. Formatting tools: [astral-sh/ruff](https://github.com/astral-sh/ruff)

```bash
# in the project root directory
ruff check --select I --fix .
ruff format .
```

2. Linting tools: [astral-sh/ruff](https://github.com/astral-sh/ruff)

```bash
# The essential lints must pass
ruff check --config ruff_essential.toml .
# Follow the optional lints as much as possible
ruff check .
```

3. Type checker: [basedpyright](https://github.com/DetachHead/basedpyright)

Enable type inlay hints in your editor and write typed code. Types don't need to be always explicit, but they should be able to be inferred by the type checker.

## Submit a pull request

1. Commit your changes to Git and push your branch to the Github repo.
2. Create a [pull request](https://github.com/Electrostatics/pdb2pqr/compare?expand=1) and add reviewers (e.g., `speleo3`, `orbeckst`, `sobolevnrm`, and `intendo`) to the request.
[Reference the issue you are trying to fix](https://docs.github.com/en/github/managing-your-work-on-github/linking-a-pull-request-to-an-issue) in your pull request.
3. If the pull request passes [Github Actions](https://github.com/features/actions) and peer review, then the branch will be merged with `main`, your branch will be deleted, and the development team will be very grateful for your contribution!

Thank you for considering to contribute to our code!

## Publishing releases

The `publish-pypi.yml` workflow uploads the wheel and source distribution attached
to a published GitHub release after verifying its `SHA256SUMS` file. It does not
rebuild the packages. Stable release tags must have the form `v3.8.0`.

A PyPI project owner must configure a GitHub trusted publisher for:

* Repository: `Electrostatics/pdb2pqr`
* Workflow: `publish-pypi.yml`
* Environment: `pypi`

Configure required reviewers on the GitHub `pypi` environment to gate publication.
No long-lived PyPI token is required. Publishing a GitHub release triggers the
workflow; for an existing release, run it manually with the release tag as input.
Do not rerun an upload that already succeeded: PyPI does not permit replacing
published distribution files.
