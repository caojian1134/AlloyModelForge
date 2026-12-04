# Contributing

The [PyPI installation guide](README.md#install-from-pypi) documents the current release.
For development and scientific validation, use the environment described in
[`ENVIRONMENT.md`](ENVIRONMENT.md). Before submitting a change, run:

```powershell
conda run -n alloymodelforge-dev python -m pytest
conda run -n alloymodelforge-dev python scripts\scientific_validation.py
```

Scientific changes must include a test with a physical invariant or an
independent reference result. Tests that only assert that a file exists or a
function returns are not sufficient for model-building changes. Do not change
scientific tolerances without documenting the physical or numerical reason.

External backends must record their name and version and must never silently
fall back to an AlloyModelForge implementation.

## Maintainer release procedure

1. Review the changes, license notices, release notes, and citation metadata.
   Check that the package, Python API, Web API, and `CITATION.cff` versions agree.
   Update the version and tagged example links in both README translations.
2. Verify the wheel on Windows and Ubuntu and run the scientific tests in the
   Conda environment. Exercise OVITO rendering on a graphical workstation when
   the release changes rendering.
3. Create a Git tag of the form `v<package-version>` on the reviewed commit.
4. Run the [Python package workflow](https://github.com/caojian1134/AlloyModelForge/actions/workflows/python-package.yml)
   from that tag with the `testpypi` target and verify installation.
5. Run the same workflow from the same tag with the `pypi` target. Verify an
   installation from the public index and create the matching GitHub Release.

Review the staged files before pushing. Keep environments, generated model
outputs, private paths, credentials, and unpublished data out of the repository.
