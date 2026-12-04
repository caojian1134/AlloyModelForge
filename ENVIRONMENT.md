# AlloyModelForge installation and scientific reproducibility

## Install the current release

Use Python 3.11 or later and install from the official PyPI index.

```bash
python -m pip install --upgrade --index-url https://pypi.org/simple "alloy-model-forge[web]"
```

Use `alloy-model-forge` as the package name to install the CLI and Python API.
See the [installation and usage guide](README.md#install-from-pypi) for commands and examples.

## Reproduce version 1.0.1 from source

Use Git and a Conda distribution to create the scientific environment from
the `v1.0.1` source. Run the following commands on Windows or Linux.

```bash
git clone --branch v1.0.1 https://github.com/caojian1134/AlloyModelForge.git
cd AlloyModelForge
conda env create -f environment.yml
conda activate alloymodelforge-dev
python -m pip check
python -m pytest -q -m "not ovito_render"
python scripts/reproducibility_check.py
alloy-model-forge build examples/fcc_rectangular_cell.yaml --output acceptance-output/rectangular
alloy-model-forge validate acceptance-output/rectangular/model.extxyz acceptance-output/rectangular/specification.yaml
```

Update an existing scientific environment with
`conda env update -n alloymodelforge-dev -f environment.yml --prune`.
Run the full test suite on a graphical workstation to exercise OVITO
rendering. The [publication workflow](docs/PUBLICATION_WORKFLOW.md) explains
what to record for a reproducible run.

## Scientific environment

- Full scientific environment: Conda environment `alloymodelforge-dev`
- Python: 3.13 (currently resolved and tested as 3.13.15, 64-bit Windows)
- SciPy: 1.18.1 (pinned because 1.18.0 changes the fixed-seed rotation result)
- Definition: `environment.yml`
- Includes: icet 3.0, sqsgenerator 0.5.6, OVITO 3.16.0, Web and tests
- Bootstrap/update command: `powershell -ExecutionPolicy Bypass -File scripts\bootstrap-dev.ps1`

Use `alloymodelforge-dev` for the scientific tests and benchmarks documented here.
The environment file uses `nodefaults`, and the bootstrap script enforces strict
channel priority, so a machine-level `.condarc` cannot silently add the Anaconda
defaults channel. The script also persists `PYTHONNOUSERSITE=1` in this environment
to prevent unrelated packages from `%APPDATA%\\Python` entering validation runs.

## Verified capabilities

The [1.0.1 release workflow](https://github.com/caojian1134/AlloyModelForge/actions/runs/47265634154)
checks the installed wheel on Ubuntu with Python 3.11 and Windows with Python
3.13. The [scientific workflow](https://github.com/caojian1134/AlloyModelForge/actions/workflows/tests.yml)
uses the Conda environment to exercise the external SQS backends, OVITO CNA/PTM,
the Web API, and the scientific validation scripts.

## Reproducibility baseline

Run:

```powershell
conda run -n alloymodelforge-dev python scripts\reproducibility_check.py
```

Expected structure fingerprint:

```text
96b3b5a0860682320679c70617c7134e7179aea5f7fbee6dbbadcf18c6f49753
```

Expected atom count and composition: 459 atoms, Co=230, Ni=229. The minimum
distance is 1.554171787371 angstrom. The expected validation status is
`WARNING`, because this deliberately small random-orientation polycrystal has
non-commensurate periodic seams and a high boundary fraction. The script
returns a non-zero exit code if any part of this baseline changes.

## Conda environment with icet

The scientific environment pins the tested conda-forge binary build of
`icet 3.0` and the official OVITO build from `https://conda.ovito.org`. These
packages provide a prebuilt C++ backend and a consistent set of Qt libraries.
SciPy is installed from the pip section at exactly 1.18.1 after Conda resolves
the compiled scientific stack; this is required for the documented fixed-seed
fingerprint.
