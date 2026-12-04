# AlloyModelForge

**English** · [![简体中文](https://img.shields.io/badge/%E7%AE%80%E4%BD%93%E4%B8%AD%E6%96%87-0969DA?style=flat-square)](https://github.com/caojian1134/AlloyModelForge/blob/main/README.zh-CN.md)

**High-throughput construction and validation of atomistic alloy models for downstream MD and DFT**

[![PyPI](https://img.shields.io/pypi/v/alloy-model-forge)](https://pypi.org/project/alloy-model-forge/)
[![Python 3.11+](https://img.shields.io/badge/Python-3.11%2B-blue)](https://pypi.org/project/alloy-model-forge/)
[![Scientific validation](https://github.com/caojian1134/AlloyModelForge/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/caojian1134/AlloyModelForge/actions/workflows/tests.yml?query=branch%3Amain)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)

AlloyModelForge is open-source software that runs locally and builds initial alloy structures for molecular dynamics (MD), density functional theory (DFT), and other atomistic simulations. The Web interface, command-line interface (CLI), and Python API use the same YAML specification for single crystals, polycrystals, multiphase structures, precipitates, core–shell particles, defects, and chemical short-range order (SRO).

## Install from PyPI

The current stable release is **1.0.1** and requires **Python 3.11 or later**. These commands install or upgrade to the latest stable release available for your Python environment from the [official PyPI index](https://pypi.org/project/alloy-model-forge/).

### Web interface, CLI, and Python API

```bash
python -m pip install --upgrade --index-url https://pypi.org/simple "alloy-model-forge[web]"
alloy-model-forge-web
```

Open [http://127.0.0.1:8765](http://127.0.0.1:8765) and choose one of the eight built-in structure presets.

### CLI and Python API

```bash
python -m pip install --upgrade --index-url https://pypi.org/simple alloy-model-forge
alloy-model-forge --help
```

Run `python -m pip show alloy-model-forge` to check the installed version. The [scientific environment guide](ENVIRONMENT.md) covers publication reproducibility and the full icet and OVITO setup.

> [!IMPORTANT]
> AlloyModelForge constructs and validates **initial atomistic models**. Use downstream simulation software for interatomic potential selection, energy minimization, annealing, phase stability, dynamics, and electronic structure calculations. Grain boundaries and phase interfaces typically require relaxation before further analysis.

## Contents

- [Install from PyPI](#install-from-pypi)
- [Capabilities](#capabilities)
- [Methods and dependencies](#methods-and-dependencies)
- [Usage](#usage)
- [Example models](#example-models)
- [YAML configuration](#yaml-configuration)
- [Output files](#output-files)
- [Testing and scientific validation](#testing-and-scientific-validation)
- [Troubleshooting](#troubleshooting)
- [Repository layout](#repository-layout)
- [Citation, contributions, and license](#citation-contributions-and-license)

## Capabilities

### Geometry and microstructure

- FCC, BCC, and HCP single crystals
- Orthorhombic simulation cells with independent side lengths
- Periodic Voronoi polycrystals with reproducible random orientations
- Multiphase polycrystals with phase assignments by grain, including FCC/BCC combinations
- Spherical, ellipsoidal, cuboidal, cylindrical, and layered inclusions
- Core–shell particles built from concentric regions
- Vacancies, interstitials at specified sites, and triple-junction labels
- Custom unit cells from CIF, POSCAR, and other structure formats readable by ASE

### Chemical disorder and SQS

- Random site occupation with exact integer element counts
- Built-in special quasirandom structure (Native SQS) optimization
- Pair SRO optimization across multiple neighbor shells using Warren–Cowley parameters
- Regional composition and SRO constraints for grains, grain interiors, grain boundaries, phase interfaces, and triple junctions
- Directional SRO targets and angular triplet objectives
- Adaptive annealing temperature, independent restarts, and early stopping
- Joint regional composition feasibility checks using mixed-integer linear programming (MILP)
- Explicit selection of the optional icet and sqsgenerator backends

### Validation and visualization

- Atom counts, elemental compositions, phase fractions, and regional distributions
- Nearest-neighbor distance, coordination number, number density, local density, and radial distribution function (RDF)
- Periodic seam checks, short contacts, interface fractions, and grain statistics
- Radial phase fractions and structure checks for core–shell models
- Optional OVITO common-neighbor analysis (CNA) and polyhedral template matching (PTM)
- Coloring by element, grain, phase, region, interface, CNA, or PTM
- High-resolution OVITO Tachyon rendering and opening structures in OVITO Desktop
- Round-trip checks for EXTXYZ, LAMMPS data, POSCAR, and CIF
- Provenance records with the random seed, software and dependency versions, and the structure SHA-256 fingerprint

## Methods and dependencies

AlloyModelForge builds complex initial alloy structures from YAML and reports composition, geometry, regional constraints, and structural validation. The main components serve the following roles.

| Component | Role in AlloyModelForge |
|---|---|
| ASE | Atomistic data model, crystal operations, and structure file I/O |
| OVITO | Independent CNA/PTM analysis and publication-quality rendering |
| icet | Optional cluster-space SQS backend for regular lattices |
| sqsgenerator | Optional SQS backend for multicomponent materials on regular lattices |
| Native SQS | Built-in optimization on geometric neighborhoods with regional constraints, including polycrystal interfaces and core–shell regions |

## Usage

### Web interface

The local Web interface offers English and Simplified Chinese. Use the `EN / 中文` control in the upper-right corner to change the interface language.

1. Load a structure preset from the top of the page.
2. Choose a single crystal, polycrystal, or dual-phase model.
3. Set cell dimensions, periodic directions, the number of grains, and the random seed.
4. Edit crystal structures, lattice parameters, composition, and any precipitate or core–shell regions.
5. Select Random or Native SQS. With their dependencies installed, icet and sqsgenerator are also available.
6. Configure geometry cleanup, RDF, and output formats. Enable CNA/PTM if OVITO is installed.
7. Build the model and inspect the 3D preview, validation report, and output files.

Use the advanced configuration panel to generate, edit, and reapply YAML. Regional SQS, directional SRO, triplet, and defect fields are stored in the YAML file, which can also be used from the CLI.

Web jobs are saved under `.alloymodelforge/jobs` in your home directory. To set a different location in PowerShell, run the following commands.

```powershell
$env:ALLOYMODELFORGE_DATA_DIR="D:\alloy-model-forge-jobs"
alloy-model-forge-web --host 127.0.0.1 --port 8765 --no-browser
```

The server listens on the local loopback address `127.0.0.1` by default.

### Command-line interface

Save [fcc_rectangular_cell.yaml](https://raw.githubusercontent.com/caojian1134/AlloyModelForge/v1.0.1/examples/fcc_rectangular_cell.yaml) to your current directory and run the commands below.

```bash
# Estimate the model size
alloy-model-forge estimate fcc_rectangular_cell.yaml

# Build the model
alloy-model-forge build fcc_rectangular_cell.yaml --output output/rectangular

# Validate the exported structure
alloy-model-forge validate output/rectangular/model.extxyz output/rectangular/specification.yaml

# Inspect project metadata
alloy-model-forge project-info output/rectangular
```

The reference model contains 480 atoms, passes validation, and has a minimum nearest-neighbor distance of approximately 2.546 Å. Run `alloy-model-forge --help` for the available commands and options.

### Python API

```python
from alloymodelforge import build_model, load_specification

specification = load_specification("fcc_rectangular_cell.yaml")
result = build_model(specification)
result.write_outputs("output/rectangular-cell")
```

## Example models

Get the YAML files from the [1.0.1 examples directory](https://github.com/caojian1134/AlloyModelForge/tree/v1.0.1/examples).

| File | Structure | Use |
|---|---|---|
| `fcc_rectangular_cell.yaml` | FCC cell with sides 14.4 × 18.0 × 21.6 Å | Installation and file format checks |
| `hcp_ti_single_crystal.yaml` | HCP Ti single crystal | HCP geometry and c/a checks |
| `fcc_polycrystal.yaml` | FCC polycrystal | Grains, boundaries, and random orientations |
| `fcc_bcc_dual_phase.yaml` | FCC/BCC dual-phase polycrystal | Phase assignment and interface validation |
| `fcc_bcc_spherical_precipitate.yaml` | Spherical BCC precipitate in an FCC matrix | Precipitate region checks |
| `fcc_bcc_hcp_core_shell.yaml` | HCP core and BCC shell in an FCC matrix | Radial core–shell validation |
| `fcc_cocrfeni_native_sqs.yaml` | CoCrFeNi FCC Native SQS | SRO optimization benchmark |
| `fcc_polycrystal_region_sqs.yaml` | Region-constrained SQS in a polycrystal | Joint grain-interior and grain-boundary constraints |
| `fcc_bcc_hcp_core_shell_directional_sqs.yaml` | Core–shell model with directional SRO and triplet targets | Advanced method validation |

## YAML configuration

This example builds a single-crystal CoCrFeNi model with Native SQS.

```yaml
name: CoCrFeNi FCC example
random_seed: 19
box:
  lengths: [14.36, 14.36, 14.36]
  periodic: [true, true, true]
phases:
  - name: FCC
    structure: fcc
    lattice_parameter: 3.59
    fraction: 1.0
    composition: {Co: 0.25, Cr: 0.25, Fe: 0.25, Ni: 0.25}
grains:
  number: 1
  orientations: identity
chemistry:
  method: native_sqs
  neighbor_shells: 2
  steps: 10000
  restarts: 1
analysis:
  ovito_enabled: true
  methods: [cna, ptm]
  rdf_enabled: true
output:
  formats: [extxyz, lammps-data, vasp, cif]
```

- Use three positive values in ångströms for `box.lengths`.
- The phase fractions must sum to 1. The elemental fractions within each phase must also sum to 1.
- Give each phase a unique name. Reference the target phase by name in an inclusion.
- Record the input, software version, and random seed to reproduce a model.
- When using SQS, record the objective values before and after optimization so that improvements can be assessed quantitatively.

See the [example inputs](examples/) and the [Native SQS method guide](docs/NATIVE_SQS_METHOD.md) for advanced constraints.

## Output files

| File | Contents |
|---|---|
| `model.extxyz` | Primary structure with element, grain, phase, region, and structural labels |
| `model.data` | LAMMPS data file |
| `POSCAR` | VASP structure file |
| `model.cif` | CIF structure file |
| `specification.yaml` | Normalized input specification |
| `specification.json` | JSON input specification for Web jobs |
| `metadata.json` | Version, structure fingerprint, SQS, OVITO, and validation metadata |
| `validation.json` | Independent structure validation report |
| `optimization-history.csv` | SQS optimization trace when enabled |
| `output-roundtrip.json` | Integrity checks after reading the exported files back |

- `PASS` means the specified construction checks passed.
- `WARNING` means the structure was built and some checks require interpretation.
- `FAIL` means the structure has an unacceptable composition, geometry, or output issue.

Small randomly oriented polycrystals can produce warnings because their orientations are incommensurate with the periodic cell, their interface fraction is high, or some contacts are short. For publication models, assess size sensitivity, report warnings, and document the planned relaxation.

## Testing and scientific validation

Run the validation scripts from a source checkout after setting up the [scientific Conda environment](ENVIRONMENT.md).

### Regression tests

```powershell
conda run -n alloymodelforge-dev pytest -q
```

The `v1.0.1` wheel passed the installed-package and model-building checks on Ubuntu with Python 3.11 and Windows with Python 3.13. [Release verification](https://github.com/caojian1134/AlloyModelForge/actions/runs/47265634154)

### Reproducibility check

```powershell
conda run -n alloymodelforge-dev python scripts\reproducibility_check.py
```

This script compares the atom count, composition, minimum distance, validation status, and structure SHA-256 fingerprint for a fixed input.

### Web end-to-end test

Start the Web service in one terminal.

```powershell
powershell -ExecutionPolicy Bypass -File scripts\run-web.ps1
```

In a second terminal, run the validation script.

```powershell
conda run -n alloymodelforge-dev python scripts\validate_web_workflows.py
```

The script submits eight model-building jobs via the Web API and checks their outputs, previews, reports, and structure validation. It writes the report to `validation-output/web-e2e/report.json`.

### Scientific and publication benchmarks

```powershell
conda run -n alloymodelforge-dev python scripts\scientific_validation.py --output scientific-validation.json
conda run -n alloymodelforge-dev python scripts\ovito_gold_standard.py
conda run -n alloymodelforge-dev python scripts\publication_benchmark.py
conda run -n alloymodelforge-dev python scripts\journal_validation.py
```

These scripts cover ideal FCC, BCC, and HCP structures, SQS, CNA/PTM, complex geometries, format round trips, images, and performance. See the [publication and reproducibility workflow](docs/PUBLICATION_WORKFLOW.md) for the scientific scope and acceptance criteria.

### GitHub Actions

The [scientific workflow](.github/workflows/tests.yml) runs headless automated tests and scientific benchmarks in Conda on Ubuntu and Windows. It saves the validation artifacts with each run. Run OVITO Tachyon rendering tests in a local graphical environment with Vulkan support.

## Troubleshooting

### Conda setup is slow or dependencies conflict

Create a dedicated `alloymodelforge-dev` environment from [environment.yml](environment.yml). Update an existing environment with the commands in the [scientific environment guide](ENVIRONMENT.md#reproduce-version-101-from-source).

### The CLI shows garbled text on Windows

```powershell
$env:PYTHONUTF8="1"
$env:PYTHONIOENCODING="utf-8"
alloy-model-forge --help
```

The repository's PowerShell scripts set both variables.

### The Web interface will not open

Keep the server terminal running and check its health endpoint.

```powershell
Invoke-RestMethod http://127.0.0.1:8765/api/health
```

If the port is in use, start the service with `alloy-model-forge-web --host 127.0.0.1 --port 8766 --no-browser`.

### The 3D viewer is blank

Check that the job finished and produced `model.extxyz`. Check WebGL support and inspect the browser console. You can open the exported structure in OVITO for independent inspection and rendering.

### OVITO analysis is unavailable

```powershell
conda run -n alloymodelforge-dev python -c "import ovito; print(ovito.version_string)"
```

For the Conda workflow, use the OVITO build specified in `environment.yml`. Each environment should use a single OVITO distribution so its Qt libraries are consistent.

### The model has a WARNING status

Inspect the report for incommensurate periodic seams, a high interface fraction, short contacts, or a small model size. Evaluate how the warnings change with the model size and plan any relaxation before the downstream simulation.

## Repository layout

```text
AlloyModelForge/
├── src/alloyforge/          # Model builders, SQS, validation, and CLI
├── src/alloymodelforge/     # Public Python API
├── src/alloyforge_web/      # FastAPI service and bilingual Web interface
├── examples/                # YAML input examples
├── tests/                   # Unit, integration, and scientific tests
├── scripts/                 # Reproducibility, Web, and publication checks
├── benchmarks/              # Benchmark definitions
├── docs/                    # Methods and publication workflows
├── .github/workflows/       # Tests and package publication
├── environment.yml          # Scientific Conda environment
├── pyproject.toml           # Python packaging and entry points
├── CITATION.cff             # Citation metadata
├── CONTRIBUTING.md          # Contribution guide
└── LICENSE                  # MIT License
```

## Citation, contributions, and license

If you use AlloyModelForge in your research, cite the software using the metadata in [CITATION.cff](CITATION.cff).

Issues and pull requests are welcome. For changes to scientific methods, include a physical invariant, an independent reference result, or an interpretable numerical benchmark. [Contribution guide](CONTRIBUTING.md)

AlloyModelForge is released under the [MIT License](https://github.com/caojian1134/AlloyModelForge/blob/main/LICENSE). License notices for the bundled [3Dmol.js 2.5.5](https://www.npmjs.com/package/3dmol/v/2.5.5) viewer are in `src/alloyforge_web/static/`.

## Further reading

- [Scientific environment and reproducibility fingerprint](ENVIRONMENT.md)
- [Native SQS method guide](docs/NATIVE_SQS_METHOD.md)
- [Short-range order and Native SQS research notes (Chinese)](docs/SRO_ALGORITHM_RESEARCH.md)
- [Publication and reproducibility workflow](docs/PUBLICATION_WORKFLOW.md)
- [GitHub releases](https://github.com/caojian1134/AlloyModelForge/releases/latest)
- [Changelog](CHANGELOG.md)
