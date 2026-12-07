# SENSEI: Smart watEr NetworkS using artificial intEllIgence (SENSEI_Software)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23087359.svg)](https://doi.org/10.5281/zenodo.23087359)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

![Funding](docs/ProjectFunding.png)

This repository contains the **SENSEI software** released in the context of the project:

> **SENSEI: Smart watEr NetworkS using artificial intEllIgence** (code **CNS2022-135472**), funded by **MCIN/AEI/10.13039/501100011033** and the European Union **«Next Generation EU»/PRTR**.

SENSEI provides **three Windows tools** for **model calibration** and **state estimation (SE)** of water distribution networks modelled with EPANET (`.inp`), using measurements and pseudomeasurements stored in `.csv` files:

1. **Calibration**: multi-period, Levenberg–Marquardt, organised in stages, with prior information and variance-component estimation;
2. **Multiperiod (pseudo-dynamic) State Estimation**: sequential over time periods coupled through tank storage, Levenberg–Marquardt;
3. **Snapshot (instantaneous) State Estimation**: a single time instant, Gauss–Newton.

All three solve the same weighted least-squares problem under different partitions of the unknowns, use EPANET as the hydraulic oracle, and return posterior standard deviations and normalised residuals.

The repository also contains the C sources, the example datasets with reference outputs, and a self-contained package that regenerates every numerical result and every result figure of the companion paper (see **Reproducing the paper results**).

The user guides are the **authoritative reference** for inputs, configuration and outputs. Each tool has a guide in English and one in Spanish:

| Tool | English | Spanish |
|---|---|---|
| Calibration | `Calibration_UserGuide_ENG.pdf` | `Calibracion_GuiaUso_ESP.pdf` |
| Multiperiod SE | `Multiperiod_SE_UserGuide_ENG.pdf` | `EE_Multiperiodo_GuiaUso_ESP.pdf` |
| Snapshot SE | `Snapshot_SE_UserGuide_ENG.pdf` | `EE_Instantanea_GuiaUso_ESP.pdf` |

The same guides are included in each tool's ZIP.

---

## What is new in version 2.0.2

The reproduction package and `examples/README.md` now refer to the tables and figures of the main text by the numbers they have in the submitted paper: the hourly objective is Table 1, the leak candidates Table 2 and the residual histograms Fig. 2 (earlier releases used the numbering of a longer draft). The two result files are renamed accordingly, `Table1_hourly_objective.csv` and `Table2_candidates.csv`. Nothing else changes.

## What is new in version 2.0.1

The reproduction package now also draws the result figures of the paper and its Supplemental Materials (Fig. 2 and Figs. S3–S7) and recomputes the numbers quoted in the text, as step 6 of `run_all.py` (`make_figures.py`), and compares the data behind them with the deposited reference. The executables, inputs and numerical results are those of version 2.0.0, unchanged.

## What is new in version 2.0.0

Version 2 contains the methodology used for the results of the JWRPM paper and its Supplemental Materials. [`src/METHODOLOGY.md`](src/METHODOLOGY.md) explains every change, why it was made and how it was validated. In short:

- **Multiperiod SE: a robust finite-difference Jacobian.** The step is 1 % of the current value with an absolute floor of 0.02, with central differences. The version 1 step was below EPANET's numerical noise for small demands. The state at the end of each period is also taken from the *accepted* solution.
- **Calibration: a well-posed, deterministic formulation.**
  - Demand patterns have mean 1 and are updated only in mean-preserving directions; one multiplier per DMA scales the base demands. Volume and pattern shape are thus separate parameters.
  - Every released parameter has a prior centred on the seed model (α = 15), with Helmert variance-component estimation per parameter group. Reported standard deviations are Bayesian posterior ones, and the log gives the resolution of each parameter, i.e. how much of it comes from the data.
  - Several defects of version 1 are corrected (saving a rejected trial step, accumulated pump-curve perturbations, a premature convergence test, two memory bounds).
  - The example uses five stages: DMA volumes and pattern shapes, Hazen–Williams coefficient per DMA, valve V2, pump-curve heads, and tank diameters.
- **Leak diagnosis.** The emitter coefficient of each candidate node is fitted by a one-dimensional search (grid plus golden section) on the objective of the leak window, and is reported with its standard deviation. The search is driven by the reproduction script; `Emitter_Optimization_Multiperiod_SE.c` stays in `src/` but is not used for the paper.
- **Measurement generator.** `GenerarMedidas_Multiperiod_SENSEI.exe` now reads the scenario (network, emitter node, coefficient, activation time) from `SENSEI_GEN_*` environment variables, and ships in `Multiperiod_SE.zip`.
- **Defaults.** All of the above is **on by default**: the executables reproduce the paper with no settings. `SENSEI_V6_DEFAULTS=0` restores the behaviour of version 1, bit for bit.

The configuration files, input formats and output files of version 1 remain valid.

---

## Archived releases and persistent identifier

Every tagged release of this repository is **automatically archived in [Zenodo](https://zenodo.org/)**, which mints a persistent DOI for it. The Zenodo record links back here, and the DOI badge above resolves to the archive.

Two kinds of DOI exist, and they are not interchangeable:

| DOI | Resolves to | Use it when |
|---|---|---|
| **Concept DOI**: [10.5281/zenodo.23087359](https://doi.org/10.5281/zenodo.23087359) | Always the **latest** archived version | Citing SENSEI as a tool, in general |
| **Version DOI**: one per release, e.g. [10.5281/zenodo.23848859](https://doi.org/10.5281/zenodo.23848859) for `v1.2.0` | One **specific** release | Reporting results that must be reproducible against an exact build |

The version DOI of each release is listed on its Zenodo record. The results of the JWRPM paper correspond to **v2.0.2**, whose executables and numerical results are those of v2.0.0; v2.0.1 added the regeneration of the figures and v2.0.2 aligns the table and figure numbers with the paper.

---

## Quick start (Windows)

Each tool is distributed as a ZIP archive, because of GitHub's file size limits.

1. Download `Calibration.zip`, `Multiperiod_SE.zip` or `Snapshot_SE.zip`.
2. **Extract** it (right click → *Extract All…*).
3. Open the extracted folder and run the executable:
   - `Calibration_SENSEI.exe`
   - `Multiperiod_SE_SENSEI.exe` (and, to generate synthetic measurements, `GenerarMedidas_Multiperiod_SENSEI.exe`)
   - `Snapshot_SE_SENSEI.exe`

Each ZIP comes with a worked example and its reference outputs, so a first run can be checked against them.

`SHA256SUMS.txt` lists the SHA-256 of every ZIP and guide at the root of the repository.

---

## Do / Don’t rules (important)

Each executable expects a **fixed-name configuration file** (`config_*.txt`) and relies on the provided `.dll` libraries (EPANET toolkit and linear algebra).

**Do not:**
- delete any `.dll` file;
- rename the configuration file (the `.exe` expects the exact name);
- change the folder structure after extraction (the executable assumes the paths).

**You may:**
- modify measurement and pseudomeasurement `.csv` values;
- rename example folders or files, **as long as you update the names inside the config `.txt`**;
- change the algorithm settings in the config file (recommended only after a first run with the defaults);
- change the methodology through the `SENSEI_*` environment variables described in the guides and in `src/METHODOLOGY.md`.

---

## Repository layout

- `Calibration.zip`, `Multiperiod_SE.zip`, `Snapshot_SE.zip`: the tools (extract to run).
- The six user guides (PDF, English and Spanish).
- `SENSEI_reproduce.zip`: the package that regenerates the paper's results.
- `src/`: **the C sources**, with `src/METHODOLOGY.md`, `src/DEPENDENCIES.md` and `src/build/BUILD.md`.
- `examples/`: the input data and reference outputs of every case study, mapped to the table or figure each one produces (`examples/README.md`).
- `docs/`: documentation assets (funding banner).
- `PROVENANCE.md`: which binary produced which result, and how that was verified.
- `THIRD_PARTY_NOTES.md`: EPANET, SuiteSparse, OpenBLAS and runtime licences.
- `SHA256SUMS.txt`: checksums of the distributed archives and guides.
- `.zenodo.json`, `CITATION.cff`: archival and citation metadata.

After extracting a tool's ZIP you will find the executable(s), the `.dll` dependencies (including `epanet2.dll`), the fixed-name config file, the example folders and the two user guides.

---

## Reproducing the paper results

`SENSEI_reproduce.zip` regenerates every numerical result and every result figure of the paper and its Supplemental Materials from the deposited inputs:

1. If Python 3.12 or 3.13 is not installed, install Python 3.12 from https://www.python.org/downloads/windows/ (64-bit installer), ticking **"Add python.exe to PATH"** in its first screen.
2. Extract the ZIP into a local folder (not one synchronised with a cloud service) on a Windows 10/11, 64-bit computer.
3. Double-click `run_all.bat`. It creates a private Python environment in the package folder, installs there the tested versions of the packages needed for the figures, and runs `run_all.py`.
4. After 1.5–2 hours the script compares its results with the deposited reference (`expected\`) and writes `results\comparison_report.txt`.

The script runs the calibration of C-Town, generates the scenario measurements, runs the multi-period state estimation, the leak screening with the emitter-coefficient search and the toy networks, and draws the figures. `ALL RESULTS REPRODUCED` means that every compared file is byte-identical to the reference or has exactly the same numbers (the data behind the figures within 10⁻³). `README_run_all.md`, inside the package, maps each step to the paper's tables and figures.

The package fixes the BLAS kernel and the number of threads (`OPENBLAS_CORETYPE=Nehalem`, one thread), because the calibration is sensitive to floating-point rounding: with another BLAS kernel the final objective changes by about 10 %. The state-estimation results do not depend on it in any meaningful way.

Before deposit, the complete set of results was reproduced byte for byte on a second Windows computer, and on the authors' computer with executables rebuilt from the published `src/`. See [`PROVENANCE.md`](PROVENANCE.md).

---

## Building from source

The complete C implementation is in [`src/`](src/): seven command-line programs that share two translation units, built with GCC.

```bash
cd src
make -f build/sensei_build.mk
```

**This repository ships no third-party code or binaries in its source tree.** You download EPANET and SuiteSparse yourself, once: **[`src/DEPENDENCIES.md`](src/DEPENDENCIES.md)** says exactly what, from where, and how to verify it.

Then read **[`src/build/BUILD.md`](src/build/BUILD.md)**. It gives the exact toolchain (MSYS2 MinGW-w64, GCC 16.2.0 for version 2, `-g -std=gnu17`, no optimisation), the link line, the runtime DLLs and the note on floating-point reproducibility.

Two things to know before you start:

- **EPANET.** SENSEI links against a private fork of EPANET whose sources we cannot publish. The DLL ships inside the executable ZIPs, from where you can take it; nothing of EPANET is committed here. `DEPENDENCIES.md` §1 explains the options and their consequences.
- **Interactive pauses.** The programs can pause at each stage so you can follow the computation. This is opt-in: set `SENSEI_INTERACTIVE=1` to enable it, and leave it unset to run unattended. Batch reproduction needs it unset.

---

## Tool overview

### Calibration: `Calibration.zip`

**Purpose.** Calibrate an EPANET model with a time series of measurements and pseudomeasurements over **T periods**. The calibration is organised in **stages** defined in an `options.csv` file; the stages are repeated until the objective stops improving.

**Contents.** `Calibration_SENSEI.exe`, `config_calibration.txt` and `C-town_Calib_Example/` (seed model `C-town_seed.inp`, measurements, clusters, the five-stage `options.csv`, and the reference calibrated model).

**Outputs.**
- The calibrated model `.inp`, saved with a timestamp suffix (`*_calibrated_model_YYYYMMDD_hhmmss.inp`).
- An uncertainty `.csv` with the posterior standard deviation of every calibrated parameter.
- In the log, the resolution of each parameter and the variance-component estimate of each group.

### Multiperiod State Estimation: `Multiperiod_SE.zip`

**Purpose.** Estimate the most likely **state** over time given measurements and pseudomeasurements: average demands in each period and tank levels at the start of each period (and at the final instant), and optionally pressures and flows. It runs **sequentially by period**: it simulates one interval at a time and carries the relevant states forward. It can also fit an emitter at a given node from a given period, for leak diagnosis.

**Contents.** `Multiperiod_SE_SENSEI.exe`, `GenerarMedidas_Multiperiod_SENSEI.exe`, `config_multiperiod_SE.txt` and the C-Town examples: two networks, six scenarios (normal operation, bias at tank T3 and its correction, undetected shutdown of pump PU2, two emitter leaks at J59) and the seven leak candidates of Table 3, all with reference outputs.

**Outputs**, saved in `PATH` with timestamps:
- `*_estimated_values_YYYYMMDD_hhmmss.csv`
- `*_normalized_residuals_YYYYMMDD_hhmmss.csv`
- `*_posterior_CV_YYYYMMDD_hhmmss.csv`

### Snapshot State Estimation: `Snapshot_SE.zip`

**Purpose.** State estimation at a **single instant**, useful to see how adding or removing measurements changes the estimate and its uncertainty.

**Contents.** `Snapshot_SE_SENSEI.exe`, `config_snapshot_SE.txt`, and the examples on toy network A (three measurement sets, one of them not observable) and Net1, with reference results.

**Outputs.** One results `.csv` in `PATH` with a timestamp suffix, `<info_File>_results_YYYYMMDD_hhmmss.csv`, with measured values, estimates, posterior CV and normalised residuals.

---

## Citation (please cite if you use SENSEI)

If you use this software (executables, configurations, examples or derived workflows) in academic or technical work, please cite **the archived software release** and, where appropriate, **the publication describing the method**.

### Software

Mínguez, R., Peñas, C., Martínez Alzamora, F., and Montalvo, I. (2026).
**SENSEI: software for model calibration and state estimation in water distribution networks** (Version 2.0.2) [Computer software]. Zenodo.
https://doi.org/10.5281/zenodo.23087359

```bibtex
@software{MinguezEtAl2026SENSEIsoftware,
  title     = {{SENSEI}: software for model calibration and state estimation in water distribution networks},
  author    = {M{\'i}nguez, Roberto and Pe{\~n}as, Carlos and Mart{\'i}nez Alzamora, Fernando and Montalvo, Idel},
  year      = {2026},
  version   = {2.0.2},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.23087359},
  url       = {https://doi.org/10.5281/zenodo.23087359}
}
```

### Method

Roberto Mínguez, Carlos Peñas, Fernando Martínez Alzamora, Idel Montalvo (2026).
**Walking towards digital twins in water distribution networks: SENSEI software tool based on state estimation.**
*Working paper in Statistics and Econometrics* **2026-01** (ISSN 2387-0303).
https://hdl.handle.net/10016/49039

```bibtex
@techreport{MinguezEtAl2026SENSEI,
  title       = {Walking towards digital twins in water distribution networks: SENSEI software tool based on state estimation},
  author      = {M{\'i}nguez, Roberto and Pe{\~n}as, Carlos and Mart{\'i}nez Alzamora, Fernando and Montalvo, Idel},
  year        = {2026},
  institution = {Working paper in Statistics and Econometrics},
  number      = {2026-01},
  issn        = {2387-0303},
  url         = {https://hdl.handle.net/10016/49039}
}
```

GitHub's *Cite this repository* button reads `CITATION.cff` and produces an equivalent citation.

---

## Contact

This repository distributes the **C sources**, the **executables** and the example datasets for replication, use, improvement and adaptation.

Questions, bug reports and patches are welcome as issues and pull requests. For anything else, contact the project leader:

**Roberto Mínguez**, rminguez@est-econ.uc3m.es

---

## License

This repository is released under the **MIT License** (see `LICENSE`).

It depends on **third-party components** distributed under their own licences; see [`THIRD_PARTY_NOTES.md`](THIRD_PARTY_NOTES.md).
