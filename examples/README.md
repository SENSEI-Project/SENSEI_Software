# examples — the datasets behind the published results

This folder holds every case study of the SENSEI paper and its Supplemental
Materials. For each case you get the EPANET model, the measurement files, the
configuration and the output SENSEI produced with the version 2 executables.
Nothing here is third-party: all of it was generated for this work.

If you only want to see the software run, start with
`snapshot_se/Examples_Red1/Example1`: one tank, two pipes, two demand nodes,
and it finishes instantly.

To regenerate **all** of these results in one go and check them byte for
byte, use the reproduction package in `../reproduce/` instead (`run_all.py`).
The reference outputs below are the ones it produces.

---

## How a scenario is run

Each tool reads a configuration file **whose name must not change**, placed
next to the executable:

| Tool | Configuration file |
|---|---|
| `Snapshot_SE_SENSEI` | `config_snapshot_SE.txt` |
| `Multiperiod_SE_SENSEI` | `config_multiperiod_SE.txt` |
| `Calibration_SENSEI` | `config_calibration.txt` |

The file is a list of `key; value` lines. These are the ones that select a
scenario:

```
PATH;        SE_Examples_our_C-town      <- folder holding the case
info_File;   our_C-town.inp              <- the EPANET model
dm_File;     NORMAL/dm_our_C-town.csv    <- demand measurements
wlm_File;    NORMAL/wlm_our_C-town.csv   <- tank water levels
pm_File;     NORMAL/pm_our_C-town.csv    <- pressures
fm_File;     NORMAL/fm_our_C-town.csv    <- instantaneous flows
fm_avg_File; -                           <- window-averaged flows
```

A `-` means "not used" or "take the default". **To switch scenario, change
the four `*_File` lines.**

The executables apply the paper's methodology by default (see
`../src/METHODOLOGY.md`), so no environment variable is needed. To obtain
the same numbers to the last digit on any computer, set
`OPENBLAS_CORETYPE=Nehalem` and `OPENBLAS_NUM_THREADS=1` before running
(`../src/build/BUILD.md` §5).

### Measurement file format

All four kinds share one layout, semicolon-separated, with no header row:

```
ID ; CV ; value(t1) ; value(t2) ; … ; value(tN)
```

- **ID**: the EPANET element identifier (`J411`, `P310`, `T1`, …).
- **CV**: the coefficient of variation of that sensor, which sets its weight.
  The synthetic C-Town sets use `0.05` for demands, `0.01` for tank levels and
  pressures, and `0.02` for flows.
- **value(tᵢ)**: one reading per period. A value of `0.000000` marks a period
  with no reading, not a measured zero.

Tank-level files (`wlm_`) carry one more column than the others. Levels are
recorded at both ends of every window, so a 12-period run has 13 levels.

### Outputs

Each state-estimation run writes three files next to its inputs, with a date
stamp in the name:

- `*_estimated_values.csv`: the estimated state;
- `*_normalized_residuals.csv`: the normalised residuals, which are the
  diagnostic signal;
- `*_posterior_CV.csv`: the posterior coefficients of variation.

The copies committed here, without the date stamp, are the reference outputs
of the paper.

---

## Calibration of C-Town

`calibration/C-town_Calib_Example` and `calibration/config_calibration.txt`.

| File | Content |
|---|---|
| `C-town_seed.inp` | Seed model. All pipes have roughness 120, and pipe P446 has its check valve. |
| `options.csv` | The five stages of the paper: (1) demand volume per DMA together with mean-preserving hourly patterns, (2) Hazen–Williams coefficient per DMA, (3) setting of valve V2, (4) pump-curve heads, (5) tank diameters |
| `dm_`, `wlm_`, `pm_`, `fm_C-town.csv` | 168 hours of measurements |
| `clusters_pipes.csv`, `common_HW.csv`, `common_DW.csv`, `main_pipes.csv` | Roughness clusters (one per DMA) and their starting values |
| `C-town_seed_calibrated_model.inp` | **Reference result**: the calibrated model |
| `C-town_seed_propagation_uncertainty.csv` | **Reference result**: calibrated parameters with their posterior standard deviations |

The configuration uses `epsilon 1`, `max_it 20`, `max_attempts 10` and
`tol 1e-7`. The run takes about 25 minutes.

It produces Tables S6 (pump curves), S10 (valve, roughness per DMA, tank
diameters) and S13 (demand multipliers per DMA). The calibrated model is the
"truth" from which the synthetic C-Town scenarios below were generated.

## Multi-period state estimation on C-Town

`multiperiod_se/SE_Examples_our_C-town` and
`multiperiod_se/config_multiperiod_SE.txt`.

* `our_C-town.inp` is the calibrated model restricted to 12 hours, with a
  10-minute hydraulic step. **All estimations run against this model.**
* `our_C-town_PU2closed.inp` adds `LINK PU2 CLOSED AT TIME 7:25:00`. It was
  used only to *generate* the measurements of the PU2 scenario: the estimator
  is not told that the pump closed, which is the point of that experiment.

The measurements were generated with `GenerarMedidas_Multiperiod_SENSEI`
using seed `srand(100)`. Every scenario therefore shares the same noise before
its fault occurs.

| Folder | Scenario | Produces |
|---|---|---|
| `NORMAL` | no fault | Table 1 col. "Normal", Fig. 2a |
| `BIAS_T3` | T3 level sensor biased +0.20 m | Table 1 col. "T3 bias", Fig. 2b, Table S7 |
| `BIAS_T3_CORREGIDO` | same bias, T3 down-weighted (CV 0.8) | Table 1 col. "T3 corrected" |
| `PU2_CLOSED` | pump PU2 shut at 7:25, not modelled | Table 1 col. "PU2 shutdown", Table S8 |
| `LEAK_J59_emitter1` | emitter of coefficient 1.0 at J59 from 7:00 | Table 1 col. "J59 leak", Table S9 |
| `LEAK_J59_emitter0_1` | the same leak with coefficient 0.1 | Table 1 col. "Small leak", Fig. S7 |
| `LEAK_J59_emitter1_propJ*` | the leak re-estimated with an emitter at each candidate | Table 2 |

The seven `propJ*` folders hold **outputs only**. Their inputs are those of
`LEAK_J59_emitter1`, and each folder contains the configuration file that
produced it. The candidates are the six DMA5 nodes with the largest mean
normalised demand residual over hours 8–12 (Table S9), plus J59, the true
location. Each runs at the coefficient that minimises the objective over those
hours.

That coefficient comes from a one-dimensional search: a grid from 0.2 to 2.6,
then golden-section refinement to 0.002. The search is implemented in
`../reproduce/run_all.py`, step 4. It replaces the
`Emitter_Optimization_Multiperiod_SE` program of version 1, whose
fixed-step gradient descent did not converge reliably.

## Toy networks (Supplemental Materials)

`snapshot_se/` and `snapshot_se/config_snapshot_SE.txt`. These are unchanged
from version 1: the version 2 executables give exactly the same numbers.

| Folder | Produces |
|---|---|
| `Examples_Red1/Example1` | Table S1: recovering solvability |
| `Examples_Red1/Example2` | Table S2: realistic sensor accuracies |
| `Examples_Red1/Example2_NO_OBSERVABLE` | Table S3: observability with low-weight measurements |
| `Examples_Net1` (`*1_*`) | Table S4: leak with emitter 2 at J21 |
| `Examples_Net1` (`*2_*`, `*3_*`) | Table S5: diagnostic re-estimation |
| `Examples_Net1/Net1_RESULTS3_J21/J31/J32.csv` | Table S5: the three candidate locations |

Red1 is toy network A in the Supplemental Materials; Net1 is toy network B.

---

## Two naming notes

`LEAK_J59_emitter0_1` is the case with emitter coefficient 0.1. A comma in a
path is a nuisance in scripts, hence the underscore. `BIAS_T3_CORREGIDO`
("corrected") keeps its original Spanish name.

## Before you can run any of this

You need the executables and an EPANET library. Either extract one of the ZIP
archives at the repository root, which ship both, or build from `../src/`
following `../src/DEPENDENCIES.md` and `../src/build/BUILD.md`.

Run unattended (the default), or set `SENSEI_INTERACTIVE=1` to step through
each stage of the computation.

The version 1 datasets (2025 calibration, previous candidate set) remain
available in release v1.2.0 of this repository and its Zenodo record.
