# What changed in version 2 of the sources, and why

Version 2 of the SENSEI sources contains the methodology used for the
results of the JWRPM paper and its Supplemental Materials. Compared with the
December 2025 tree (version 1.x of this repository), the changes fall into
three groups:

1. a **more robust numerical method** in the multi-period state estimator;
2. a **reformulated calibration** that is well posed and deterministic;
3. **small additions** to the synthetic-measurement generator and to the logs.

Every change is controlled by an environment variable named `SENSEI_*`. The
values that define the paper's methodology are **switched on by default**, so
you do not have to set anything to reproduce the paper. The defaults are set
by a constructor in `core/functions_SENSEI.c` (`sensei_v6_defaults`) that runs
before `main()`:

* A variable you define yourself always wins over the default.
* `SENSEI_V6_DEFAULTS=0` switches all defaults off. The programs then behave
  as the version 1 executables did, bit for bit.

Each program prints one line at start-up on standard error:
`[v6] metodologia del articulo: 17 valores por defecto aplicados`.

The comments in the code carry tags such as `[v3a]` or `[v5b]`. Each tag
names the development build in which that piece was introduced and validated.
The validation record is summarised in §4.

---

## 1. Multi-period state estimation

### 1.1 Finite-difference Jacobian (`[v3a]`)

The Jacobian is computed by finite differences, perturbing one unknown and
re-running EPANET for each column. In version 1 the perturbation was 0.2 % of
the current value, as a forward difference. For nodes with a small demand this
meant steps of about 1e-4 m³/h.

That is below the noise floor of EPANET's hydraulic solver (`ACCURACY 0.01`)
and of the one-second time quantisation of control events. The columns were
therefore dominated by noise. The estimates jumped by up to 0.4 posterior
standard deviations when an input changed in its ninth decimal.

Version 2 uses:

| variable | default | meaning |
|---|---|---|
| `SENSEI_FD_EPS` | `1` | relative step, in % |
| `SENSEI_FD_HMIN` | `0.02` | absolute floor of the step for demands (m³/h) |
| `SENSEI_FD_HMIN_TANK` | `0.02` | absolute floor of the step for tank levels (m) |
| `SENSEI_FD_CENTRAL` | `1` | central instead of forward differences |

With these settings the numerical noise is at most 4 % of a posterior
standard deviation in every case of the paper, against 44 % before. The fit
(SWSE) is unchanged within about 1 %.

### 1.2 State carried to the next period (`[v3b]`)

At the end of each period the status of pumps and valves is read from the
last EPANET run. If Levenberg–Marquardt ended by exhausting its attempts,
that run was a *rejected* trial step. The next period then started from a
state that did not belong to the accepted solution.

With `SENSEI_LM_STATEFIX=1` (the default), the accepted solution is
re-imposed and re-simulated before the state is read. The log reports
`max|g - g_accepted|`, which must be 0.

---

## 2. Calibration

The calibration in version 1 was neither unique nor deterministic. Two
problems caused this:

* demand patterns and base demands were released together, which leaves one
  exact null direction per pattern;
* a perturbation of 1e-9 m in a single measurement moved the calibrated
  parameters by tens of standard deviations.

Version 2 fixes the numerical defects and reformulates the demand parameters.

### 2.1 Numerical fixes

| variable | default | what it does |
|---|---|---|
| `SENSEI_CAL_STATEFIX` | `1` | Saves the last **accepted** solution. Version 1 could save the last rejected trial step. |
| `SENSEI_CAL_YRESTORE` | `1` | Restores each pump-curve head after its Jacobian column. Version 1 accumulated the perturbations of all earlier columns. |
| `SENSEI_CAL_CURVECHECK` | `1` | Before a trial pump curve is sent to EPANET, checks it with EPANET's own `powercurve()` test. An invalid curve is not tried, so the project is never left closed. |
| `SENSEI_CAL_FD_CENTRAL` | `1` | Central differences in the eleven Jacobian blocks. Falls back to forward differences where the backward point leaves the domain. |
| `SENSEI_CAL_LMFIX` | `1` | A stage converges only if a step taken with λ ≤ λ_init improves the objective by less than `SENSEI_CAL_RELTOL`. Version 1 counted a negligible step taken with λ = 10⁴ as convergence. |
| `SENSEI_CAL_RELTOL` | `1e-6` | Tolerance of the rule above. |
| `SENSEI_CAL_MEMFIX` | `1` | Corrects an index used when cleaning flow pseudo-zeros, which was negative for the first period. |

Two memory bounds are always active, independently of any variable:

* the negative index in the uncertainty propagation;
* a `cholmod_realloc` call that did not enlarge two of the three arrays.

These caused intermittent heap corruption (exit codes `0xC0000374` and
`0xC0000005`) after the calibrated model had been written.

### 2.2 Demands: volume per DMA and mean-preserving patterns

Each node's demand is `q_j(t) = b_j · p_k(t)`, where `k` is the DMA of node `j`.

* `SENSEI_CAL_PATNORM=1`: each pattern is normalised to mean 1. Its mean is
  transferred to the base demands, so `q` does not change.
* `SENSEI_CAL_PATPROJ=1`: patterns are updated only in directions that keep
  their mean equal to 1. The Jacobian is projected (`J ← J·Π`, with
  `Π = I − 11ᵀ/T` per pattern), and so is the Levenberg–Marquardt step.
  Raising one hour is thus always compensated by the other hours. Posterior
  standard deviations are computed as `sqrt(diag(Π P Π))`.
* `SENSEI_CAL_BDDMA=1`: base demands are no longer free node by node. One
  multiplier per DMA scales them, `b_j ← b_j (1 + d_k)`. The spatial
  distribution of the seed model is kept, and the multipliers adjust the
  volume of each DMA.

Pattern shape and DMA volume are therefore separate parameters and can be
estimated together in one stage. Releasing the 187 nodal base demands, with
or without a prior, was tested and was not reproducible: the SWSE differed by
6–41 % between runs whose inputs differed by 1e-9.

`SENSEI_CAL_PATSEP=1` (off by default) refuses a stage that releases patterns
and base demands together. It is only useful with `SENSEI_CAL_BDDMA=0`.

### 2.3 Prior information (ridge) and variance-component estimation

With `SENSEI_CAL_PRIOR=1`, every released parameter θ_j gets a pseudo-measurement
equal to its seed value θ₀_j, with standard deviation `sd_j`. The objective becomes

    SWSE_data + α · Σ ((θ_j − θ₀_j) / sd_j)²

| variable | default | parameter |
|---|---|---|
| `SENSEI_CAL_PRIOR_ALPHA` | `15` | global α |
| `SENSEI_CAL_PRIOR_ALPHA_<T>` | (global α) | α for group T: `PAT`, `BD`, `X`, `Y`, `VAL`, `IR`, `DW`, `HW`, `ITL`, `TD` |
| `SENSEI_CAL_PRIOR_CV_PAT` | `0.10` | patterns (absolute sd, as they have mean 1) |
| `SENSEI_CAL_PRIOR_CV_BD` | `0.20` | base demands / DMA multipliers |
| `SENSEI_CAL_PRIOR_CV_X`, `_Y` | `0.05` | pump-curve flows / heads |
| `SENSEI_CAL_PRIOR_CV_VAL` | `0.20` | valve settings |
| `SENSEI_CAL_PRIOR_SD_IR` | `10` | individual roughness (absolute) |
| `SENSEI_CAL_PRIOR_CV_DW` | `0.10` | Darcy–Weisbach roughness per cluster |
| `SENSEI_CAL_PRIOR_SD_HW` | `10` | Hazen–Williams coefficient per cluster (absolute) |
| `SENSEI_CAL_PRIOR_CV_ITL` | `0.10` | initial tank levels |
| `SENSEI_CAL_PRIOR_CV_TD` | `0.02` | tank diameters |

**Levenberg–Marquardt.** The prior enters the step as
`(G + Λ + μ·diag(G+Λ)) Δ = JᵀW r − Λ(θ − θ₀)`. Trial steps are accepted on
the total objective.

**Uncertainty.** The reported standard deviations are Bayesian posterior
ones, from `P = (G + Λ)⁻¹`. The log also reports, for each group:

* the diagonal of the resolution matrix, `R_jj = 1 − Λ_j P_jj`;
* a Helmert variance-component estimate (lines `[v4c] VCE` and
  `[v5b] VCE grupo <T>`), which gives the α the data would ask for.

The default α = 15 is the fixed point of that estimate for the C-Town
calibration of the paper.

### 2.4 Stages used in the paper

`examples/calibration/C-town_Calib_Example/options.csv` defines five
consecutive stages, repeated in a loop until the objective stops improving:

1. demand volume per DMA together with the pattern shapes;
2. Hazen–Williams coefficient per DMA;
3. setting of valve V2;
4. pump-curve heads (the flow coordinates stay fixed: three heads determine
   the three parameters of `H = A − B Q^C`);
5. tank diameters.

The configuration file uses `max_it 20`, `max_attempts 10`, `tol 1e-7` and
`epsilon 1`. The seed model is `C-town_seed.inp`.

`SENSEI_CAL_MAXIT` and `SENSEI_CAL_MAXATT` override `max_it` and
`max_attempts` for experiments.

---

## 3. Synthetic measurements and logs

**`GenerarMedidas_Multiperiod_SENSEI` (`[v6b]`).** The scenario used to be
edited into the code. It is now read from the environment:

| variable | default | meaning |
|---|---|---|
| `SENSEI_GEN_PATH`, `SENSEI_GEN_INP` | values of the config file | folder and network |
| `SENSEI_GEN_EMITTER_NODE` | `J59` | node with an emitter; `-` for none |
| `SENSEI_GEN_EMITTER_COEF` | `1.0` | emitter coefficient |
| `SENSEI_GEN_EMITTER_TIME` | `25200` | activation time (s) |

The random seed stays `srand(100)`.

**Additional log lines (`[v6c]`, standard error only):**

* the final SWSE of each period;
* the flow leaving the emitter node at the start of each period. Table 3 of
  the paper is assembled from these lines;
* from the generator, the true leaked flow.

---

## 4. Diagnostic switches (off by default)

These variables do not affect results. They were used to locate the problems
described above.

| variable | effect |
|---|---|
| `SENSEI_TRACE=<folder>`, `SENSEI_TRACE_PERIODS=a-b` | dumps every Jacobian simulation (pump/valve events, solver statistics) |
| `SENSEI_FDSTUDY=<period>` | recomputes the first Jacobian of that period with several steps, for a step-size study |
| `SENSEI_INITH=10` | re-initialises flows before each simulation (shown to have no effect) |
| `SENSEI_LM_MAXATT`, `SENSEI_LM_MAXIT` | override attempts and iterations of the state estimator |
| `SENSEI_INTERACTIVE=1` | pause at each stage, as described in `build/BUILD.md` |

### Validation record, in short

* **Switches off.** Each change was added in its own build. Each build was
  checked to give byte-identical outputs to the version 1 binaries when its
  switches were off. `SENSEI_V6_DEFAULTS=0` restores that state.
* **State estimation.** With the defaults, the multi-period estimates move by
  at most 0.11 posterior standard deviations under a perturbation of 1e-9 to
  1e-4 m of one measurement. Version 1 moved them by up to 9.
* **Toy networks.** The snapshot examples give exactly the published numbers.
* **Calibration.** It is deterministic for a given binary and BLAS kernel, and
  two different seed files give a byte-identical calibrated model. It remains
  sensitive to floating-point rounding: a different BLAS kernel changes the
  final SWSE by about 10 %. This is why the reproduction script fixes
  `OPENBLAS_CORETYPE=Nehalem` and one thread.
* **Second computer.** The complete set of results was reproduced byte for
  byte on a second Windows computer with the deposited reproduction package.
