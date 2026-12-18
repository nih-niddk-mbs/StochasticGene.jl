# Changelog

## 2.3.0

- Added `CrossCorrelationRegularizer` (subtype of `AbstractRegularizer`) for coupled
  Metropolis–Hastings trace fits, enabling weighted penalties on finite-trace-centered
  (or population) reporter and binary ON cross-covariance and autocovariance while
  keeping reported raw likelihoods, ML selection, and AIC unpenalized.
- Sped up `kolmogorov_forward` and `kolmogorov_backward` and set `method = :auto`
  (dispatched via `select_kolmogorov_method`) as the default across trace HMM and
  fitting entry points:
  - Replaced allocating RHS updates in `fkf!`, `fkb!`, and `fevolve!` with in-place `mul!`.
  - Added `:uniformization` (sparse uniformization with Horner evaluation and BLAS-aware
    cost-optimal scaling-and-squaring — strictly nonnegative, machine-precision exact,
    and logarithmic in stiffness) and `:exp` (single-allocation `LinearAlgebra.exp!`
    with `_matrix_exp_dispatch` fallback for AD/generic types).
  - `:auto` selects `:uniformization` for sparse CTMC generators and `:exp` otherwise;
    `:tsit5` and `OrdinaryDiffEq` algorithms (e.g. `Tsit5()`) remain supported.
- Fixed non-hierarchical coupled `ll_hmm` to filter out unobserved hidden units
  (`reporter.n == 0`) when `observed_units` is not explicitly specified, matching the
  hierarchical path.

## 2.2.2

- Correct first-passage propagation for dwell histograms with a positive lower
  cutoff: entrance distributions are specified at physical time zero, not reset
  at the first saved time. Standardize ODE/eigen outputs as time-by-state arrays,
  tighten default ODE tolerances, and fall back to matrix exponentials for an
  ill-conditioned eigenbasis.
- Normalize subsetted entrance flux. Histogram likelihoods preserve tiny positive
  probabilities and reject impossible occupied bins while safely handling empty
  zero-probability bins, in both primal and AD paths.
- **Compatibility change:** dwell histogram labels must be positive right edges.
  The simulator requires uniform `dt:dt:T` grids. Check historical bin definitions
  before conversion; zero-start labels are not shifted automatically.
- Preserve the existing window-conditioned probability-mass interpretation;
  censoring and overflow are not inferred. Add analytic, gradient, and numerical
  regression checks and document validation against simulations and HJ refits.

## 2.2.1

- `fit_traces` now defaults to `samplesteps=40_000` and `warmupsteps` equal to `samplesteps`.
  In simulated tests the shorter warmup gave worse convergence, and no warmup left the sampler in
  a bad mode. No change to `fit`.
- `fit_traces` now defaults to raw intensities (`zeromedian=false`) and estimates `noisepriors`
  from the data. Normalized traces with fixed default noise priors biased the fitted rates in
  simulated tests when the real noise differed.

## 2.2.0

- Added `fit_traces` and `demo_traces` for live-cell traces from a folder, a list of files or
  in-memory intensity vectors. Trace fits default to adaptive warmup (half of `samplesteps`).
- Added the documentation page "Choose a model and data" (data types, starting models, units
  and file formats) and tests for the quick-start functions. `fit` is unchanged.

## 2.1.1

- Capped `EnzymeCore` at 0.8.26. `DiffEqBase` 6.218 (its final release) calls
  `EnzymeRules.has_easy_rule`, which `EnzymeCore` 0.8.27 removed, so fresh installs
  printed an extension-loading error each time Julia loaded the package. Fits were
  unaffected. `EnzymeCore` is now a declared dependency only to carry this bound.

## 2.1.0

- Added `demo()`, `fit_rna`, `rna_histogram`, `describe_fit` and `fit_summary`
  for quick-start RNA histogram fits; `fit` is unchanged.
- Integrated optional transient master-equation solvers (closure, Taylor and
  exponential-Taylor variants, Richardson and pure-BD Strang splitting,
  state-dependent decay) and a layout-checked block-Thomas steady-state solver.
  Defaults are unchanged.
- Included the optional joint-residence regularizers, non-hierarchical batched
  likelihoods, centered exGaussian emissions and the correlation-stack
  consolidation previously on `main`. See `docs/src/release_notes.md` for details.

## 2.0.7

- Fixed a crash in hierarchical fits with no fitted individual parameters,
  including coupled models retaining fixed per-trace noise. The empty
  hierarchical conditional log density now correctly contributes zero.
- Added the opt-in `likelihood_executor=:batched` MH executor for supported
  hierarchical trace models sharing a transition matrix. It batches forward
  recursions across traces and uses two-frame buffers. The default remains
  `:fast`; the model, priors, and transition solver are unchanged.
- Added scalar-versus-batched regression checks and distributed fit validation.

The newer per-chain emission caching and automatic batch-size tuning remain
on the performance branch and are not included in this release.

## 2.0.6

Correctness patch for the theoretical trace-centering postprocessor:

- `write_correlation_functions_centered` raised a `MethodError` instead of the
  documented `ArgumentError` when a correlation file did not cover the full
  requested trace window, because its diagnostic `@warn` used an invalid
  backslash line continuation that Julia parsed as a division operator.
- `write_correlation_functions_centered_folder` (and the folder form of
  `write_correlation_functions_centered`) silently skipped existing
  `crosscorrelation-global_*` files instead of trace-centering them.
- Fixed a `MethodError` in the legacy trace-centering path
  (`_trace_center_legacy_correlation!`) caused by building its column/mean-product
  lookup as a tuple of pairs instead of a `Dict`.
- Unified the column convention between the legacy and generalized correlation
  CSVs: `cc_ON`/`cc`, `ac1_ON`/`ac_x`, etc. now always hold the raw,
  uncentered moment (unchanged meaning in every file), and a `cc_ON_centered`/
  `cc_centered`, `ac1_ON_centered`/`ac_x_centered`, etc. companion column is
  always present holding the centered covariance — a simple mean-product
  subtraction in base/global-centered files, or the full finite-window
  trace-centering result in trace-centered files. Previously the legacy schema
  conflated the two, storing a centered-plus-mean-product hybrid directly in
  `cc_ON` for trace-centered output.

## 2.0.5

Correctness patch for legacy hierarchical trace models:

- Evaluate individual hierarchy distributions entirely in physical parameter
  space, after the inverse sampling transforms have been applied.
- Interpret the first hierarchical block as population means and the second as
  positive coefficients of variation. Positive individual parameters use a
  log-normal conditional distribution parameterized by arithmetic mean and CV;
  signed individual parameters use a normal conditional distribution.
- Include the individual inverse-transform Jacobian exactly once in the
  posterior density sampled by MH, NUTS, and ADVI.
- Keep HMM methods responsible only for the observation likelihood. Hierarchy
  terms are now assembled by the higher-level trace likelihood, including grid
  models, while pointwise trace terms remain data-only for WAIC.

This corrects mixed-coordinate hierarchy calculations present from version
1.5.0 through 2.0.4. Hierarchical posterior values and fitted results can change.
Existing rate and info files are not rewritten; continuing an old run uses its
saved physical rates as an initial condition for the corrected posterior.

## 2.0.4

ON/OFF dwell-time output improvement:

- Write the directly calculated `ON_CDF` and `OFF_CDF` alongside the existing
  normalized PDF columns.
- Add uniform `bin_size` and `maxtime` options, in minutes, to the key-based and
  legacy folder generators. Use `bin_size=100/60` for 100-second frames.
- Include `SimON_CDF` and `SimOFF_CDF` when simulation output is requested.

Existing `ON` and `OFF` PDF columns and direct explicit-bin calls are preserved.

## 2.0.3

Correctness and documentation patch for coupled simulation:

- Make coupled simulation use the same connection semantics as fitting for
  multiple target transitions, reciprocal coupling, hidden three-unit models,
  and repeated entries in the unit-model map.
- Support both RNA reporter coupling definitions: `Rany` applies one coupling
  factor when any reporter position is occupied, whereas `Rsum` adds one
  contribution for every occupied reporter position.
- Generalize stationary-state indexing beyond two units and preserve coupled
  `a_grid` settings in trace simulation.
- Validate coupled model maps, rate/noise vector lengths, and coupling sign
  metadata instead of silently interpreting malformed inputs.
- Replace obsolete coupled-simulator examples and document the canonical
  `(unit_model, connections[, sign_modes])` representation and rate layout.

These changes can alter simulated trajectories from coupled models that use
multiple connections, `Rany`/`Rsum`, reciprocal coupling, hidden units, or a
reused model definition. Fit output formats are unchanged.

## 2.0.2

Correctness patch for inhibitory and free `Rsum` coupled models:

- Constrain a tied `Rsum` coupling shared by `m` simultaneously occupiable R
  positions to `γ > -1/m`, rather than constraining each expanded connection
  independently to `γ > -1`.
- Apply the overlap-dependent bound in both ordinary and hierarchical fits,
  including fixed-effect detection of tied R-position connections.
- Keep default inhibitory `Rsum` priors strictly inside the valid interval for
  models with any number of R steps.
- Preserve the ordinary `γ > -1` bound for `Rany` and for tied couplings whose
  source states are mutually exclusive.

Existing `Rsum` rate files fitted with earlier releases are not rewritten
automatically. If a historical fitted coupling has `1 + mγ <= 0`, truncate or
otherwise migrate the starting value into the open interval before continuing
the fit. Explicit `Rsumk` and `Ranyk` CSV tokens can be used to distinguish the
two coupling definitions in new workflows.

## 2.0.1

Correctness patch for coupled simulation and correlation analysis:

- Correct theoretical correlation centering, including unit-2
  autocorrelation centering, so centered correlations decay to zero.
- Correct coupled simulation when multiple connections affect the same target
  transition.
- Correct event-count and physical-time burn-in sequencing so recorded traces
  begin from the equilibrium-time distribution rather than a reaction epoch.
- Correct sparse simulated trace endpoints.
- Add `nexperiments` to `simulate_trials` for threaded, repeated-experiment
  ON-ON correlation validation and finite-experiment intervals.

## 2.0.0

StochasticGene 2.0 consolidates the inference, shared-parameter, analysis, and
batch-generation work developed on the 1.11 release line. See the
[2.0 release notes](docs/src/release_notes.md) for highlights and migration
guidance.

## 1.11.0

Beta release for the 2.0 inference and workflow stack.

## 1.10.1

Previous stable release.
