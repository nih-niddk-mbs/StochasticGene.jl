# Analysis Functions

This page documents the current post-fit analysis surface. It intentionally
lists functions that exist in the package today; older placeholder names such as
`posterior_mean`, `trace_plots`, `profile_likelihood`, and `cross_validation`
are not public StochasticGene APIs.

Most workflows start from files written by [`fit`](fit.md), usually
`rates_*.txt`, `param-stats_*.txt`, `measures_*.txt`, and, for key-based runs,
`info_<key>.jld2`.

## Result Tables

### RNA-style result folders

Use `make_dataframes` when the result folder uses the older RNA-style naming
scheme:

```julia
dfs = make_dataframes(
    "results/HCT116_test",
    "data/HCT116_testdata";
    datatype = "rna",
)
```

Use `write_dataframes_only` to write the returned summaries, or
`write_dataframes` to also write winner tables:

```julia
write_dataframes_only(
    "results/HCT116_test",
    "data/HCT116_testdata";
    datatype = "rna",
)

write_dataframes(
    "results/HCT116_test",
    "data/HCT116_testdata";
    datatype = "rna",
    measure = :AIC,
)
```

These helpers assemble `rates_*.txt`, `param-stats_*.txt`, and
`measures_*.txt` files when `assemble=true`, then add observed RNA moments for
`datatype="rna"` or `datatype="rnacount"`. Fits run with `optimize=true` also
contribute `_Optimized` rate columns, `OptimizedObjective`, and
`OptimizerConverged`; the separate `optimized_*.csv` remains available.

Use the same `rna_truncation` setting used for the fit:

```julia
write_dataframes(
    resultfolder = "results/HCT116_test",
    datapath = "data/HCT116_testdata",
    datatype = "rna",
    rna_truncation = :legacy,
)
```

The four rate rows are sampled maximum likelihood, posterior mean, posterior
median, and last stored sample. The sampled maximum-likelihood row is not the
numerical optimizer result. If `burst=true` was used during fitting,
`burst_*.txt` files are assembled into `burst_*.csv`; if `optimize=true` was
used, `optimized_*.txt` files are assembled into `optimized_*.csv`.
`make_dataframes` does not rerun either calculation.

For G=2 RNA models, burst size is evaluated as `Eject / Rate21` within each
posterior sample before mean, SD, median, and MAD are calculated. This preserves
posterior correlation and means that `BurstMedian` need not equal the ratio of
the two marginal posterior medians.

### Key-based result folders

Use the key-specific helpers when files are named like `rates_<key>.txt` and
the folder contains `info_<key>.jld2`:

```julia
dfs = make_dataframes_key("results/HCT116_test"; datatype = "rna")
write_dataframes_only_key("results/HCT116_test"; datatype = "rna")
```

`make_dataframes_key` preserves the run key in a `Key` column and reads
`info_<key>.jld2` when present to add `Gene`, `Condition`, `Model`, `Nalleles`,
and `DataPath` columns.

## Prediction Helpers

`predictedarray` and `predictedfn` are lower-level likelihood helpers used by
the fitting stack. They generate model predictions for a rate vector, data
object, and model object:

```julia
fits, stats, measures, data, model, options = fit(...)
r = get_rates(stats.medparam, model, false)
pred = predictedarray(r, data, model)
```

Use these only after `fit` has constructed compatible `data` and `model`
objects. For ordinary users, the file-writing functions below are usually more
convenient.

## Trace Predictions

Use `write_traces_key` for modern key-based trace folders:

```julia
write_traces_key("results/5Prime-CRISPR-2026-07-22/")
```

This walks `info_*.jld2`, loads the matching `rates_<key>.txt`, and writes
predicted trace tables. It handles individual and shared-fit outputs by using
the run-spec metadata and the complete rate files associated with each group.

The lower-level `make_traces_dataframe` methods convert model-predicted traces
to `DataFrame`s after the caller has already supplied compatible rates, data,
and model metadata.

## ON/OFF And Residency Outputs

For key-based runs:

```julia
write_ONOFFhistograms_key(
    "results/my-run";
    bin_size = 100 / 60, # 100-second frames; package time unit is minutes
    maxtime = 200.0,
)
write_joint_residence_prob_onoff_key("results/my-run")
write_residency_G_folder("results/my-run")
```

`write_ONOFFhistograms_key` is the key-aware replacement for older
`write_ONOFFhistograms` calls when the folder is organized around
`info_<key>.jld2`. Its CSV contains the historical normalized PDF columns
`ON` and `OFF` plus the directly calculated `ON_CDF` and `OFF_CDF`. Supply
either an explicit `bins` vector or uniform `bin_size` and `maxtime`; all times
are in minutes.

`write_joint_residence_prob_onoff_key` computes ON/OFF joint residence
probabilities from key metadata and matching rate files.

`write_residency_G_folder` computes G-state residence outputs for rate files in
a folder. For key-based folders, prefer keeping the `info_<key>.jld2` files with
the rates so the analysis code can recover model metadata without guessing.

## Correlation Functions

`write_correlation_functions_key` is the modern key-aware entry point for
theoretical correlation functions:

```julia
write_correlation_functions_key(
    "results/coupled-run";
    lags = collect(0:200),
)
```

By default it writes the historical ON/reporter cross-correlation CSV and the
generalized correlation CSV. The generalized path can evaluate arbitrary
observable pairs supported by `correlation_observable`, including ON indicators
and reporter counts.

The file and folder writers share one observable engine. Each model builds its
transition matrix once, caching propagated observables rather than dense matrix
powers at every lag. `write_correlation_functions(folder; ...)` also accepts
modern key-based results; its model defaults apply only to legacy files without
metadata. For a single rate file, use
`write_correlation_functions_file(file; lags=collect(0:200))`.

Built-in emission functions determine the default noise-parameter count per
observed unit: Gaussian uses four and exGaussian uses five. Mixed emission
families can be supplied as a tuple or vector; hidden units have zero noise
parameters. File writers use saved `noisepriors` lengths when present, including
per-unit priors with hidden-unit entries omitted. Custom emission functions
retain the historical four-parameter fallback; pass `noise_per_unit` explicitly
to the core context or save the appropriate noise priors for file-based analysis.

Model computation and folder postprocessing are threaded by default. Start
Julia with `julia -t 8 --project=.` and optionally set `max_concurrent_jobs=2`
to limit peak memory. Set `threaded=false` for serial execution. To avoid nested
BLAS oversubscription, consider `LinearAlgebra.BLAS.set_num_threads(1)` before
processing multiple models. The writers do not change global BLAS settings.
`validate=true` explicitly runs the preserved independent legacy computation;
the default is `false` to avoid doing the expensive calculation twice.

To predict what the theoretical curve should look like after subtracting each
finite trace's own sample mean, request finite-trace centering. Lengths are in
frames and the interval is in minutes:

```julia
write_correlation_functions_key(
    "results/coupled-run";
    lags = collect(0:5/3:120),
    trace_center = true,
    window_lengths = 216,
    window_interval = 5/3,
)
```

This first computes the stationary theory through the complete 216-frame
window, then writes a separate `crosscorrelation-trace-centered_*` set trimmed to the
requested ±120-minute plotting range. The operation applies the exact expected
finite-record centering matrix, not a fitted baseline correction. It may
therefore produce negative side lobes even when the stationary covariance is
positive.

Trace centering can also be applied later to existing theoretical CSV files:

```julia
# Trace-center one file or every theoretical file in a folder.
write_correlation_functions_centered(
    "results/coupled-run";
    window_lengths = [216, 216, 210, 202],
    window_interval = 5/3,
    maxlag = 120,
)
```

For an explicit multithreaded folder scan, start Julia with the desired thread
count and use the folder frontend:

```sh
julia -t 10 --project=.
```

```julia
using StochasticGene

write_correlation_functions_centered_folder(
    "results/coupled-run";
    window_lengths = 216,
    window_interval = 5/3,
    maxlag = 120,
)
```

Each base theoretical CSV is processed independently by bounded threaded workers.
The returned output paths are in deterministic filename order. Existing
trace-centered and empirical correlation files are excluded from the scan.
Existing global-centered files are valid inputs and produce distinct
`crosscorrelation-global-trace-centered_*` outputs with exactly the same
headings. Pass `threaded=false` when serial processing is preferable.

The column convention is the same in both the legacy and generalized CSVs:
`cc_ON`/`cc`, `ac1_ON`/`ac_x`, etc. always hold the raw, uncentered moment,
and never change meaning. `cc_ON_centered`/`cc_centered`,
`ac1_ON_centered`/`ac_x_centered`, etc. always hold the centered covariance,
present in every file (base, global-centered, and trace-centered) — what
"centered" means depends on how the file was produced: a simple mean-product
subtraction for base and global-centered files, or the full finite-window
trace-centering operator for trace-centered files. `write_correlation_functions_centered`
overwrites only the `_centered` columns; the raw columns are always passed
through unchanged.

The postprocessor validates lag coverage before writing anything. If the input
does not extend through `(maximum(window_lengths)-1) * window_interval`, it
prints a warning with the required and available ranges, then stops without
writing a trace-centered file.

Postprocessing never overwrites the source CSVs. It creates
`crosscorrelation-trace-centered_*` files with the same headings as the source.
Finite-trace postprocessing requires
the source lag grid to be uniformly spaced and to extend through the longest
window; regenerate the stationary theory with a longer lag range if it does
not.

For array-level use, `finite_trace_center_correlation(moment,
window_lengths)` applies the same linear operation to any symmetric theoretical
moment curve. To penalize the trace-centered (or infinite-record) cross- or
auto-covariance directly during coupled MH trace fitting, see
[`CrossCorrelationRegularizer`](@ref).

For repeated correlation calculations, use:

```julia
lags = collect(0:5/3:(216-1)*5/3)
ctx = build_correlation_context(r, transitions, G, R, S, insertstep, probfn, coupling, lags)
res = correlate_observables(ctx, (:ON, 1), (:ON, 2))
centered = correlate_observables(ctx, (:ON, 1), (:ON, 2);
    trace_center=true, window_lengths=216)
```

That avoids rebuilding the expensive model/correlation context for every
observable pair.

The core also accepts a list of observable pairs with `threaded=true` and
`max_concurrent_jobs`; returned results retain input order and caches are
protected against concurrent access. Folder writers parallelize models instead
of nesting pair-level parallelism. Build a new context when rates change.

Trace centering predicts the expected unnormalized covariance after whole-trace
mean subtraction. It does not reproduce the expectation of an empirical ratio
normalized separately by each trace's sample means, nor IDL multi-tau/window
processing. Match the estimator, lag convention and normalization when comparing
theory with data. The empirical CSV writer uses `traceinfo[1]` as the frame
interval, including for predicted ON and reporter traces.

### Validate theory against simulation

Use `simulate_trials` to compare theoretical HMM correlations with correlations
measured from traces simulated using the same rates. For ON-ON analysis, ON is
defined as reporter count greater than zero. Center both theory and simulation
with the global stationary/sample means:

```julia
result = simulate_trials(
    rates, transitions, G, R, S, insertstep, coupling,
    1,                       # traces in each experiment
    200_000.0,               # minutes per trace
    collect(0:60) .* interval;
    nexperiments = 10,
    correlation_algorithm = CorrelationTrait(centering = :global_mean),
    observed_units = [1, 2],
    noiseparams = [4, 4],
    interval = interval,
)
```

Start Julia with the requested number of threads before running independent
experiments:

```sh
julia --project=. -t 10
```

`ntrials` is the number of traces in **each** simulated experiment;
`nexperiments` is the number of independent experiments. With
`nexperiments > 1`, experiments are threaded and the returned ON-ON interval is
computed across complete experiments. Increasing `nexperiments` stabilizes the
estimated interval; it does not change the number of traces in an experiment.

The main ON-ON outputs are:

```julia
result.ccON_theory
result.ccON_mean
result.ccON_lower
result.ccON_median
result.ccON_upper
result.ccON_experiments
```

Use two complementary designs:

- **Theory implementation check:** a small number of extremely long traces,
  such as `ntrials=1`, `nexperiments=10`, and `trial_time=200_000.0`.
- **Experimental predictive check:** many experiments with `ntrials` and
  `trial_time` set to the actual number and duration of experimental traces.

Centered correlations may remain nonzero over the plotted lag range when the
model contains slow transitions. They should approach zero at lags much longer
than the slowest model timescale.

## Burst Prediction Analyses

Two AUC-style helpers address burst observability and identifiability:

```julia
known = simulate_burst_observability_auc(r, transitions, G, R, S, insertstep)

fitcheck = simulate_fit_burst_identifiability_auc(
    r,
    transitions,
    G,
    R,
    S,
    insertstep;
    fit_kwargs = Dict(:maxtime => 600.0, :nchains => 4),
)
```

`simulate_burst_observability_auc` asks: given fixed rates, how well can the HMM
recover simulated ground-truth bursts from noisy traces?

`simulate_fit_burst_identifiability_auc` asks: if traces are simulated from
known rates and then refit through the normal `fit` stack, how well do the
fitted rates recover the same burst labels?

## Shared-Fit Group Diagnostics

When posterior samples are saved for a shared fit, use
`write_shared_group_measures_from_samples` to recompute measures by group:

```julia
write_shared_group_measures_from_samples(
    "results/shared-CRISPR-2026-07-20",
    "shared-CRISPR-3301-gene",
)
```

This is intended for diagnosing whether a shared fit is favoring one data group
over another. It uses saved thinned posterior samples and the existing
likelihood machinery rather than a separate fitting path.

## See Also

- [Model fitting](fit.md)
- [Data loading](load_data.md)
- [Utility functions](utilities.md)
- [Cluster and batch workflows](../cluster_batch_workflows.md)
