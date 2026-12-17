# This file is part of StochasticGene.jl   

# fit.jl
#
# Fit GRS models (generalized telegraph models) to RNA abundance and live cell imaging data
#

"""
    fit(; <keyword arguments> )

Fit steady state or transient GM/GRSM model to RNA data for a single gene, write the result (through function finalize), and return fit results and diagnostics.

For coupled transcribing units, arguments such as **`transitions`**, **`G`**, **`R`**, **`S`**, **`insertstep`**, and **`coupling`** use the per-unit tuple (or vector) form, e.g. if two transcription models differ in gene-state count with G=2 and G=3 then `G = (2, 3)`.

# Inference

Posterior / variational inference is selected by **`inference_method`** (default `:mh` / [`INFERENCE_MH`](@ref)): [`INFERENCE_MH`](@ref) for Metropolis–Hastings, [`INFERENCE_NUTS`](@ref) for NUTS (AdvancedHMC), [`INFERENCE_ADVI`](@ref) for mean-field ADVI. Additional keywords are stored on the corresponding options type ([`MHOptions`](@ref), [`NUTSOptions`](@ref), [`ADVIOptions`](@ref) in `common.jl`):

- **`device`**: `:cpu` or `:gpu` (unsupported GPU paths may error).
- **`parallel`** (alias **`parallelism`**): `:single`, `:threaded`, or `:distributed` (used with multi-chain NUTS/ADVI in [`run_inference`](@ref)).
- **`gradient`**: method-specific (e.g. `:finite`, `:ForwardDiff`, `:Zygote` for NUTS/ADVI; `:none` default for MH).

[`make_structures`](@ref) merges the active run dict (defaults, `fit(; key=...)` spec, and explicit keywords) and calls [`load_options`](@ref), which builds the method-specific options. Positional [`fit`](@ref) overloads accept a filtered subset of these keywords (see `_MAKE_STRUCTURES_OPTION_KW` in the source) and forward them into `make_structures`.

# Arguments
- `burst=false`: when `true`, compute the posterior distribution of burst size
  after fitting and write `burst_*.txt`. For a G=2 RNA model this is the
  posterior distribution of `Eject / Rate21`, not a single value calculated
  from the sampled maximum-likelihood row. This must be enabled during `fit`;
  dataframe assembly cannot reconstruct the posterior burst distribution from
  `rates_*.txt` alone.
- `cell::String=""`: cell type for halflives and allele numbers
- `coupling=tuple()`: if nonempty, a 2- or 3-tuple: `(unit_model, connections::Vector{ConnectionSpec}[, sign_modes])`. Each connection is `(β, s, α, t) = (source unit, source state, target unit, target transition)`. Active connections targeting the same transition contribute additively. `Rany` is one sentinel connection (`s = G[β] + R[β] + 1`) and contributes once when any reporter position is occupied; `Rsum` is one connection per R position and contributes once per occupied position. The historical `make_coupling("R5", G, R)` shorthand creates `Rsum`; CSV input also accepts explicit `Rany5` and `Rsum5`. Use `make_coupling("31", G, R)` or `make_coupling_reciprocal("3131", G, R)` for ordinary or reciprocal coupling. For **three units** with a **hidden latent** third unit (G=3, fully connected G-only dynamics) modulating observed units 1–2 from hidden states **1** and **3**, use `make_coupling_hidden_latent(t1, t2)` or `make_coupling_hidden_latent("H3#t1-t2")` and `transitions_hidden_g3_all_pairs()` for unit 3; see docs *Units and models — hidden latent unit*. Empty `connections` is valid (uncoupled T is still built). Optional third element `sign_modes` constrains the sign of each coupling parameter γ: use a single `Symbol` for all connections, or a vector/tuple of one per connection. Canonical symbols: `:free` (γ ∈ (-1, ∞)), `:activate` (γ ∈ (0, ∞)), `:inhibit` (γ ∈ (-1, 0)). Aliases `:positive` and `:negative` are normalized to `:activate` and `:inhibit`. See `coupling_ranges`.
- `datacol=3`: column of data to use, default is 3 for rna data
- `datatype=""`: String or Symbol that describes a single data type, choices are "rna", "rnaonoff", "rnadwelltime", "trace", "tracerna", "tracejoint", "tracegrid". A tuple/vector such as `(:rna, :trace)` or `(:rna, :dwelltime)` requests a [`CombinedData`](@ref) payload; modality order is ignored and canonicalized.
- `datacond=""`: string or vector of strings describing data, e.g. "WT", "DMSO" or ["DMSO","AUXIN"], ["gene","enhancer"]
- `datapath=""`: path to data file or folder or array of files or folders. For [`CombinedData`](@ref), prefer a `NamedTuple` keyed by modality, e.g. `(rna="smFISH", dwelltime=["ON.csv", "OFF.csv"])`.
- `decayrate=1.0`: mRNA decay rate in inverse minutes. A negative value is an
  input sentinel: `fit` looks up the gene/cell halflife, converts it to inverse
  minutes, and falls back to `1.0` when unavailable. Negative decay placeholders
  in `priormean` are replaced with this resolved value before initialization,
  including when starting rates are read from an earlier run.
- `ejectnumber=1`: number of mRNAs produced per burst, default is 1, if Int then deterministic, if Tuple = (r, p) then stochastic obeying NegativeBinomial(r, p)
- `elongationtime=6.0`: average time for elongation, vector of times for coupled model
- `fittedparam::Vector=Int[]`: vector of rate indices to be fit, e.g. [1,2,3,5,6,7], if empty then all rates (except decay) are fit (applies to shared rates for hierarchical models, fitted hyper parameters are specified by individual fittedparams)
- `fixedeffects::String`: if "fixed" is included after a hyphen, then fixedeffects Tuple will be created such that R transitions are fixed to be identical
- `fixedeffects::Tuple=tuple()`: tuple of vectors of rates that are fixed where first index is fit and others are fixed to first, e.g. ([3,8],) means index 8 is fixed to index 3 (only first parameter should be included in fittedparam) (applies to shared rates for hierarchical models)
- `gene::String="MYC"`: gene name
- `grid=nothing`: Int number of grid points for grid model
- `G=2`: number of gene states, for coupled models G, R, S, and insertstep are vectors (vector for coupled models)
- `hierarchical=tuple()`: empty tuple for nonhierarchical model; 3-tuple for hierarchical: hierarchical=(number of hyper parameter sets::Int, individual fittedparams::Vector, individual fixedeffects::Tuple),
    for hierarchical models the keywords `fittedparam` and `fixedeffects` pertain to shared rates.  rates are given by a single vector that can be reshaped into a matrix where the columns correspond to the model rates and noise params, the first nhyper rows pertain to the shared and hyper parameter rates (whether fit or not), 
    usually the first row is the shared and mean hyper parameters and the 2nd are the standard deviations, the rest of the rows are the individual rates and noise params
- `insertstep=1`: R step where reporter is inserted. Must be >= 1; when R = 0, insertstep is ignored (no RNA steps).
- `label::String=""`: label stem for outputs and for looking up prior artifacts under the resolved [`resultfolder`](@ref) (e.g. [`readrates`](@ref), proposal reuse in [`get_propcv`](@ref)); when empty, `create_label` builds a default from `datatype`, `cell`, and `datacond`.
- `maxtime=60`: maximum wall time for **MH** (warmup + sampling together); numeric value is **seconds** (same units as `Base.time()`), split between warmup and sampling in proportion to `warmupsteps` and `samplesteps` (see [`metropolis_hastings`](@ref)). NUTS/ADVI wall time is primarily controlled via method-specific options produced by [`load_options`](@ref) unless otherwise documented.
- `method=:auto`: Kolmogorov forward solver for trace HMMs: `:auto` (default; selects sparse uniformization with scaling-and-squaring for sparse CTMC generators and `LinearAlgebra.exp!` otherwise; see [`select_kolmogorov_method`](@ref)), `:uniformization`, `:exp`, `:tsit5`, or an `OrdinaryDiffEq` algorithm such as `Tsit5()`. Use a tuple `(method, shared::Bool)` for hierarchical models (`shared=true` shares transition rates across traces).
- `nalleles=1`: number of alleles, value in alleles folder will be used if it exists, for coupled models, nalleles is only used when computing steady state RNA histograms and considered uncoupled.  For add coupled alleles as units and set nalleles to 1.
- `nchains::Int=2`: number of parallel chains passed to [`run_inference`](@ref) for [`fit(nchains, data, model, ...)`](@ref) (MH pooled chains; NUTS/ADVI multi-chain with merging when `nchains > 1`). Align swarm `-p` with this when using cluster helpers.
- `noisepriors=[]`: priors of observation noise (use empty set if not fitting traces), superseded if priormean is set
- `onstates=Int[]`: vector of on or sojourn states, e.g. [2], if multiple onstates are desired, use vector of vectors, e.g. [[2,3],Int[]], use empty vector for R states or vector of empty vectors for R states in coupled models, do not use Int[] for R=0 models. **Coupled dwell with non-empty `dwell_specs`:** put per-unit onstates on each dwell spec row (see `dwell_specs`); [`load_model`](@ref) then builds the full per-unit vector from `dwell_specs` and the top-level `onstates` is not used.
- `optimize=false`: after inference, start an independent LBFGS likelihood
  optimization from the sampled maximum-likelihood parameter vector and write
  `optimized_*.txt`. This is distinct from row 1 of `rates_*.txt`, which is the
  best likelihood point encountered by sampling. `OptimizerConverged=true`
  reports the optimizer termination test; it does not establish parameter
  identifiability or uniqueness along a flat likelihood ridge.
- `priormean=Float64[]`: mean rates of prior distribution (must set priors for all rates including those that are not fitted)
- `priorcv=10.`: (vector or number) coefficient of variation(s) for the rate prior distributions, default is 10.
- `probfn=prob_Gaussian`: probability function for HMM observation probability (i.e., noise distribution), tuple of functions for each unit, e.g. (prob_Gaussian, prob_Gaussian) for coupled models, use 1 for forced (e.g. one unit drives the other)
- `propcv=0.01`: coefficient of variation (mean/std) of proposal distribution. `proposal_cv` is accepted as an alias. If a vector is supplied, each sampled parameter uses its own CV. If positive scalar, uses this fixed value. If negative scalar (e.g., `-0.01`), attempts to load the proposal covariance matrix from a previous fit with the same model. If loading succeeds, warmup is automatically skipped (even if `warmupsteps > 0` is set). If loading fails or file doesn't exist, falls back to `abs(propcv)` and warmup proceeds normally. Loading validates that model parameters match exactly (G, R, S, transitions, fittedparam, nalleles, etc.). This enables efficient proposal reuse when running multiple chains or extensions with expensive likelihood evaluations.
- `propcv_rate::Real=0.0`, `propcv_noise::Real=0.0`: MH only — optional split initial proposal CVs for rate versus noise parameters. `0.0` means use `propcv`; `propcv_noise=0.0` inherits the rate CV.
- `propcv_levels::Dict=nothing`: MH only — optional shared-parameter proposal CV overrides, for example `Dict(:shared=>0.005, :group=>0.02, :individual=>0.001)`. `:top` is accepted as an alias for `:shared`. Matching entries override `propcv_rate` / `propcv_noise`.
- `resultfolder::String=test`: folder for results of MCMC run. Resolved with `root` as: if `joinpath(root, resultfolder)` exists that path is used, else `joinpath(root, "results", resultfolder)` is used (and created if missing). So results go under `root` or `root/results/`
- `R=0`: number of pre-RNA steps (set to 0 for classic telegraph models)
- `rna_truncation=:legacy`: RNA histogram support policy. `:legacy`
  reproduces the v0.7.8 support rule (retain 99% of observed counts, capped at
  1000 bins); `:none` uses every input bin. Use the same setting when comparing
  fits because changing support changes the likelihood and fitted rates.
- `root="."`: name of root directory for project, e.g. "scRNA"
- `samplesteps::Int=1000000`: MH — posterior samples to collect; ADVI — maps to `maxiter` unless `maxiter` is set explicitly. Ignored by NUTS; use `n_samples` for NUTS.
- `sample_stride::Int=1`: MH only — store every `sample_stride`-th posterior sample from the `samplesteps` total MH steps. Aliases: `samplestep`, `thin`, `thin_interval`, `thinning`, `sample_interval`, `sample_every`.
- `hmm_batchsize=16`, `tune_hmm_batchsize=false`, `hmm_batch_tuning_seconds=120.0`: optional per-chain startup batch tuning for `likelihood_executor=:batched`; independent of sampler warmup. The soft tuning budget is capped at 10% of `maxtime` and deducted from the remaining MH time. See [`load_options`](@ref).
- `regularizers=()`: optional MH penalties, such as [`JointResidenceRegularizer`](@ref) or [`CrossCorrelationRegularizer`](@ref). Requires supported coupled trace paths; raw likelihood/ML/AIC and pointwise WAIC inputs stay unpenalized. The resulting sampling distribution is regularized. NUTS/ADVI and `optimize=true` do not support active regularizers.
- `init_jitter::Real=0.0`: MH only — add per-chain Gaussian jitter in sampling coordinates before the initial likelihood evaluation. `init_jitter_individual` overrides this for hierarchical individual-level parameters, and `init_jitter_noise` overrides it for fitted noise parameters.
- `merge_max_memory`: MH multi-chain merge/statistics memory budget in bytes. Alias `merge_max_gb` accepts GiB.
- `S=0`: number of splice sites (set to 0 for classic telegraph models and R - insertstep + 1 for GRS models)
- `splicetype=""`: RNA pathway for GRS models, (e.g., "offeject" = spliced intron is not viable)
- `temp=1.0`: MCMC temperature (**MH**); retained in the run dict for other methods for compatibility
- `temprna=1.`: reduce RNA counts by temprna compared to dwell times
- `trace_specs=[]`: container of trace specs; each spec is a NamedTuple with at least `unit`, `interval`, `start`, `t_end`, `zeromedian` (and optionally `active_fraction`, `background`). **Coupled `tracejoint`:** when `trace_specs` is empty, `make_structures` fills defaults via [`default_trace_specs_for_coupled`](@ref) from an internal default window and `zeromedian` so `data.units` lists observed units. **If you pass non-empty `trace_specs`,** `interval`, `zeromedian`, and **`t_end`** (→ effective end time for [`read_tracefiles`](@ref), same semantics as the legacy third tuple slot) control loading.
- `dwell_specs=[]`: container of dwell-time specs per unit; each row is typically a NamedTuple (or dict-like row) with at least **`unit`**, **`onstates`**, and **`dttype`** (and any binning fields your loaders expect). When non-empty, used for dwell-time data with multiple units or observation mapping. **Coupled + non-empty `dwell_specs`:** these per-row **`onstates`** are the source of truth for the model (`load_model` calls `full_onstates_dttype_from_dwell_specs`). Single-unit dwell defaults use an empty `dttype` list when `dwell_specs` is empty; then use top-level **`onstates`** as usual.
- `transitions::Tuple=([1,2],[2,1])`: tuple of vectors that specify state transitions for G states, e.g. ([1,2],[2,1]) for classic 2-state telegraph model and ([1,2],[2,1],[2,3],[3,1]) for 3-state kinetic proofreading model, empty for G=1
- `warmupsteps=0`: MH — warmup steps to adapt proposal covariance before sampling. For NUTS, prefer `n_adapts`; `warmupsteps` is accepted as a compatibility alias only when `n_adapts` is not set. MH warmup runs before sampling, using periodic adaptation every `max(1000, samplesteps ÷ 3)` steps to refine the proposal toward optimal acceptance rate (which scales with dimensionality: ~44% for d=1, ~30% for d=5-20, ~23.4% for d>>1). Acceptance rate below 15% shrinks proposals; above 40% expands them. Time is allocated proportionally: `warmup_time = maxtime × (warmupsteps / total_steps)`.
- `writesamples=false`: write out posterior samples when supported (MH; see IO paths for other methods).
  `true`/`:ess` saves an ESS-aware capped subset of already-thinned samples,
  `:all` saves every stored thinned sample, and an integer saves up to that
  many evenly spaced samples.
- `zeromedian=true`: subtract the median of each trace from each trace, then scale by the maximum of the medians; set `false` to leave traces unmodified
- `key=nothing`: when nothing, fit uses the keyword arguments you pass (and defaults). When a string (e.g. `key=\"33il\"`), fit looks for **`info_<key>.jld2`** under the resolved results folder; if present, loads the merged run dict via [`read_run_spec`](@ref) and merges with defaults and any kwargs you pass (kwargs take precedence). The companion **`info_<key>.toml`** is not required for this load path. On write, both TOML (human-readable) and JLD2 (full types) are produced. Legacy keys **`traceinfo`** and **`dttype`** in an old merged spec are applied for loading then **dropped** from the persisted run dict (use **`trace_specs`** / **`dwell_specs`** going forward). With a non-empty key, optional starting rates are **`rates_<key>.txt`** under the same resolved results folder; if that file is missing and `rinit` is unset, initial rates are taken from priors via [`set_rinit`](@ref) — the positional `readrates(…, label, gene, …)` path is **not** used (it would probe a different `rates_…` stem than the key file).

# Returns

The keyword entry point returns a **6-tuple**:

```julia
fits, stats, measures, data, model, options = fit(; kwargs...)
```

- `fits`: [`Fit`](@ref) — posterior samples (MH/NUTS) or variational summary (ADVI); fields such as `ll`, WAIC-related arrays, and acceptance summaries depend on the method.
- `stats`: [`Stats`](@ref) — summary statistics for parameters.
- `measures`: [`Measures`](@ref) — diagnostics (WAIC tuple, R-hat, ESS, Geweke, MCSE); interpret ADVI entries per [`run_advi_fit`](@ref).
- `data`, `model`: experimental data and fitted model.
- `options`: [`MHOptions`](@ref), [`NUTSOptions`](@ref), or [`ADVIOptions`](@ref) depending on `inference_method`.

# Notes
- When `label` is empty and `key` is not used, `create_label` (in `stage.jl`) builds `datatype * "-" * cell * "_" * datacond`; set `label` explicitly if result filenames must include extra tokens (for example topology tags formerly carried in a separate keyword). With `fit(; key=...)`, `label` is taken from `key` and `create_label` is skipped.
- If `propcv < 0`, proposal covariance is loaded from previous run if available during [`make_structures`](@ref), after model parameters (including fittedparam) are determined. Validation occurs against stored metadata to ensure compatibility.
- WAIC standard error is for the total WAIC (not per observation), and is scaled by sqrt(n_obs).
- File and folder conventions: see the package manual (*Package overview*, *Cluster and batch workflows*) and the [GitHub README](https://github.com/nih-niddk-mbs/StochasticGene.jl#readme).
- v1.10 migration: `infolder` and `inlabel` are retired. Use `datapath` for input locations, `label` for output/data labels, `resultfolder` for output routing, and `root` for the project root. Existing key-based run specs containing `infolder` are accepted for migration and ignored.

# Example
If you are in the folder where data/HCT116_testdata is installed, you can fit the mock RNA histogram running 4 MH chains with:

```julia
fits, stats, measures, data, model, options = fit(
    G = 2,
    R = 0,
    transitions = ([1,2], [2,1]),
    datatype = "rna",
    datapath = "data/HCT116_testdata/",
    gene = "MYC",
    datacond = "MOCK",
    nchains = 4,
)
```

Trace data fit (MH default):

```julia
fits, stats, measures, data, model, options = fit(
    G = 3,
    R = 2,
    S = 2,
    insertstep = 1,
    transitions = ([1,2], [2,1], [2,3], [3,1]),
    datatype = "trace",
    datapath = "data/testtraces",
    cell = "TEST",
    gene = "test",
    datacond = "testtrace",
    trace_specs = [(unit = 1, interval = 1.0, start = 1.0, t_end = -1.0, zeromedian = true, active_fraction = 1.0, background = 0.0)],
    noisepriors = [40., 20., 200., 10.],
    nchains = 4,
)
```

NUTS on the same keyword surface:

```julia
fits, stats, measures, data, model, options = fit(
    G = 2, R = 0, transitions = ([1,2], [2,1]),
    datatype = "rna", datapath = "data/HCT116_testdata/", gene = "MYC", datacond = "MOCK",
    inference_method = :nuts, n_samples = 500, n_adapts = 250, parallel = :single, gradient = :finite,
)
```
"""
# Set by top-level fit(; key=..., ...) so finalize/writeall get key-based naming and info TOML without kwargs in the call chain.
const _current_run_spec = Ref{Any}(nothing)
const _current_name_override = Ref{Any}(nothing)

const _FIT_DEFAULTS = (
    rinit=nothing,
    init_ratefile=nothing,
    prefer_legacy_ratefile=false,
    nchains=2,
    datatype="rna",
    datapath="HCT116_testdata/",
    gene="MYC",
    cell="HCT116",
    datacond="MOCK",
    resultfolder="HCT116_test",
    label="",
    fittedparam=Int[],
    fixedeffects=tuple(),
    transitions=([1, 2], [2, 1]),
    G=2,
    R=0,
    S=0,
    insertstep=1,
    coupling=tuple(),
    grid=nothing,
    root=".",
    elongationtime=6.0,
    priormean=Float64[],
    priorcv=10.0,
    nalleles=1,
    onstates=Int[],
    decayrate=-1.0,
    splicetype="",
    probfn=nothing,  # resolved to prob_Gaussian at runtime (defined in hmm.jl, included after fit.jl)
    noisepriors=[],
    hierarchical=tuple(),
    shared_parameters=nothing,
    recursive_hierarchy=nothing,
    ratetype="median",
    propcv=0.01,
    propcv_rate=0.0,
    propcv_noise=0.0,
    proposal_cv_rates=0.0,
    proposal_cv_noise=0.0,
    propcv_levels=nothing,
    proposal_cv_levels=nothing,
    maxtime=60.0,
    samplesteps=1000000,
    warmupsteps=0,
    sample_stride=1,
    hmm_batchsize=16,
    tune_hmm_batchsize=false,
    hmm_batch_tuning_seconds=120.0,
    regularizers=(),
    init_jitter=0.0,
    init_jitter_individual=0.0,
    init_jitter_noise=0.0,
    temp=1.0,
    temprna=1.0,
    burst=false,
    optimize=false,
    writesamples=false,
    method=:auto,
    zeromedian=true,
    datacol=3,
    ejectnumber=1,
    yieldfactor=1.0,
    rna_truncation=:legacy,
    trace_specs=[],
    dwell_specs=[],
    inference_method=:mh,
    device=:cpu,
    parallel=:single,
    gradient=nothing,
)

function _resolve_init_ratefile(init_ratefile, results_dir::AbstractString)
    init_ratefile === nothing && return nothing
    path = String(init_ratefile)
    isempty(strip(path)) && return nothing
    isabspath(path) ? path : joinpath(results_dir, path)
end

function _legacy_ratefile_candidate(merged::AbstractDict, results_dir::AbstractString, hierarchical)
    datatype = string(merged[:datatype])
    cell = string(merged[:cell])
    datacond = merged[:datacond]
    cond = datacond isa AbstractVector ? join(string.(datacond), "-") : string(datacond)
    transition_type = string(get(merged, :TransitionType, "nstate"))
    hflag = !isempty(hierarchical)
    label = datatype * "-" * cell * "-" * transition_type * (hflag ? "-h" : "") * "_" * cond
    return get_resultfile(
        "rates",
        results_dir,
        label,
        merged[:gene],
        merged[:G],
        merged[:R],
        merged[:S],
        merged[:insertstep],
        merged[:nalleles],
    )
end

"""
    fit_default_spec() -> Dict{Symbol,Any}

Return a copy of default `fit` keyword arguments as a `Dict`, with `probfn` resolved to `prob_Gaussian`
when the default would be `nothing`. Used by batch utilities to build run specs
consumed by `stage_write_run_specs` / `fit(; key=...)`.
"""
function fit_default_spec()
    d = Dict{Symbol, Any}(pairs(_FIT_DEFAULTS))
    if d[:probfn] === nothing
        d[:probfn] = prob_Gaussian
    end
    return d
end

"""
    fit_coupled_default_spec() -> Dict{Symbol,Any}

Like [`fit_default_spec`](@ref), but baseline keywords for **coupled** / trace-joint batch jobs
with CSV keys, explicit key lists, or H3 grids: `datatype=\"tracejoint\"`,
`datacond=[\"gene\", \"enhancer\"]` (joint trace filename tags), more chains,
fewer MCMC steps than the single-gene RNA default, etc. Shared **two-unit** structure matches the
the standard two-unit coupled layout (not the single-unit RNA `G=2`, `R=0`
from [`fit_default_spec`](@ref)). Override the returned dictionary when needed
(e.g. H3 latent layouts).
"""
function fit_coupled_default_spec()
    d = fit_default_spec()
    d[:datatype] = "tracejoint"
    d[:datacond] = ["gene", "enhancer"]
    d[:nchains] = 16
    d[:samplesteps] = 100_000
    d[:warmupsteps] = 0
    d[:writesamples] = false
    d[:G] = (3, 3)
    d[:R] = (3, 3)
    d[:S] = (0, 0)
    d[:insertstep] = (1, 1)
    d[:transitions] = (([1, 2], [2, 1], [2, 3], [3, 2]), ([1, 2], [2, 1], [2, 3], [3, 2]))
    d[:coupling] = ((1, 2), [(1, 3, 2, 4)], [:inhibit])
    d[:probfn] = (prob_Gaussian, prob_Gaussian)
    d[:noisepriors] = ([0.0, 0.1, 0.5, 0.15], [0.0, 0.1, 0.9, 0.2])
    d[:elongationtime] = (20.0, 5.0)
    return d
end

function fit(; key=nothing, kwargs...)
    defaults = Dict{Symbol, Any}(pairs(_FIT_DEFAULTS))
    if defaults[:probfn] === nothing
        defaults[:probfn] = prob_Gaussian
    end
    kw = Dict{Symbol, Any}(pairs(kwargs))
    merged = copy(defaults)
    merge!(merged, kw)
    use_key = key !== nothing && !isempty(strip(string(key)))
    key_str = use_key ? string(key) : ""
    if use_key
        resultfolder = merged[:resultfolder]
        root = merged[:root]
        spec_toml = joinpath(folder_path(resultfolder, root, "results"), "info_" * key_str * ".toml")
        spec_jld2 = info_jld2_path(spec_toml)
        # Machine-readable run spec is always the companion JLD2 (see `read_run_spec`); do not require the TOML to exist.
        if isfile(spec_jld2)
            try
                spec = read_run_spec(spec_jld2)
                merged = merge(defaults, spec, kw)
            catch
                # JLD2 exists but failed to load; use kwargs only
            end
        end
    end
    if haskey(merged, :proposal_cv) && merged[:proposal_cv] !== nothing
        merged[:propcv] = merged[:proposal_cv]
    end
    if haskey(merged, :propcv_rate) && merged[:propcv_rate] !== nothing
        merged[:proposal_cv_rates] = merged[:propcv_rate]
    end
    if haskey(merged, :propcv_noise) && merged[:propcv_noise] !== nothing
        merged[:proposal_cv_noise] = merged[:propcv_noise]
    end
    if haskey(merged, :propcv_levels) && merged[:propcv_levels] !== nothing
        merged[:proposal_cv_levels] = merged[:propcv_levels]
    end
    delete!(merged, :infolder)  # legacy key from old info TOMLs; ignored
    delete!(merged, :inlabel)   # legacy key from old info TOMLs; ignored
    leg_ti = pop!(merged, :traceinfo, nothing)  # legacy TOML / one-off overrides; not persisted in run_spec
    leg_dt = pop!(merged, :dttype, nothing)
    run_spec = Dict{Symbol, Any}(merged)
    delete!(run_spec, :infolder)
    delete!(run_spec, :inlabel)
    if use_key
        run_spec[:key] = key_str
    end
    name_override = use_key ? filename(key_str) : nothing
    rinit = merged[:rinit]
    nchains = merged[:nchains]
    datatype = merged[:datatype]
    datapath = merged[:datapath]
    gene = merged[:gene]
    cell = merged[:cell]
    datacond = merged[:datacond]
    resultfolder = merged[:resultfolder]
    label = merged[:label]
    fittedparam = merged[:fittedparam]
    fixedeffects = merged[:fixedeffects]
    transitions = merged[:transitions]
    G = merged[:G]
    R = merged[:R]
    S = merged[:S]
    insertstep = merged[:insertstep]
    coupling = merged[:coupling]
    grid = merged[:grid]
    root = merged[:root]
    elongationtime = merged[:elongationtime]
    priormean = merged[:priormean]
    priorcv = merged[:priorcv]
    nalleles = merged[:nalleles]
    onstates = merged[:onstates]
    decayrate = merged[:decayrate]
    splicetype = merged[:splicetype]
    probfn = merged[:probfn]
    noisepriors = merged[:noisepriors]
    hierarchical = merged[:hierarchical]
    ratetype = merged[:ratetype]
    propcv = merged[:propcv]
    maxtime = merged[:maxtime]
    samplesteps = merged[:samplesteps]
    warmupsteps = merged[:warmupsteps]
    temp = merged[:temp]
    temprna = merged[:temprna]
    burst = merged[:burst]
    optimize = merged[:optimize]
    writesamples = merged[:writesamples]
    method = merged[:method]
    zeromedian = merged[:zeromedian]
    datacol = merged[:datacol]
    ejectnumber = merged[:ejectnumber]
    yieldfactor = merged[:yieldfactor]
    rna_truncation = merged[:rna_truncation]
    trace_specs = merged[:trace_specs]
    dwell_specs = merged[:dwell_specs]
    if use_key
        label = key_str
    else
        label = create_label(label, datatype_label(datatype), _fit_datacond_label(datacond), cell)
    end
    run_spec[:label] = label
    if rinit === nothing && use_key
        rr = folder_path(resultfolder, root, "results")
        init_ratefile = _resolve_init_ratefile(get(merged, :init_ratefile, nothing), rr)
        rates_path = joinpath(rr, "rates_" * key_str * ".txt")
        legacy_rates_path = _legacy_ratefile_candidate(merged, rr, hierarchical)
        if init_ratefile !== nothing
            if isfile(init_ratefile)
                println("Using initial rates from ", init_ratefile)
                rinit = readrates(init_ratefile, get_row(ratetype))
            else
                println("Initial rate file not found: ", init_ratefile)
                rinit = Float64[]
            end
        elseif Bool(get(merged, :prefer_legacy_ratefile, false)) && isfile(legacy_rates_path)
            println("Using legacy initial rates from ", legacy_rates_path)
            rinit = readrates(legacy_rates_path, get_row(ratetype))
        elseif isfile(rates_path)
            rinit = readrates(rates_path, get_row(ratetype))
        elseif isfile(legacy_rates_path)
            println("Using legacy initial rates from ", legacy_rates_path)
            rinit = readrates(legacy_rates_path, get_row(ratetype))
        else
            # Stay key-based: do not use `fit(nchains,…)` → `readrates(…, label, gene, …)` (different
            # `rates_…` stem). Empty `rinit` → default init from priors in `set_rinit`.
            rinit = Float64[]
        end
    end
    _current_run_spec[] = run_spec
    _current_name_override[] = name_override
    try
        if rinit === nothing
                fit(nchains, datatype, datapath, gene, cell, datacond, resultfolder, label, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling, grid, root, maxtime, elongationtime, priormean, priorcv, nalleles, onstates, decayrate, splicetype, probfn, noisepriors, hierarchical, ratetype, propcv, samplesteps, warmupsteps, temp, temprna, burst, optimize, writesamples, method, zeromedian, datacol, ejectnumber, yieldfactor, trace_specs, dwell_specs; legacy_traceinfo=leg_ti, legacy_dttype=leg_dt, rna_truncation=rna_truncation)
        else
            fit(rinit, nchains, datatype, datapath, gene, cell, datacond, resultfolder, label, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling, grid, root, maxtime, elongationtime, priormean, priorcv, nalleles, onstates, decayrate, splicetype, probfn, noisepriors, hierarchical, ratetype, propcv, samplesteps, warmupsteps, temp, temprna, burst, optimize, writesamples, method, zeromedian, datacol, ejectnumber, yieldfactor, trace_specs, dwell_specs; legacy_traceinfo=leg_ti, legacy_dttype=leg_dt, rna_truncation=rna_truncation)
        end
    finally
        _current_run_spec[] = nothing
        _current_name_override[] = nothing
    end
end

"""
    fit(nchains::Int, datatype::String, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling=tuple(), grid=nothing, root=".", maxtime=60, elongationtime=6.0, priormean=Float64[], priorcv=10.0, nalleles=1, onstates=Int[], decayrate=-1.0, splicetype="", probfn=prob_Gaussian, noisepriors=[], hierarchical=tuple(), ratetype="median", propcv=0.01, samplesteps::Int=1000000, warmupsteps=0, temp=1.0, temprna=1.0, burst=false, optimize=false, writesamples=false, method=:auto, zeromedian=true, datacol=3, ejectnumber=1, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; kwargs...)

Positional entry point that **`readrates`** from `resultfolder`, then calls the `fit(rinit, nchains, …)` overload with the same arguments. Trailing **`kwargs`** are forwarded to that inner call (inference / sampler options per `_MAKE_STRUCTURES_OPTION_KW`, and optional migration keywords **`traceinfo`** / **`dttype`** consumed there).

"""
function fit(nchains::Int, datatype, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling=tuple(), grid=nothing, root=".", maxtime=60, elongationtime=6.0, priormean=Float64[], priorcv=10.0, nalleles=1, onstates=Int[], decayrate=-1.0, splicetype="", probfn=prob_Gaussian, noisepriors=[], hierarchical=tuple(), ratetype="median", propcv=0.01, samplesteps::Int=1000000, warmupsteps=0, temp=1.0, temprna=1.0, burst=false, optimize=false, writesamples=false, method=:auto, zeromedian=true, datacol=3, ejectnumber=1, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; kwargs...)
    S = reset_S(S, R, insertstep)
    nalleles = alleles(gene, cell, root, nalleles=nalleles)
    fit(readrates(folder_path(resultfolder, root, "results"), label, gene, G, R, S, insertstep, nalleles, ratetype), nchains, datatype, datapath, gene, cell, datacond, resultfolder, label, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling, grid, root, maxtime, elongationtime, priormean, priorcv, nalleles, onstates, decayrate, splicetype, probfn, noisepriors, hierarchical, ratetype, propcv, samplesteps, warmupsteps, temp, temprna, burst, optimize, writesamples, method, zeromedian, datacol, ejectnumber, yieldfactor, trace_specs, dwell_specs; kwargs...)
end

"""
    fit(rinit, nchains::Int, datatype::String, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling::Tuple=tuple(), grid=nothing, root=".", maxtime=60, elongationtime=6.0, priormean=Float64[], priorcv=10.0, nalleles=1, onstates=Int[], decayrate=-1.0, splicetype="", probfn=prob_Gaussian, noisepriors=[], hierarchical=tuple(), ratetype="median", propcv=0.01, samplesteps::Int=1000000, warmupsteps=0, temp=1.0, temprna=1.0, burst=false, optimize=false, writesamples=false, method=:auto, zeromedian=true, datacol=3, ejectnumber=1, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; kwargs...)

Builds **`data`**, **`model`**, and **`options`** via [`make_structures`](@ref), then runs `fit(nchains, data, model, options, …)`. Trailing **`kwargs`**: keys in `_MAKE_STRUCTURES_OPTION_KW` become inference/sampler options; **`traceinfo`** / **`dttype`** (if present) are accepted for backward compatibility and passed as legacy dwell/trace inputs to [`make_structures`](@ref).

"""
function fit(rinit, nchains::Int, datatype, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling::Tuple=tuple(), grid=nothing, root=".", maxtime=60, elongationtime=6.0, priormean=Float64[], priorcv=10.0, nalleles=1, onstates=Int[], decayrate=-1.0, splicetype="", probfn=prob_Gaussian, noisepriors=[], hierarchical=tuple(), ratetype="median", propcv=0.01, samplesteps::Int=1000000, warmupsteps=0, temp=1.0, temprna=1.0, burst=false, optimize=false, writesamples=false, method=:auto, zeromedian=true, datacol=3, ejectnumber=1, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; kwargs...)
    println(now())
    resultfolder = folder_path(resultfolder, root, "results", make=true)
    kwp = Dict{Symbol,Any}(pairs(kwargs))
    if haskey(kwp, :proposal_cv)
        propcv = pop!(kwp, :proposal_cv)
    end
    leg_ti = pop!(kwp, :legacy_traceinfo, nothing)
    leg_dt = pop!(kwp, :legacy_dttype, nothing)
    if haskey(kwp, :traceinfo)
        v = pop!(kwp, :traceinfo)
        leg_ti === nothing && (leg_ti = v)
    end
    if haskey(kwp, :dttype)
        v = pop!(kwp, :dttype)
        leg_dt === nothing && (leg_dt = v)
    end
    opt = _make_structures_option_kwargs(; pairs(kwp)...)
    data, model, options = make_structures(rinit, datatype, datapath, gene, cell, datacond, resultfolder, label, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling, grid, root, maxtime, elongationtime, priormean, priorcv, nalleles, onstates, decayrate, splicetype, probfn, noisepriors, hierarchical, ratetype, propcv, samplesteps, warmupsteps, temp, temprna, method, zeromedian, datacol, ejectnumber, yieldfactor, trace_specs, dwell_specs; pairs(opt)..., legacy_traceinfo=leg_ti, legacy_dttype=leg_dt)
    printinfo(gene, G, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv, options)
    fit(nchains, data, model, options, resultfolder, burst, optimize, writesamples)
end



"""
    fit(nchains, data, model, options, resultfolder, burst, optimize, writesamples)

"""
function fit(nchains, data, model, options, resultfolder, burst, optimize, writesamples)
    if options isa MHOptions && !isempty(options.regularizers) && optimize
        throw(ArgumentError("optimize=true is not yet supported with regularizers; use MH or disable the penalty explicitly"))
    end
    print_ll(data, model)
    inference_info = nothing
    if options isa ADVIOptions && nchains == 1
        fits, stats, measures, inference_info = run_advi_fit(
            data,
            model,
            options;
            rng=Random.default_rng(),
            zygote_trace=options.zygote_trace,
        )
    else
        fits, stats, measures = run_inference(data, model, options; rng=Random.default_rng(), nchains=nchains)
    end
    optimized = 0
    if optimize
        try
            optimized = Optim.optimize(x -> lossfn(x, data, model), fits.parml, LBFGS())
        catch
            @warn "Optimizer failed"
        end
    end
    if burst
        bs = burstsize(fits, model)
    else
        bs = 0
    end
    finalize(data, model, fits, stats, measures, _inference_temp(options), resultfolder, optimized, bs, writesamples; inference_info=inference_info)
    if options isa MHOptions && !isempty(options.regularizers)
        _write_regularization_report(resultfolder, data, model, fits, stats, options)
    end
    println(now())
    # get_rates(stats.medparam, model, false)
    return fits, stats, measures, data, model, options
end


"""
    genes_hbec()

Return a vector of HBEC gene names.

# Returns
- `Vector{String}`: Array of HBEC gene names

# Notes
- Contains predefined list of genes used in HBEC cell line studies
- Used for gene-specific parameter lookups
"""
genes_hbec() = ["CANX"; "DNAJC5"; "ERRFI1"; "KPNB1"; "MYH9"; "Rab7a"; "RHOA"; "RPAP3"; "Sec16A"; "SLC2A1"]

"""
    genelength_hbec()

Return a dictionary mapping HBEC gene names to their lengths.

# Returns
- `Dict{String, Int}`: Mapping of gene names to gene lengths in base pairs

# Notes
- Contains gene length information for HBEC genes
- Used for gene-specific calculations and parameter estimation
"""
genelength_hbec() = Dict([("Sec16A", 42960); ("SLC2A1", 33802); ("ERRFI1", 14615); ("RHOA", 52948); ("KPNB1", 33730); ("MYH9", 106741); ("DNAJC5", 40930); ("CANX", 32710); ("Rab7a", 88663); ("RPAP3", 44130); ("RAB7A", 88663); ("SEC16A", 42960)])

"""
    MS2end_hbec()

Return a dictionary mapping HBEC gene names to their MS2 end positions.

# Returns
- `Dict{String, Int}`: Mapping of gene names to MS2 end positions

# Notes
- Contains MS2 binding site end positions for HBEC genes
- Used for MS2-based transcription analysis
"""
MS2end_hbec() = Dict([("Sec16A", 5220); ("SLC2A1", 26001); ("ERRFI1", 5324); ("RHOA", 51109); ("KPNB1", 24000); ("MYH9", 71998); ("DNAJC5", 14857); ("CANX", 4861); ("Rab7a", 83257); ("RPAP3", 38610); ("SEC16A", 5220); ("RAB7A", 83257)])

"""
    halflife_hbec()

Return a dictionary mapping HBEC gene names to their half-lives.

# Returns
- `Dict{String, Float64}`: Mapping of gene names to half-lives in minutes

# Notes
- Contains mRNA half-life information for HBEC genes
- Used for decay rate calculations and model parameterization
"""
halflife_hbec() = Dict([("CANX", 50.0), ("DNAJC5", 5.0), ("ERRFI1", 1.35), ("KPNB1", 9.0), ("MYH9", 10.0), ("Rab7a", 50.0), ("RHOA", 50.0), ("RPAP3", 7.5), ("Sec16A", 8.0), ("SLC2A1", 5.0), ("RAB7A", 50.0), ("SEC16A", 8.0)])

"""
    get_transitions(G::Int, transition_hint)

Return the default transitions tuple for a given number of gene states `G` and a hint string
(often a filename label segment from [`fields`](@ref) / [`parse_filename`](@ref)).

# Arguments
- `G::Int`: Number of gene states.
- `transition_hint`: Substring cues for G ≥ 3, e.g. `"KP"` (kinetic proofreading) or `"cyclic"`;
  otherwise the fully connected reversible pattern is used.

# Returns
- Tuple of allowed transitions for the specified model.
"""
function get_transitions(G::Int, transition_hint)
    typeof(G) <: AbstractString && (G = parse(Int, G))
    h = transition_hint isa AbstractString ? transition_hint : string(transition_hint)
    if G == 2
        return ([1, 2], [2, 1])
    elseif G == 3
        if occursin("KP", h)
            return ([1, 2], [2, 1], [2, 3], [3, 1])
        elseif occursin("cyclic", h)
            return ([1, 2], [2, 3], [3, 1])
        else
            return ([1, 2], [2, 1], [2, 3], [3, 2])
        end
    elseif G == 4
        if occursin("KP", h)
            return ([1, 2], [2, 1], [2, 3], [3, 2], [3, 4], [4, 2])
        elseif occursin("cyclic", h)
            return ([1, 2], [2, 3], [3, 4], [4, 1])
        else
            return ([1, 2], [2, 1], [2, 3], [3, 2], [3, 4], [4, 3])
        end
    else
        throw(ArgumentError("Transition type unknown for G = $G"))
    end
end


const SUPPORTED_DATATYPES = Set([
    :rna, :rnacount, :rnaonoff, :rnadwelltime,
    :dwelltime, :trace, :tracerna, :tracejoint, :tracegrid
])

const COMBINED_MODALITIES = Set([
    :rna, :rnacount, :trace, :tracejoint, :dwelltime, :grid
])

_datatype_symbol(x::Symbol) = x
_datatype_symbol(x::AbstractString) = Symbol(lowercase(strip(x)))

function _normalize_modalities(xs)
    raw = collect(xs)
    isempty(raw) && throw(ArgumentError("combined datatype requires at least one modality"))
    modalities = [_datatype_symbol(x) for x in raw]
    invalid = [m for m in modalities if !(m in COMBINED_MODALITIES)]
    isempty(invalid) || throw(ArgumentError("Unsupported combined data modalities $(repr(invalid)); supported modalities are $(join(sort(collect(COMBINED_MODALITIES)), ", "))"))
    length(unique(modalities)) == length(modalities) ||
        throw(ArgumentError("combined datatype contains duplicate modalities: $(repr(Tuple(modalities)))"))
    return Tuple(sort(modalities))
end

is_combined_datatype(datatype) = normalize_datatype(datatype) isa Tuple
datatype_label(datatype) = string(normalize_datatype(datatype))
datatype_label(datatype::Union{Tuple,AbstractVector}) = join(string.(normalize_datatype(datatype)), "-")
_fit_datacond_label(datacond) = datacond
_fit_datacond_label(datacond::NamedTuple) = join((string(v) for v in values(datacond)), "-")

function legacy_datatype_context(datatype)
    dt = normalize_datatype(datatype)
    dt isa Symbol && return string(dt)
    dt == (:rna, :trace) && return "tracerna"
    dt == (:dwelltime, :rna) && return "rnadwelltime"
    length(dt) == 1 && return string(only(dt))
    throw(ArgumentError("No legacy model-building context is defined for combined datatype $(repr(dt))"))
end

function fit_datatype_context(datatype)
    dt = normalize_datatype(datatype)
    dt isa Symbol && return string(dt)
    dt == (:rna, :trace) && return "tracerna"
    dt == (:dwelltime, :rna) && return "rnadwelltime"
    (:tracejoint in dt) && return "tracejoint"
    (:trace in dt) && return "trace"
    (:dwelltime in dt) && return "dwelltime"
    (:rnacount in dt || :rna in dt) && return "rna"
    length(dt) == 1 && return string(only(dt))
    throw(ArgumentError("No fit datatype context is defined for combined datatype $(repr(dt))"))
end

"""
    normalize_datatype(datatype::Symbol) -> Symbol

Normalize and validate a user-supplied or internal data type symbol.

# Arguments
- `datatype::Symbol`: Data type symbol (e.g., :rna, :tracegrid).

# Returns
- Validated lowercase `Symbol`.

# Throws
- `ArgumentError` if the type is unsupported.
"""
function normalize_datatype(datatype::Symbol)
    datatype ∈ SUPPORTED_DATATYPES || error(
        "Unsupported datatype '$datatype'. Supported types: $(join(SUPPORTED_DATATYPES, ", "))"
    )
    return datatype
end

"""
    normalize_datatype(datatype::AbstractString) -> Symbol

Normalize and validate a user-supplied or internal data type string.

# Arguments
- `datatype::AbstractString`: Data type string (e.g., "RNA", "tracegrid").

# Returns
- Validated lowercase `Symbol`.

# Throws
- `ArgumentError` if the type is unsupported.
"""
function normalize_datatype(datatype::AbstractString)
    return normalize_datatype(Symbol(lowercase(datatype)))
end

normalize_datatype(datatype::Tuple) = _normalize_modalities(datatype)
normalize_datatype(datatype::AbstractVector) = _normalize_modalities(datatype)

"""
    get_transitions(G::Tuple, transition_hint)

Return a tuple of transitions for each element in `G` (for coupled models).

# Arguments
- `G::Tuple`: Tuple of gene state counts.
- `transition_hint`: Same role as in the `G::Int` method (shared across units).

# Returns
- Tuple of transitions for each model.
"""
function get_transitions(G::Tuple, transition_hint)
    Tuple([get_transitions(g, transition_hint) for g in G])
end

"""
    make_coupling(source::UnitRange{Int64}=1:3, target::UnitRange{Int64}=1:3)

Construct a default coupling structure for coupled models.

# Arguments
- `source::UnitRange{Int64}`: Source unit indices (default 1:3)
- `target::UnitRange{Int64}`: Target unit indices (default 1:3)

# Returns
- `Array`: Array of coupling tuples

# Notes
- Creates coupling structure for models with multiple interacting units
- Each coupling tuple contains source and target information
- Used for specifying how different model units influence each other
"""
function make_coupling(source::UnitRange{Int64}=1:3, target::UnitRange{Int64}=1:3)
    [((1, 2), [(1, Int(s), 2, Int(t))]) for s in source for t in target]
end

"""
    set_decayrate(decayrate::Float64, gene, cell, root)

Return the decay rate, using the provided value or looking it up if negative.

# Arguments
- `decayrate::Float64`: Decay rate (if < 0, will be looked up)
- `gene`: Gene name
- `cell`: Cell type
- `root`: Root directory

# Returns
- `Float64`: Decay rate value

# Notes
- If decayrate < 0, looks up gene-specific decay rate from halflife files
- Otherwise returns the provided decayrate value
- Used for setting mRNA degradation rates in models
"""
function set_decayrate(decayrate::Float64, gene, cell, root)
    resolved = decayrate < 0 ? get_decay(gene, cell, root) : decayrate
    if resolved < 0
        println(gene, " has unresolved negative decay rate, set to 1.0")
        return 1.0
    end
    return resolved
end

"""
    set_decayrate(decayrate::Tuple, gene, cell, root)

Return a tuple of decay rates, using the provided values or looking them up if negative.

# Arguments
- `decayrate::Tuple`: Tuple of decay rates (if any < 0, will be looked up)
- `gene`: Gene name(s)
- `cell`: Cell type
- `root`: Root directory

# Returns
- `Tuple`: Tuple of decay rates

# Notes
- Processes each decay rate in the tuple individually
- For coupled models with multiple genes, handles gene-specific lookups
- If any decay rate < 0, looks up from halflife files
- Used for multi-unit models requiring different decay rates
"""
function set_decayrate(decayrate::Tuple, gene, cell, root)
    return ntuple(length(decayrate)) do i
        decay_gene = gene isa Union{Tuple,AbstractVector} ? gene[i] : gene
        set_decayrate(decayrate[i], decay_gene, cell, root)
    end
end

"""
    normalize_insertstep(R, insertstep)

Enforce insertstep >= 1 everywhere. When R = 0, insertstep is ignored (no RNA steps) and 1 is used.
When R > 0, insertstep is clamped to at least 1; a warning is issued if it was < 1.
"""
function normalize_insertstep(R::Int, insertstep::Int)
    if R == 0
        return 1
    end
    if insertstep < 1
        @warn "insertstep was $insertstep ( < 1 ); set to 1"
        return 1
    end
    return insertstep
end
function normalize_insertstep(R::Tuple, insertstep::Tuple)
    out = collect(insertstep)
    for i in eachindex(R)
        if R[i] == 0
            out[i] = 1
        elseif insertstep[i] < 1
            @warn "insertstep[$i] was $(insertstep[i]) ( < 1 ); set to 1"
            out[i] = 1
        else
            out[i] = insertstep[i]
        end
    end
    return tuple(out...)
end

"""
    reset_S(S::Int, R::Int, insertstep::Int)

Adjust the number of splice sites S if it exceeds R - insertstep + 1.

# Arguments
- `S::Int`: Number of splice sites
- `R::Int`: Number of pre-RNA steps
- `insertstep::Int`: Reporter insertion step

# Returns
- `Int`: Adjusted value of S

# Notes
- Ensures S does not exceed the maximum possible value given R and insertstep
- Maximum S = R - insertstep + 1 (number of RNA steps after insertion)
- Prints warning message if adjustment is made
- Used to prevent invalid model configurations
"""
function reset_S(S::Int, R::Int, insertstep::Int)
    if S > R - insertstep + 1
        S = R - insertstep + 1
        println("Setting S to ", S)
    end
    return S
end

"""
    reset_S(S::Tuple, R::Tuple, insertstep::Tuple)

Adjust each element of S if it exceeds R - insertstep + 1 for coupled models.

# Arguments
- `S::Tuple`: Tuple of splice site counts
- `R::Tuple`: Tuple of pre-RNA step counts
- `insertstep::Tuple`: Tuple of reporter insertion steps

# Returns
- `Tuple`: Tuple of adjusted S values

# Notes
- Processes each unit in coupled models individually
- Converts tuple to array for modification, then back to tuple
- Prints warning message for each unit that requires adjustment
- Used for multi-unit models to ensure valid configurations
"""
function reset_S(S::Tuple, R::Tuple, insertstep::Tuple)
    S = collect(S)
    for i in eachindex(S)
        if S[i] > R[i] - insertstep[i] + 1
            S[i] = R[i] - insertstep[i] + 1
            println("Setting S[$i] to ", S[i])
        end
    end
    return Tuple(S)
end

"""
    reset_nalleles(nalleles, coupling)

Set nalleles to 1 if coupling is nonempty (for coupled models).

# Arguments
- `nalleles`: Number of alleles
- `coupling`: Coupling structure (tuple)

# Returns
- Adjusted nalleles value

# Notes
- For coupled models, forces nalleles to 1 since coupling handles multiple units
- Prints warning message when adjustment is made
- Used to prevent conflicts between coupling and allele counting
- In coupled models, multiple units are treated as separate "alleles"
"""
function reset_nalleles(nalleles, coupling)
    if !isempty(coupling)
        nalleles = 1
        println("Setting nalleles to 1")
    end
    return nalleles
end

"""
    ncoupling(coupling)

Return the number of coupling strength parameters.

Coupling format is `(unit_model, connections::Vector{ConnectionSpec})` or
`(unit_model, connections::Vector{ConnectionSpec}, ranges)`, where `ranges`
encodes per-connection sign modes (see `coupling_ranges`).
"""
ncoupling(coupling) = isempty(coupling) ? 0 : length(coupling[2])

"""
    coupling_ranges(coupling)

Return per-connection coupling sign modes.

- If `coupling` has only two elements `(unit_model, connections)`, all modes
  default to `:free` (no sign constraint, γ ∈ (-1, ∞)).
- If `coupling` has a third element, it is interpreted as:
    * a single `Symbol` (`:free`, `:activate`, or `:inhibit`) applied to all
      connections, or
    * a tuple/vector of such symbols, one per connection.

Valid modes and their semantics:

- `:activate`: γ ∈ (0, ∞)  (log / exp transform)
- `:inhibit`:  γ ∈ (-1, 0) (logit-style transform via `coupling_inhibitory_fwd` / `coupling_inhibitory_inv`)
- `:free`:     γ ∈ (-1, ∞) (shifted-log transform via `log_shift1` / `invlog_shift1`)

For a tied `Rsum` group with `m` simultaneously occupiable R positions, the
lower endpoint is tightened from `-1` to `-1/m`: `:inhibit` uses `(-1/m, 0)`
and `:free` uses `(-1/m, ∞)`. This keeps `1 + mγ` strictly positive.

The returned value is a `Vector{Symbol}` of length `ncoupling(coupling)`.
"""
@inline function _normalize_coupling_mode(mode::Symbol)
    # Accept historical aliases but normalize to the canonical names.
    mode === :positive && return :activate
    mode === :negative && return :inhibit
    mode
end

function coupling_ranges(coupling)
    n = ncoupling(coupling)
    n == 0 && return Symbol[]
    if length(coupling) < 3
        return fill(:free, n)
    end
    ranges = coupling[3]
    if ranges isa Symbol
        m = _normalize_coupling_mode(ranges)
        return fill(m, n)
    elseif ranges isa Tuple || ranges isa AbstractVector
        length(ranges) == n || throw(ArgumentError("coupling_ranges length ($(length(ranges))) must match number of connections ($n)"))
        return [_normalize_coupling_mode(Symbol(r)) for r in ranges]
    else
        throw(ArgumentError("Unsupported coupling_ranges type $(typeof(ranges)); expected Symbol or tuple/vector of Symbols"))
    end
end

"""
    default_coupling_prior_mean(mode::Symbol) -> Float64

Return a sensible prior mean for a single coupling parameter based on its sign mode.

- `:activate` → `0.1`  (weak positive activation)
- `:inhibit`  → `-0.5` (weak inhibition; value is in the logit-space parameter)
- `:free`     → `0.0`  (no preferred direction)
"""
function default_coupling_prior_mean(mode::Symbol)
    m = _normalize_coupling_mode(mode)
    m === :activate && return 0.1
    m === :inhibit  && return -0.5
    return 0.0
end

"""
    default_coupling_prior_means(coupling) -> Vector{Float64}

Return a vector of default prior means (one per coupling connection) based on the
sign modes embedded in `coupling` (via `coupling_ranges`).
"""
function default_coupling_prior_means(coupling)
    modes = coupling_ranges(coupling)
    return [default_coupling_prior_mean(m) for m in modes]
end

# Keywords accepted on positional `fit(...; kw...)` and forwarded into [`make_structures`](@ref) (then [`load_options`](@ref)).
const _MAKE_STRUCTURES_OPTION_KW = (
    :inference_method, :device, :parallel, :parallelism, :gradient,
    :n_mc, :maxiter, :n_samples, :n_adapts, :nuts_delta, :δ, :fd_ε, :nuts_fd_ε, :max_depth, :nuts_max_depth,
    :verbose, :progress, :nuts_verbose, :nuts_progress,
    :time_limit, :advi_time_limit, :σ_floor, :advi_σ_floor, :init_s_raw, :advi_init_s_raw,
    :advi_verbose, :advi_n_mc, :zygote_trace,
    :likelihood_executor, :gradient_checkpoint_length, :hmm_stack, :hmm_checkpoint_steps,
    :hmm_batchsize, :tune_hmm_batchsize, :hmm_batch_tuning_seconds,
    :regularizers,
    :init_jitter, :init_jitter_individual, :init_jitter_noise,
    :propcv_rate, :propcv_noise, :proposal_cv_rates, :proposal_cv_noise,
    :propcv_levels, :proposal_cv_levels, :shared_parameters, :recursive_hierarchy,
    :rna_truncation,
)

function _make_structures_option_kwargs(; kwargs...)
    d = Dict{Symbol,Any}()
    for (k, v) in pairs(kwargs)
        k isa Symbol || continue
        (k in _MAKE_STRUCTURES_OPTION_KW) || continue
        d[k] = v
    end
    return d
end

const _LEGACY_TRACEINFO_DEFAULT = (1.0, 1.0, -1.0, 1.0)

function _spec_get_row(s, k::Symbol, default)
    if s isa AbstractDict
        haskey(s, k) && return s[k]
        ks = string(k)
        haskey(s, ks) && return s[ks]
        return default
    end
    return k in propertynames(s) ? getproperty(s, k) : default
end

function _normalize_string_vec(x)
    x isa AbstractVector{<:AbstractString} && return collect(String, x)
    x isa AbstractVector && return String[string(v) for v in x]
    return String[string(x)]
end

function _traceinfo_tuple_from_trace_specs(trace_specs)
    isempty(trace_specs) && return _LEGACY_TRACEINFO_DEFAULT
    n = length(trace_specs)
    s1 = trace_specs[1]
    interval = Float64(_spec_get_row(s1, :interval, 1.0))
    start = Float64(_spec_get_row(s1, :start, 1.0))
    t_end = Float64(_spec_get_row(s1, :t_end, -1.0))
    if n == 1
        af = _spec_get_row(s1, :active_fraction, 1.0)
        bg = _spec_get_row(s1, :background, 0.0)
        afv = af isa AbstractVector ? (isempty(af) ? 1.0 : Float64(af[1])) : Float64(af)
        bgv = bg isa AbstractVector ? (isempty(bg) ? 0.0 : Float64(bg[1])) : Float64(bg)
        return (interval, start, t_end, afv, bgv)
    end
    af = [_spec_get_row(trace_specs[i], :active_fraction, 1.0) for i in 1:n]
    bg = Float64[_spec_get_row(trace_specs[i], :background, 0.0) for i in 1:n]
    return (interval, start, t_end, af, bg)
end

function _datatype_needs_traceinfo(datatype::Union{AbstractString,Symbol})
    dt = datatype isa Symbol ? datatype : normalize_datatype(datatype)
    return dt === :trace || dt === :tracegrid || dt === :tracejoint || dt === :tracerna
end

function _coalesce_traceinfo(legacy_traceinfo, trace_specs, datatype)
    !isempty(trace_specs) && return _traceinfo_tuple_from_trace_specs(trace_specs)
    legacy_traceinfo !== nothing && return legacy_traceinfo
    _datatype_needs_traceinfo(datatype) || return ()
    return _LEGACY_TRACEINFO_DEFAULT
end

function _coalesce_dttype(legacy_dttype, dwell_specs, datatype)
    legacy_dttype !== nothing && return _normalize_string_vec(legacy_dttype)
    dt = normalize_datatype(datatype)
    (dt === :dwelltime || dt === :rnadwelltime) || return String[]
    if !isempty(dwell_specs)
        dtv = _spec_get_row(dwell_specs[1], :dttype, nothing)
        dtv !== nothing && return _normalize_string_vec(dtv)
    end
    return String[]
end

function _data_folder_path(datapath::NamedTuple, root::String)
    names = keys(datapath)
    vals = map(v -> _data_folder_path(v, root), Base.values(datapath))
    return NamedTuple{names}(vals)
end

function _data_folder_path(datapath::Tuple, root::String)
    return map(v -> _data_folder_path(v, root), datapath)
end

function _data_folder_path(datapath::AbstractVector, root::String)
    return map(v -> _data_folder_path(v, root), datapath)
end

function _data_folder_path(datapath, root::String)
    return folder_path(datapath, root, "data")
end

"""
    make_structures(rinit, datatype::String, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, ...; trace_specs=[], dwell_specs=[], legacy_traceinfo=nothing, legacy_dttype=nothing)

Create and configure data, model, and options structures for fitting.

# Arguments
- `rinit`: Initial rate parameters
- `datatype::String`: Type of data being analyzed
- `datapath`: Path to data files
- `gene`: Gene name
- `cell`: Cell type
- `datacond`: Data condition
- `resultfolder::String`: Results directory stem or resolved path (see [`folder_path`](@ref)); used with `root` to locate prior outputs for proposal reuse
- `label::String`: Label for the analysis
- `fittedparam`: Parameters to fit
- `fixedeffects`: Fixed effects structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `coupling::Tuple`: Coupling structure (default: empty tuple)
- `grid`: Grid parameter (default: nothing)
- `root`: Root directory (default: ".")
- `maxtime`: Maximum wall-clock time for **MH** in **seconds** (default: 60); passed through to [`load_options`](@ref) and compared to elapsed time in [`metropolis_hastings`](@ref)
- `elongationtime`: RNA elongation time (default: 6.0)
- `priormean`: Prior means for parameters (default: empty array)
- `priorcv`: Prior coefficient of variation (default: 10.0)
- `nalleles`: Number of alleles (default: 1)
- `onstates`: ON states for the model (default: empty array)
- `decayrate`: Decay rate (default: -1.0)
- `splicetype`: Splicing type (default: "")
- `probfn`: Probability function (default: prob_Gaussian)
- `noisepriors`: Noise priors (default: empty array)
- `hierarchical`: Hierarchical structure (default: empty tuple)
- `ratetype`: Row selected when a previous `rates_*.txt` file supplies initial
  rates: `"ml"` (best sampled likelihood), `"mean"`, `"median"` (default), or
  `"last"`
- `propcv`: Proposal coefficient of variation (default: 0.01)
- `samplesteps`: Number of sampling steps (default: 1000000)
- `warmupsteps`: Number of warmup steps (default: 0)
- `temp`: Temperature (default: 1.0)
- `temprna`: RNA temperature (default: 1.0)
- `method`: Kolmogorov forward solver (`:auto`, `:uniformization`, `:exp`, `:tsit5`, or an `OrdinaryDiffEq` algorithm such as `Tsit5()`; default: `:auto`)
- `zeromedian`: Whether to zero median (default: true)
- `datacol`: Data column (default: 3)
- `ejectnumber`: Ejection number (default: 1)
- `trace_specs`: Per-unit observation windows for `tracejoint` (default: empty). For **coupled** `tracejoint`, if left empty and `dwell_specs` is empty, defaults are built from the coalesced trace window tuple and `zeromedian` (see `default_trace_specs_for_coupled`) so observed units are set on `TraceData`.
- `dwell_specs`: Container of dwell-time specs per unit (default: empty); used for multi-unit or observation-mapped dwell data when non-empty. Legacy single-unit when empty.
- `legacy_traceinfo`, `legacy_dttype`: optional values read from old `info_*.toml` files (superseded by `trace_specs` / `dwell_specs` on the saved run dict).

# Returns
- `Tuple`: (data, model, options) structures

# Notes
- Validates and adjusts model parameters
- Loads and processes data according to datatype
- Sets up priors and initial conditions
- Creates appropriate model structure based on parameters
- Handles hierarchical, coupled, and grid models
- For legacy `hierarchical=(2, fittedindividual, ...)` models, the first block
  contains population means in physical parameter space and the second contains
  positive population coefficients of variation. Individual values are also
  interpreted in physical space by the hierarchy likelihood.
- Loads proposal covariance via [`get_propcv`](@ref) after fittedparam is determined, enabling validation against actual model parameters
- Optional trailing `kwargs...` (filtered to inference / sampler option keys; see `_MAKE_STRUCTURES_OPTION_KW` in the source) are merged into the run dict before [`load_options`](@ref) (e.g. `inference_method=:nuts`, `parallel=:distributed`, `gradient=:finite`).
"""
function make_structures(rinit, datatype, datapath, gene, cell, datacond, resultfolder::String, label::String, fittedparam, fixedeffects, transitions, G, R, S, insertstep, coupling::Tuple=tuple(), grid=nothing, root=".", maxtime=60, elongationtime=6.0, priormean=Float64[], priorcv=10.0, nalleles=1, onstates=Int[], decayrate=-1.0, splicetype="", probfn=prob_Gaussian, noisepriors=[], hierarchical=tuple(), ratetype="median", propcv=0.01, samplesteps::Int=1000000, warmupsteps=0, temp=1.0, temprna=1.0, method=:auto, zeromedian=true, datacol=3, ejectnumber=1, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; legacy_traceinfo=nothing, legacy_dttype=nothing, kwargs...)
    kw = Dict{Symbol,Any}(pairs(kwargs))
    run_spec = _current_run_spec[] === nothing ? Dict{Symbol,Any}() : Dict{Symbol,Any}(_current_run_spec[])
    shared_parameters = pop!(kw, :shared_parameters, get(run_spec, :shared_parameters, nothing))
    recursive_hierarchy = pop!(kw, :recursive_hierarchy, get(run_spec, :recursive_hierarchy, nothing))
    rna_truncation = normalize_rna_truncation(
        pop!(kw, :rna_truncation, get(run_spec, :rna_truncation, :legacy)),
    )
    recursive_hierarchy === nothing && (recursive_hierarchy = shared_parameters)
    recursive_from_hierarchical = _recursive_hierarchy_from_hierarchical(hierarchical)
    if recursive_hierarchy === nothing && recursive_from_hierarchical !== nothing
        recursive_hierarchy = recursive_from_hierarchical
        hierarchical = tuple()
    end
    gene = check_genename(gene, "[")
    insertstep = normalize_insertstep(R, insertstep)
    S = reset_S(S, R, insertstep)
    if G == 1 && !isempty(transitions)
        println("G=1, transitions are ignored")
        transitions = tuple()
    end
    nalleles = reset_nalleles(nalleles, coupling)
    results_dir = folder_path(resultfolder, root, "results")
    datapath = _data_folder_path(datapath, root)
    datatype_context = fit_datatype_context(datatype)
    dttype = _coalesce_dttype(legacy_dttype, dwell_specs, datatype_context)
    traceinfo = _coalesce_traceinfo(legacy_traceinfo, trace_specs, datatype_context)
    trace_specs_work = trace_specs
    # Coupled tracejoint: empty trace_specs leaves TraceData.units unset in load_data_trace; fill from
    # coalesced traceinfo + zeromedian so HMM masking matches observed units (see default_trace_specs_for_coupled).
    if normalize_datatype(datatype_context) == :tracejoint && isempty(dwell_specs) && isempty(trace_specs_work) && !isempty(coupling)
        trace_specs_work = default_trace_specs_for_coupled(traceinfo, zeromedian, n_observed_trace_units(coupling))
    end
    recursive_loaded = _load_recursive_trace_datasets(
        recursive_hierarchy,
        label,
        gene,
        dttype,
        traceinfo,
        temprna,
        datacol,
        zeromedian,
        yieldfactor,
        trace_specs_work,
        root,
    )
    if recursive_loaded === nothing
        data = load_data(datatype, dttype, datapath, label, gene, datacond, traceinfo, temprna, datacol, zeromedian, yieldfactor, trace_specs_work, dwell_specs; rna_truncation=rna_truncation)
    else
        data, expanded_recursive_specs = recursive_loaded
        recursive_hierarchy = _complete_recursive_hierarchy_spec(recursive_hierarchy, expanded_recursive_specs)
        recursive_hierarchy = _materialize_recursive_initial_ratefiles(recursive_hierarchy, root, resultfolder, ratetype)
    end
    decayrate = set_decayrate(decayrate, gene, cell, root)
    priormean, priorcv = set_priormean(priormean, transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, hierarchical, coupling, grid, datatype_context; priorcv=priorcv)
    rinit = isempty(hierarchical) ? set_rinit(rinit, priormean) : set_rinit(rinit, priormean, transitions, R, S, insertstep, noisepriors, length(data.trace[1]), coupling, grid; nhypersets=hierarchical[1])
    fittedparam = set_fittedparam(fittedparam, datatype_context, transitions, R, S, insertstep, noisepriors, coupling, grid)
    rinit = synchronize_fixed_decay_rates(rinit, decayrate, fittedparam, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    assert_fixed_decay_rates_resolved(rinit, fittedparam, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    proposal_key = _current_name_override[] === nothing ? nothing : _current_name_override[]
    proposal_fittedparam = fittedparam
    proposal_cv_rates = get(kw, :proposal_cv_rates, get(kw, :propcv_rate, get(run_spec, :proposal_cv_rates, get(run_spec, :propcv_rate, 0.0))))
    proposal_cv_noise = get(kw, :proposal_cv_noise, get(kw, :propcv_noise, get(run_spec, :proposal_cv_noise, get(run_spec, :propcv_noise, 0.0))))
    proposal_cv_levels = get(kw, :proposal_cv_levels, get(kw, :propcv_levels, get(run_spec, :proposal_cv_levels, get(run_spec, :propcv_levels, nothing))))
    if !isempty(hierarchical)
        n_all_params = num_all_parameters(transitions, R, S, insertstep, noisepriors) +
                       ncoupling(coupling) +
                       (isnothing(grid) ? 0 : 1)
        fittedindividual = hierarchical[2]
        fittedshared = setdiff(fittedparam, fittedindividual)
        proposal_fittedparam, _, _ = make_fitted_hierarchical(
            fittedshared,
            hierarchical[1],
            fittedindividual,
            n_all_params,
            length(data.trace[1]),
        )
    end
    propcv = get_propcv(propcv, results_dir, label, gene, G, R, S, insertstep, nalleles, proposal_fittedparam, transitions; name_override=proposal_key)
    model = load_model(
        data, rinit, priormean, fittedparam, fixedeffects, transitions, G, R, S, insertstep,
        splicetype, nalleles, priorcv, onstates, decayrate, propcv, probfn, noisepriors, method,
        hierarchical, coupling, grid, zeromedian, ejectnumber, 10, dwell_specs;
        shared_parameters=recursive_hierarchy,
        proposal_cv_rates=proposal_cv_rates,
        proposal_cv_noise=proposal_cv_noise,
        proposal_cv_levels=proposal_cv_levels,
    )
    run = if _current_run_spec[] === nothing
        Dict{Symbol,Any}()
    else
        Dict{Symbol,Any}(_current_run_spec[])
    end
    merge!(
        run,
        Dict{Symbol,Any}(
            :samplesteps => samplesteps,
            :warmupsteps => warmupsteps,
            :maxtime => maxtime,
            :temp => temp,
            :rna_truncation => rna_truncation,
        ),
    )
    merge!(run, Dict{Symbol,Any}(kw))
    # Proposal CV splitting is assembled above into model.proposal. Keep MH from
    # applying the legacy option-level split a second time.
    run[:proposal_cv_rates] = 0.0
    run[:proposal_cv_noise] = 0.0
    options = load_options(run)
    return data, model, options
end

"""
    load_options(run::AbstractDict)

Build the concrete `Options` object (`MHOptions`, `NUTSOptions`, or `ADVIOptions`) from a merged run
specification dict (typically `_current_run_spec[]` merged with explicit `samplesteps` / `warmupsteps` /
`maxtime` / `temp` from [`make_structures`](@ref)).

Shared keys:
- `inference_method`: `:mh` / [`INFERENCE_MH`](@ref), `:nuts` / [`INFERENCE_NUTS`](@ref), `:advi` / [`INFERENCE_ADVI`](@ref)
- `samplesteps`: MH posterior samples; ADVI `maxiter` unless `maxiter` is set explicitly. Ignored by NUTS.
- `warmupsteps`: MH warmup; accepted by NUTS as a compatibility alias for `n_adapts` only when `n_adapts` is not set
- `sample_stride`: MH thinning interval; aliases are accepted for legacy/personal scripts. `samplesteps` remains the total MH sampling steps.
- `merge_max_memory` / `merge_max_gb`: approximate memory budget for multi-chain merge/statistics arrays.
- `device`: `:cpu` or `:gpu` (GPU paths may error if unsupported)
- `parallel` (alias `parallelism`): `:single`, `:threaded`, `:distributed`
- `gradient`: method-specific (`:none`/`:finite`/`:ForwardDiff`/`:Zygote`, with `:forward` accepted as `:ForwardDiff`)
- `likelihood_executor` (alias `hmm_stack`): `:fast` ([`HMM_STACK_MH`](@ref)) vs `:zygote` ([`HMM_STACK_AD`](@ref)) for modalities with dual likelihood implementations (trace HMM today; extensible).
- Experimental MH option `likelihood_executor=:batched`: batch the forward likelihood for hierarchical traces with shared transition rates; see [`ll_hmm_trace`](@ref). Default remains `:fast`.
- `hmm_batchsize=16`: manual/initial batch size. With `tune_hmm_batchsize=true`, each batched MH chain tunes before sampling, even when `warmupsteps=0`.
- `hmm_batch_tuning_seconds=120.0`: soft computational tuning budget, capped at 10% of `maxtime` and deducted from the remaining MH time. An in-flight evaluation can overrun the budget. No proposal adaptation is added.
- `gradient_checkpoint_length` (alias `hmm_checkpoint_steps`): optional positive `Int` frame chunk size for reverse-mode checkpointing on long time-series likelihoods (Zygote); `nothing` leaves globals unchanged except where inference wrappers set them.
- NUTS: `progress` / `nuts_progress` (default **`true`**): AdvancedHMC ProgressMeter bar for single-chain runs; set **`nuts_progress=false`** when you prefer plain logs only.
"""
function _parse_likelihood_executor(v, default::Symbol)
    v === nothing && return default
    v isa AbstractString && return Symbol(lowercase(strip(v)))
    v isa Symbol && return v
    return default
end

function _parse_gradient_checkpoint_length(run::AbstractDict)
    v = get(run, :gradient_checkpoint_length, get(run, :hmm_checkpoint_steps, nothing))
    v === nothing && return nothing
    return Int(v)
end

function load_options(run0::AbstractDict)
    run = Dict{Symbol,Any}(Symbol(string(k)) => v for (k, v) in pairs(run0))
    inference_method = get(run, :inference_method, INFERENCE_MH)
    if inference_method isa AbstractString
        inference_method = Symbol(lowercase(strip(inference_method)))
    end
    if inference_method === :metropolis || inference_method === :metropolis_hastings
        inference_method = INFERENCE_MH
    end
    if inference_method != INFERENCE_MH && !isempty(_normalize_regularizers(get(run, :regularizers, ())))
        throw(ArgumentError("regularizers are currently supported only with inference_method=:mh"))
    end

    device = get(run, :device, :cpu)
    device === nothing && (device = :cpu)
    device isa AbstractString && (device = Symbol(lowercase(strip(device))))
    device isa Symbol || throw(ArgumentError("device must be a Symbol or String, got $(repr(device))"))

    parallel = get(run, :parallel, get(run, :parallelism, :single))
    parallel === nothing && (parallel = :single)
    parallel isa AbstractString && (parallel = Symbol(lowercase(strip(parallel))))
    if parallel === :threads
        parallel = :threaded
    elseif parallel === :dist
        parallel = :distributed
    end
    parallel isa Symbol || throw(ArgumentError("parallel must be a Symbol or String, got $(repr(parallel))"))

    gradient = get(run, :gradient, nothing)
    if gradient isa AbstractString
        gradient = Symbol(lowercase(strip(gradient)))
    end
    if gradient isa Symbol
        if gradient === :forwarddiff || gradient === :forward_diff
            gradient = :ForwardDiff
        elseif gradient === :zygote
            gradient = :Zygote
        elseif gradient === :finitediff
            gradient = :finite
        end
    end

    samplesteps = Int(get(run, :samplesteps, 1_000_000))
    warmupsteps = Int(get(run, :warmupsteps, 0))
    sample_stride = Int(get(run, :sample_stride,
        get(run, :samplestep,
            get(run, :thin,
                get(run, :thin_interval,
                    get(run, :thinning,
                        get(run, :sample_interval,
                            get(run, :sample_every, 1))))))))
    merge_max_memory = if haskey(run, :merge_max_memory) && run[:merge_max_memory] !== nothing
        Int(run[:merge_max_memory])
    elseif haskey(run, :stats_max_memory) && run[:stats_max_memory] !== nothing
        Int(run[:stats_max_memory])
    elseif haskey(run, :merge_max_gb) && run[:merge_max_gb] !== nothing
        Int(ceil(Float64(run[:merge_max_gb]) * 1024^3))
    elseif haskey(run, :stats_max_gb) && run[:stats_max_gb] !== nothing
        Int(ceil(Float64(run[:stats_max_gb]) * 1024^3))
    else
        48 * 1024^3
    end
    maxtime = Float64(get(run, :maxtime, 60.0))
    temp = Float64(get(run, :temp, 1.0))
    init_jitter = Float64(get(run, :init_jitter, 0.0))
    init_jitter_individual = Float64(get(run, :init_jitter_individual, 0.0))
    init_jitter_noise = Float64(get(run, :init_jitter_noise, 0.0))
    proposal_cv_rates = Float64(get(run, :proposal_cv_rates, get(run, :propcv_rate, 0.0)))
    proposal_cv_noise = Float64(get(run, :proposal_cv_noise, get(run, :propcv_noise, 0.0)))

    gck = _parse_gradient_checkpoint_length(run)
    lik_mh = _parse_likelihood_executor(
        get(run, :likelihood_executor, get(run, :hmm_stack, nothing)),
        HMM_STACK_MH,
    )

    if inference_method == INFERENCE_MH || inference_method == :mh
        gh = gradient === nothing ? :none : gradient
        gh isa Symbol || throw(ArgumentError("MH gradient must be a Symbol or nothing, got $(repr(gh))"))
        return MHOptions(
            samplesteps, warmupsteps, maxtime, temp;
            sample_stride=sample_stride,
            merge_max_memory=merge_max_memory,
            init_jitter=init_jitter,
            init_jitter_individual=init_jitter_individual,
            init_jitter_noise=init_jitter_noise,
            proposal_cv_rates=proposal_cv_rates,
            proposal_cv_noise=proposal_cv_noise,
            device=device, parallel=parallel, gradient=gh,
            likelihood_executor=lik_mh,
            gradient_checkpoint_length=gck,
            hmm_batchsize=get(run, :hmm_batchsize, 16),
            tune_hmm_batchsize=get(run, :tune_hmm_batchsize, false),
            hmm_batch_tuning_seconds=get(run, :hmm_batch_tuning_seconds, 120.0),
            regularizers=get(run, :regularizers, ()),
        )
    elseif inference_method == INFERENCE_NUTS || inference_method == :nuts
        nuts_defaults = NUTSOptions()
        n_samples = Int(get(run, :n_samples, nuts_defaults.n_samples))
        n_adapts = if haskey(run, :n_adapts) && run[:n_adapts] !== nothing
            Int(run[:n_adapts])
        elseif warmupsteps > 0
            Int(warmupsteps)
        else
            nuts_defaults.n_adapts
        end
        δ = Float64(get(run, :nuts_delta, get(run, :δ, 0.8)))
        fd_ε = Float64(get(run, :fd_ε, get(run, :nuts_fd_ε, 1e-5)))
        verbose = Bool(get(run, :verbose, get(run, :nuts_verbose, true)))
        progress = Bool(get(run, :progress, get(run, :nuts_progress, true)))
        max_depth = get(run, :max_depth, get(run, :nuts_max_depth, nuts_defaults.max_depth))
        max_depth = max_depth === nothing ? nothing : Int(max_depth)
        g = if gradient === nothing
            :finite
        elseif gradient === :forward
            :ForwardDiff
        elseif gradient === :zygote
            :Zygote
        elseif gradient === :finite || gradient === :finitediff
            :finite
        else
            gradient
        end
        g isa Symbol || throw(ArgumentError("NUTS gradient must be a Symbol or nothing, got $(repr(g))"))
        g in (:ForwardDiff, :Zygote, :finite) || throw(ArgumentError("Invalid NUTS gradient $(repr(g))"))
        lik_nuts = _parse_likelihood_executor(
            get(run, :likelihood_executor, get(run, :hmm_stack, nothing)),
            g === :finite ? HMM_STACK_MH : HMM_STACK_AD,
        )
        return NUTSOptions(;
            n_samples=n_samples,
            n_adapts=n_adapts,
            δ=δ,
            gradient=g,
            fd_ε=fd_ε,
            verbose=verbose,
            progress=progress,
            max_depth=max_depth,
            device=device,
            parallel=parallel,
            likelihood_executor=lik_nuts,
            gradient_checkpoint_length=gck,
        )
    elseif inference_method == INFERENCE_ADVI || inference_method == :advi
        maxiter = Int(get(run, :maxiter, samplesteps))
        n_mc = Int(get(run, :n_mc, get(run, :advi_n_mc, 8)))
        σ_floor = Float64(get(run, :σ_floor, get(run, :advi_σ_floor, 1e-4)))
        init_s_raw = Float64(get(run, :init_s_raw, get(run, :advi_init_s_raw, -4.0)))
        verbose_advi = Bool(get(run, :verbose, get(run, :advi_verbose, false)))
        time_limit = let t = get(run, :time_limit, get(run, :advi_time_limit, nothing))
            t === nothing ? nothing : Float64(t)
        end
        zygote_trace = Bool(get(run, :zygote_trace, false))
        g = if gradient === nothing
            :Zygote
        elseif gradient === :forward
            :ForwardDiff
        elseif gradient === :zygote
            :Zygote
        elseif gradient === :finite || gradient === :finitediff
            :finite
        else
            gradient
        end
        g isa Symbol || throw(ArgumentError("ADVI gradient must be a Symbol or nothing, got $(repr(g))"))
        g in (:ForwardDiff, :Zygote, :finite) || throw(ArgumentError("Invalid ADVI gradient $(repr(g))"))
        lik_advi = _parse_likelihood_executor(
            get(run, :likelihood_executor, get(run, :hmm_stack, nothing)),
            HMM_STACK_AD,
        )
        return ADVIOptions(;
            maxiter=maxiter,
            n_mc=n_mc,
            σ_floor=σ_floor,
            init_s_raw=init_s_raw,
            verbose=verbose_advi,
            gradient=g,
            time_limit=time_limit,
            zygote_trace=zygote_trace,
            device=device,
            parallel=parallel,
            likelihood_executor=lik_advi,
            gradient_checkpoint_length=gck,
        )
    else
        error("Unknown inference_method $(repr(inference_method)); expected one of $(repr(INFERENCE_CHOICES)).")
    end
end

_inference_temp(options::MHOptions) = options.temp
_inference_temp(::NUTSOptions) = 1.0
_inference_temp(::ADVIOptions) = 1.0

"""
    n_observed_trace_units(coupling)

Number of units with observed fluorescence traces, for building `trace_specs` / `data.units`.
For a 3-unit hidden-latent layout (`unit_model` = `(1,2,3)`), returns `2` (enhancer + gene only).
"""
function n_observed_trace_units(coupling::Tuple)
    length(coupling) < 1 && return 0
    um = coupling[1]
    if length(um) == 3 && um == (1, 2, 3)
        return 2
    end
    return length(um)
end

"""
    default_trace_specs_for_coupled(traceinfo, zeromedian, n_units::Int)

Construct `trace_specs` for coupled `tracejoint` when the caller omits them: one NamedTuple per
observed unit (`unit`, `interval`, `start`, `t_end`, `zeromedian`), using `traceinfo[1]` as the
sampling interval and `traceinfo[3]` copied into `t_end` when it is nonnegative; when `traceinfo[3] < 0`, sets
`t_end = -1.0` (same “use full trace / no fixed end” convention as `traceinfo[3] == -1`).
[`load_data_trace`](@ref) passes `spec.t_end` into the effective `traceinfo[3]` used by
[`read_tracefiles`](@ref) (same units as `traceinfo[3]`; `< 0` means read to end of file).
"""
function default_trace_specs_for_coupled(traceinfo, zeromedian, n_units::Int)
    n_units >= 1 || throw(ArgumentError("n_units must be >= 1"))
    interval = Float64(traceinfo[1])
    tracetime = length(traceinfo) >= 3 ? Float64(traceinfo[3]) : -1.0
    t_end = tracetime < 0 ? -1.0 : tracetime
    zm_vec = zeromedian isa AbstractVector ? zeromedian : fill(zeromedian, n_units)
    length(zm_vec) >= n_units || throw(ArgumentError("zeromedian vector length must be >= n_units ($n_units)"))
    return [NamedTuple{(:unit, :interval, :start, :t_end, :zeromedian)}((u, interval, 0.0, t_end, zm_vec[u])) for u in 1:n_units]
end

"""
    default_trace_specs_for_coupled(traceinfo, zeromedian, observed_units::Vector{Int})

Same as `default_trace_specs_for_coupled(traceinfo, zeromedian, length(observed_units))`, but with
`unit` set to `observed_units[i]` (for models where observed units are not contiguous `1:n`, e.g. units 1 and 3).
"""
function default_trace_specs_for_coupled(traceinfo, zeromedian, observed_units::Vector{Int})
    n = length(observed_units)
    n >= 1 || throw(ArgumentError("observed_units must be non-empty"))
    interval = Float64(traceinfo[1])
    tracetime = length(traceinfo) >= 3 ? Float64(traceinfo[3]) : -1.0
    t_end = tracetime < 0 ? -1.0 : tracetime
    zm_vec = zeromedian isa AbstractVector ? zeromedian : fill(zeromedian, n)
    length(zm_vec) >= n || throw(ArgumentError("zeromedian vector length must be >= length(observed_units) ($n)"))
    return [NamedTuple{(:unit, :interval, :start, :t_end, :zeromedian)}((observed_units[i], interval, 0.0, t_end, zm_vec[i])) for i in 1:n]
end

"""
    get_units(dwell_specs, trace_specs)

Return the vector of observed unit indices (1-based) from dwell_specs or trace_specs.
Each spec in either container is a NamedTuple with a `unit` field.
When both are empty, returns Int[] (legacy: no unit subset).
When only one is non-empty, returns [spec.unit for spec in that container].
When both non-empty, returns units from dwell_specs (used e.g. for DwellTimeData).
"""
function get_units(dwell_specs, trace_specs)
    if !isempty(dwell_specs)
        return [spec.unit for spec in dwell_specs]
    elseif !isempty(trace_specs)
        return [spec.unit for spec in trace_specs]
    else
        return Int[]
    end
end

"""
    observed_units_from_dwell_specs(dwell_specs)

Return the vector of observed unit indices from dwell_specs (same order as dwell_specs).
Convenience alias for get_units(dwell_specs, []).
"""
observed_units_from_dwell_specs(dwell_specs) = get_units(dwell_specs, Int[])

"""
    set_trace_background(traceinfo)

Extract background information from traceinfo tuple.

# Arguments
- `traceinfo`: Trace information tuple containing background data

# Returns
- Background information as vector or scalar

# Notes
- Extracts background from 5th element of traceinfo if present
- Handles both scalar and vector background values
- Throws ArgumentError if background information is missing
- Used for trace data preprocessing and normalization
"""
function set_trace_background(traceinfo)
    if length(traceinfo) > 4
        if eltype(traceinfo[5]) <: AbstractVector
            background = Vector[]
            for t in traceinfo[5]
                push!(background, t)
            end
        else
            background = traceinfo[5]
        end
    else
        throw(ArgumentError("Must include trace background"))
        # background = Vector[]
    end
    return background
end

"""
    set_trace_weight(traceinfo)

Calculate trace weights from active fraction information.

# Arguments
- `traceinfo`: Trace information tuple containing active fraction data

# Returns
- Weight values as vector or scalar

# Notes
- Extracts active fraction from 4th element of traceinfo
- Calculates weight as (1 - fraction) / fraction
- Handles both scalar and vector active fractions
- Used for trace data weighting in likelihood calculations
"""
function set_trace_weight(traceinfo)
    if length(traceinfo) < 4
        return 0.0
    else
        if traceinfo[4] isa Vector
            weight = Float64[]
            for f in traceinfo[4]
                push!(weight, max((1. - f) / f, 0.0))
            end
        else
            weight = max((1. - traceinfo[4]) / traceinfo[4], 0.0)
        end
        return weight
    end
end

"""
    zero_median(tracer::Vector{T}, zeromedian::Bool) where {T<:AbstractVector}

Zero-center and scale trace data by subtracting median values.

# Arguments
- `tracer::Vector{T}`: Vector of trace vectors
- `zeromedian::Bool`: Whether to zero-center the traces

# Returns
- `Tuple`: (processed traces, scale factor)

# Notes
- Calculates median and MAD for each trace
- If zeromedian=true, subtracts median and scales by maximum median
- If zeromedian=false, returns traces unchanged with scale=1
- Used for trace normalization in fluorescence data analysis
"""
function zero_median(tracer::Vector{T}, zeromedian::Bool) where {T<:AbstractVector}
    medians = [median(t) for t in tracer]
    mads = [mad(t, normalize=false) for t in tracer]
    scale = max(1., maximum(medians))
    madscale = maximum(mads)
    if zeromedian
        trace = similar(tracer)
        for i in eachindex(tracer)
            trace[i] = (tracer[i] .- medians[i]) ./ scale
        end
    else
        trace = deepcopy(tracer)
        scale = 1.
    end
    return trace, madscale ./ scale
end

"""
    zero_median(tracer::Vector{T}, zeromedian::Bool) where {T<:AbstractMatrix}

Zero-center and scale matrix trace data by subtracting median values.

# Arguments
- `tracer::Vector{T}`: Vector of trace matrices
- `zeromedian::Bool`: Whether to zero-center the traces

# Returns
- `Tuple`: (processed traces, scale factors)

# Notes
- Calculates median and MAD for each column of each matrix
- If zeromedian=true, subtracts median and scales by maximum median per column
- If zeromedian=false, returns traces unchanged with scale=1
- Used for multi-channel trace normalization
"""
function zero_median(tracer::Vector{T}, zeromedian::Bool) where {T<:AbstractMatrix}
    medians = [median(t, dims=1) for t in tracer]
    # Calculate MAD for each column of each matrix
    mads = [reshape([mad(t[:, i], normalize=false) for i in 1:size(t, 2)], 1, :) for t in tracer]
    scale = max.(1., maximum(vcat(medians...), dims=1))
    madscale = median(vcat(mads...), dims=1)
    if zeromedian
        trace = similar(tracer)
        for i in eachindex(tracer)
            trace[i] = (tracer[i] .- medians[i]) ./ scale
        end
    else
        trace = deepcopy(tracer)
        scale = 1.
    end
    return trace, madscale ./ scale
end

"""
    zero_median(tracer::Vector{T}, zeromedian::Vector{Bool}) where {T<:AbstractMatrix}

Zero-center and scale matrix trace data with per-column control.

# Arguments
- `tracer::Vector{T}`: Vector of trace matrices
- `zeromedian::Vector{Bool}`: Boolean vector controlling zero-centering per column

# Returns
- `Tuple`: (processed traces, scale factors)

# Notes
- Applies zero-centering only to columns where zeromedian[i] = true
- Calculates median and MAD for each column of each matrix
- Scales by maximum median per column
- Used for selective trace normalization in multi-channel data
"""
function zero_median(tracer::Vector{T}, zeromedian::Vector{Bool}) where {T<:AbstractMatrix}
    medians = [median(t, dims=1) for t in tracer]
    # Calculate MAD for each column of each matrix
    mads = [reshape([mad(t[:, i], normalize=false) for i in 1:size(t, 2)], 1, :) for t in tracer]
    scale = max.(1., maximum(vcat(medians...), dims=1))
    madscale = median(vcat(mads...), dims=1)
    trace = deepcopy(tracer)
    println("zeromedian: ", zeromedian)
    for z in eachindex(zeromedian)
        if zeromedian[z]
            for i in eachindex(tracer)
                trace[i][:, z] = (tracer[i][:, z] .- medians[i][z]) ./ scale[z]
            end
        else
            scale[z] = 1.
        end
    end
    return trace, madscale ./ scale
end

# function robust_zscore(tracer::Vector, zeromedian=false)
#     if zeromedian
#         trace = similar(tracer)
#         medians = [median(t) for t in tracer]
#         mads = [mad(t) for t in tracer]
#         for i in eachindex(tracer)
#             trace[i] = (tracer[i] .- medians[i]) ./ mad(mads)
#         end
#     else
#         trace = tracer
#     end
#     return trace
# end

"""
    load_data_trace(datapath, label, gene, datacond, traceinfo, datatype::Symbol, col=3, zeromedian=true)

Load and process trace data from files.

# Arguments
- `datapath`: Path to trace data files
- `label`: Label for the dataset
- `gene`: Gene name
- `datacond`: Data condition
- `traceinfo`: Trace information tuple
- `datatype::Symbol`: Type of trace data (:trace, :tracejoint, :tracerna)
- `col`: Column to read from trace files (default: 3)
- `zeromedian`: Whether to zero-center traces (default: true)

# Returns
- Trace data structure (TraceData or TraceRNAData)

# Notes
- Reads trace files using read_tracefiles
- Applies zero-median normalization if requested
- Handles background and weight calculations
- Supports single and joint trace data types
- Throws error if no traces are found
"""
function _normalize_datacond_for_tracefiles(datacond)
    # A single condition stored as `["MOCK"]` would dispatch to the joint `Vector` reader, which only
    # uses `readdir` (non-recursive). The scalar `"MOCK"` reader uses `walkdir` and finds per-gene
    # subfolders; normalize so one condition behaves like the scalar case.
    if datacond isa AbstractVector && length(datacond) == 1
        return string(datacond[1])
    end
    return datacond
end

function _read_tracefiles_for_fit(datapath::String, datacond, traceinfo_eff, col, gene::String)
    dc = _normalize_datacond_for_tracefiles(datacond)
    tracer = read_tracefiles(datapath, dc, traceinfo_eff, col)
    if isempty(tracer) && !isempty(strip(gene)) && isdir(joinpath(datapath, gene))
        tracer = read_tracefiles(joinpath(datapath, gene), dc, traceinfo_eff, col)
    end
    return tracer
end

"""Map legacy huge `t_end` (e.g. old `1e30` sentinel) to `-1.0` so `traceinfo[3]` matches [`read_tracefiles`](@ref)."""
function _sanitize_trace_end_time(t::Float64)
    t < 0 && return t
    (t >= 1e20 || isinf(t)) && return -1.0
    isnan(t) && return -1.0
    return t
end

function _normalize_trace_spec_row_t_end(s)
    hasproperty(s, :t_end) || return s
    te = Float64(getproperty(s, :t_end))
    (te >= 1e20 || isinf(te) || isnan(te)) && return merge(s, (; t_end=-1.0))
    return s
end

"""
    normalize_trace_specs_legacy_t_end!(spec::Dict)

Rewrite `spec[:trace_specs]` rows whose `t_end` is the legacy open-ended sentinel (`≈ 1e30`) to
`t_end = -1.0`, matching current [`default_trace_specs_for_coupled`](@ref). Call before saving
`info_<key>.jld2` so merged old runs do not keep huge `t_end` values that break [`read_tracefiles`](@ref).

Idempotent if `trace_specs` already use `-1.0`.
"""
function normalize_trace_specs_legacy_t_end!(spec::Dict{Symbol,Any})
    ts = get(spec, :trace_specs, nothing)
    (ts === nothing || !isa(ts, AbstractVector) || isempty(ts)) && return spec
    spec[:trace_specs] = [_normalize_trace_spec_row_t_end(s) for s in ts]
    return spec
end

"""Effective `traceinfo[3]` for [`read_tracefiles`](@ref): `spec.t_end` if present, else `traceinfo[3]`. Joint loads use one window; warn if specs disagree."""
function _t_end_from_trace_specs(traceinfo, trace_specs)
    fallback = length(traceinfo) >= 3 ? Float64(traceinfo[3]) : -1.0
    ts = Float64[_sanitize_trace_end_time(Float64(get(s, :t_end, fallback))) for s in trace_specs]
    u = unique(ts)
    if length(u) > 1
        @warn "trace_specs disagree on t_end; joint trace load uses a single end time — using $(ts[1])" t_end_values=ts
    end
    return ts[1]
end

"""Build the `traceinfo` tuple passed to `read_tracefiles`: interval from specs, `t_end` → third slot (like `traceinfo[3]`), tail from `traceinfo`."""
function _traceinfo_eff_from_trace_specs(traceinfo, trace_specs, interval_eff::Float64)
    t3_eff = _t_end_from_trace_specs(traceinfo, trace_specs)
    if length(traceinfo) >= 4
        return (interval_eff, Float64(traceinfo[2]), t3_eff, traceinfo[4:end]...)
    elseif length(traceinfo) == 3
        return (interval_eff, Float64(traceinfo[2]), t3_eff)
    elseif length(traceinfo) == 2
        return (interval_eff, Float64(traceinfo[2]), t3_eff)
    elseif length(traceinfo) == 1
        st = Float64(get(trace_specs[1], :start, 0.0))
        return (interval_eff, st, t3_eff)
    else
        throw(ArgumentError("traceinfo must be non-empty when trace_specs is provided"))
    end
end

function load_data_trace(datapath, label, gene, datacond, traceinfo, datatype::Symbol, col=3, zeromedian=true, yieldfactor::Float64=1.0, trace_specs=[])
    # When trace_specs is provided, override interval, zeromedian, units, and trace end time (t_end → traceinfo[3] for read_tracefiles).
    # When empty, use legacy traceinfo / zeromedian parameters unchanged.
    if !isempty(trace_specs)
        interval_eff = Float64(trace_specs[1].interval)
        if length(traceinfo) >= 1
            t1 = Float64(traceinfo[1])
            if abs(interval_eff - t1) > max(1e-9, 1e-6 * max(abs(t1), abs(interval_eff), 1.0))
                @warn "trace_specs[1].interval ($interval_eff) differs from traceinfo[1] ($t1); load_data uses trace_specs for interval and zeromedian. Align traceinfo[1] or fix trace_specs." traceinfo1=t1 trace_specs_interval=interval_eff
            end
        end
        zm_eff = [spec.zeromedian for spec in trace_specs]
        length(zm_eff) == 1 && (zm_eff = zm_eff[1])  # scalar for single-unit
        traceinfo_eff = _traceinfo_eff_from_trace_specs(traceinfo, trace_specs, interval_eff)
        units_out = [spec.unit for spec in trace_specs]
    else
        traceinfo_eff = traceinfo
        zm_eff = zeromedian
        units_out = Int[]
    end
    if typeof(datapath) <: String
        tracer = _read_tracefiles_for_fit(datapath, datacond, traceinfo_eff, col, gene)
    else
        tracer = _read_tracefiles_for_fit(datapath[1], datacond, traceinfo_eff, col, gene)
    end
    if isempty(tracer)
        base = typeof(datapath) <: String ? datapath : datapath[1]
        sub = joinpath(base, gene)
        msg = "No trace files loaded after searching datapath=$(repr(base))"
        isdir(sub) && (msg *= " and gene subfolder $(repr(sub))")
        msg *= "; datacond=$(repr(datacond)); gene=$(repr(gene)). "
        msg *= "Filenames must contain each `datacond` substring (see `read_tracefiles` in `io.jl`). " *
            "For several joint labels, files must sit in the top level of the trace directory and pair by sorted order; " *
            "for a single label, directories are searched recursively. " *
            "If traces live only under a gene-named folder, set `datapath` to that folder or pass `gene` so `joinpath(datapath, gene)` is tried."
        throw(ArgumentError(msg))
    end
    trace, tracescale = zero_median(tracer, zm_eff)
    println("number of traces: ", length(trace))
    println("datapath: ", datapath)
    println("datacond: ", datacond)
    println("traceinfo: ", traceinfo_eff)
    nframes = round(Int, mean(size.(trace, 1)))  #mean number of frames of all traces
    if length(traceinfo_eff) < 4
        weight = 0.0
        background = 0.0
    else
        weight = set_trace_weight(traceinfo_eff)
        background = set_trace_background(traceinfo_eff)
    end
    if datatype == :trace || datatype == :tracejoint
        return TraceData{typeof(label),typeof(gene),Tuple}(label, gene, traceinfo_eff[1], (trace, background, weight, nframes, tracescale), units_out)
    elseif datatype == :tracerna
        len, h = read_rna(gene, datacond, datapath[2])
        yield = yieldfactor < 1.0 ? (yieldfactor, nhist_loss(len, yieldfactor)) : yieldfactor
        return TraceRNAData{typeof((trace, background, weight, nframes)),typeof(h)}(label, gene, traceinfo_eff[1], (trace, background, weight, nframes), len, h, yield, units_out)
    else
        throw(ArgumentError("Unsupported datatype '$datatype'"))
    end
end


"""
    load_data_grid(datapath, label, gene, datacond, traceinfo)

Load grid data for analysis.

# Arguments
- `datapath`: Path to grid data files
- `label`: Label for the dataset
- `gene`: Gene name
- `datacond`: Data condition
- `traceinfo`: Trace information tuple

# Returns
- GridData structure for analysis
"""
function load_data_grid(datapath, label, gene, datacond, traceinfo)
    # Implementation for grid data loading
    error("load_data_grid not yet implemented")
end

"""
    load_data_tracegrid(datapath, label, gene, datacond, traceinfo)

Load trace data for grid-based analysis.

# Arguments
- `datapath`: Path to trace data files
- `label`: Label for the dataset
- `gene`: Gene name
- `datacond`: Data condition
- `traceinfo`: Trace information tuple

# Returns
- TraceData structure for grid analysis

# Notes
- Reads trace files using read_tracefiles_grid
- Creates TraceData structure with grid-specific parameters
- Used for grid-based model fitting approaches
"""
function load_data_tracegrid(datapath, label, gene, datacond, traceinfo)
    trace = read_tracefiles_grid(datapath, datacond, traceinfo)
    # nframes = traceinfo[3] < 0 ? floor(Int, (720 - traceinfo[2] + traceinfo[1]) / traceinfo[1]) : floor(Int, (traceinfo[3] - traceinfo[2] + traceinfo[1]) / traceinfo[1])
    return TraceData{typeof(label),typeof(gene),Tuple}(label, gene, traceinfo[1], (trace, Vector[], 0.0, 1), Int[])
end

const TRACE_DATATYPES = Set([
    :trace, :tracegrid, :tracejoint, :tracerna
])

function _combined_datapath(datapath::NamedTuple, modality::Symbol, modalities)
    haskey(datapath, modality) ||
        throw(ArgumentError("datapath NamedTuple for combined datatype $(repr(modalities)) is missing :$modality"))
    return getfield(datapath, modality)
end

function _combined_arg(x::NamedTuple, modality::Symbol, modalities, name::Symbol)
    haskey(x, modality) ||
        throw(ArgumentError("$(name) NamedTuple for combined datatype $(repr(modalities)) is missing :$modality"))
    return getfield(x, modality)
end

_combined_arg(x, modality::Symbol, modalities, name::Symbol) = x

function _combined_datapath(datapath, modality::Symbol, modalities)
    if modalities == (:rna, :trace)
        modality === :trace && return datapath isa AbstractString ? datapath : datapath[1]
        modality === :rna && return datapath isa AbstractString ? datapath : datapath[2]
    elseif modalities == (:dwelltime, :rna)
        modality === :rna && return datapath[1]
        modality === :dwelltime && return datapath[2:end]
    elseif length(modalities) == 1
        return datapath
    elseif datapath isa Union{Tuple,AbstractVector} && length(datapath) == length(modalities)
        i = findfirst(==(modality), modalities)
        return datapath[i]
    end
    throw(ArgumentError("datapath for combined datatype $(repr(modalities)) must be a NamedTuple keyed by modality, or a supported legacy layout"))
end

function load_combined_data(modalities::Tuple, dttype, datapath, label, gene, datacond, traceinfo, temprna, datacol=3, zeromedian=true, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; rna_truncation=:legacy)
    legs = map(modalities) do modality
        leg_datatype = modality === :trace ? :trace : modality
        leg_path = _combined_datapath(datapath, modality, modalities)
        leg_label = _combined_arg(label, modality, modalities, :label)
        leg_gene = _combined_arg(gene, modality, modalities, :gene)
        leg_datacond = _combined_arg(datacond, modality, modalities, :datacond)
        leg_trace_specs = modality in (:trace, :tracejoint, :tracegrid) ? trace_specs : []
        leg_dwell_specs = modality === :dwelltime ? dwell_specs : []
        leg = load_data(leg_datatype, dttype, leg_path, leg_label, leg_gene, leg_datacond, traceinfo, temprna, datacol, zeromedian, yieldfactor, leg_trace_specs, leg_dwell_specs; rna_truncation=rna_truncation)
        modality => leg
    end
    return CombinedData(legs...)
end

"""
    load_data(datatype, dttype, datapath, label, gene, datacond, traceinfo, temprna, datacol=3, zeromedian=true, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[])

Load RNA or trace data based on the provided `datatype` string or symbol.

Supports multiple data formats, including steady-state RNA histograms,
dwell time distributions, ON/OFF state durations, and fluorescence traces.

# Arguments
- `datatype`: String or Symbol describing the data type (e.g. "rna", "tracegrid")
- `dttype`: Dwell-time type labels (used for `rnadwelltime` and `dwelltime`; often derived from `dwell_specs` when calling through [`make_structures`](@ref))
- `datapath`: Path(s) to the data file(s)
- `label`: Label for the dataset
- `gene`: Gene name
- `datacond`: Experimental condition
- `traceinfo`: Tuple of trace metadata passed through to trace loaders (when `trace_specs` is non-empty, interval / end-time / tails are aligned with specs — see [`load_data_trace`](@ref))
- `temprna`: Integer divisor for histogram normalization
- `datacol`: Column of trace data to extract (default = 3)
- `zeromedian`: If true, zero-center each trace before fitting (default = true)
- `yieldfactor`: RNA yield / histogram adjustment (default `1.0`)
- `trace_specs`: Per-unit trace observation specs (default empty; see [`make_structures`](@ref))
- `dwell_specs`: Per-unit dwell-time specs (default empty)

# Returns
- A concrete data structure subtype (e.g., `RNAData`, `TraceRNAData`, `DwellTimeData`)

# Throws
- `ArgumentError` if `datatype` is unsupported
"""
function load_data(datatype, dttype, datapath, label, gene, datacond, traceinfo, temprna, datacol=3, zeromedian=true, yieldfactor::Float64=1.0, trace_specs=[], dwell_specs=[]; rna_truncation=:legacy)
    dt = normalize_datatype(datatype)
    if dt isa Tuple
        return load_combined_data(dt, dttype, datapath, label, gene, datacond, traceinfo, temprna, datacol, zeromedian, yieldfactor, trace_specs, dwell_specs; rna_truncation=rna_truncation)
    end
    # Units for non-trace data types come from dwell_specs; for trace types they come from trace_specs.
    units = get_units(dwell_specs, trace_specs)

    if dt == :rna
        len, h = read_rna(gene, datacond, datapath; rna_truncation=rna_truncation)
        yield = yieldfactor < 1.0 ? (yieldfactor, nhist_loss(len, yieldfactor, max_nRNA=500)) : yieldfactor
        return RNAData{typeof(len),typeof(h)}(label, gene, len, h, yield, units)

    elseif dt == :rnacount
        countsRNA, yield_vec, nRNA = read_rnacount(gene, datacond, datapath)
        min_yield = minimum(yield_vec)
        nRNA_computed = min_yield < 1.0 ? nhist_loss(nRNA, min_yield, max_nRNA=500) : nRNA
        return RNACountData(label, gene, nRNA_computed, countsRNA, yield_vec, units)

    elseif dt == :rnaonoff
        len, h = read_rna(gene, datacond, datapath[1]; rna_truncation=rna_truncation)
        h = div.(h, temprna)
        LC = readfile(gene, datacond, datapath[2])
        yield = yieldfactor < 1.0 ? (yieldfactor, nhist_loss(len, yieldfactor, max_nRNA=500)) : yieldfactor
        return RNAOnOffData(label, gene, len, h, LC[:, 1], LC[:, 2], LC[:, 3], yield, units)

    elseif dt == :rnadwelltime
        len, h = read_rna(gene, datacond, datapath[1]; rna_truncation=rna_truncation)
        h = div.(h, temprna)
        bins, DT = read_dwelltimes(datapath[2:end])
        yield = yieldfactor < 1.0 ? (yieldfactor, nhist_loss(len, yieldfactor, max_nRNA=500)) : yieldfactor
        return RNADwellTimeData(label, gene, len, h, bins, DT, dttype, yield, units)

    elseif dt == :dwelltime
        bins, DT = read_dwelltimes(datapath)
        du = isempty(dwell_specs) ? units : observed_units_from_dwell_specs(dwell_specs)
        return DwellTimeData(label, gene, bins, DT, dttype, du)

    elseif dt ∈ TRACE_DATATYPES
        if dt == :tracegrid
            return load_data_tracegrid(datapath, label, gene, datacond, traceinfo)
        else
            return load_data_trace(datapath, label, gene, datacond, traceinfo, dt, datacol, zeromedian, yieldfactor, trace_specs)
        end

    else
        throw(ArgumentError("Unsupported datatype '$datatype'"))
    end
end

"""
    make_reporter_components(transitions::Tuple, G::Int, R, S, insertstep, onstates, dttype, splicetype)

Create reporter components for dwell time analysis.

# Arguments
- `transitions::Tuple`: Model transitions
- `G::Int`: Number of gene states
- `R`: Number of RNA steps
- `S`: Number of splice states
- `insertstep`: Insertion step
- `onstates`: ON states for the model
- `dttype`: Dwell time types
- `splicetype`: Splicing type

# Returns
- `Tuple`: (sojourn states, nonzero rows), components

# Notes
- Creates TDComponents for dwell time analysis
- Determines sojourn states based on onstates and model structure
- Identifies nonzero rows in the component matrix
- Used for dwell time distribution modeling
"""
function make_reporter_components(transitions::Tuple, G::Int, R, S, insertstep, onstates, dttype, splicetype)
    make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, onstates, dttype)
end

"""
    make_reporter_components_DT(transitions, G::Int, R::Int, S::Int, insertstep, splicetype, onstates, dttype, coupling=tuple())

Create reporter components for dwell time analysis.

# Arguments
- `transitions`: Model transitions
- `G::Int`: Number of gene states
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep`: Insertion step
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `dttype`: Dwell time types
- `coupling`: Coupling structure (default: empty tuple)

# Returns
- `Tuple`: (sojourn states, nonzero rows), components

# Notes
- Creates TDComponents for dwell time analysis
- Determines sojourn states based on onstates and model structure
- Identifies nonzero rows in the component matrix
- Used for dwell time distribution modeling
"""
function make_reporter_components_DT(transitions, G::Int, R::Int, S::Int, insertstep, splicetype, onstates, dttype, coupling=tuple())
    sojourn = sojourn_states(onstates, G, R, S, insertstep, dttype)
    components = TDComponents(transitions, G, R, S, insertstep, sojourn, dttype, splicetype)
    nonzeros = nonzero_rows(components)
    return (sojourn, nonzeros), components
end

"""
    make_reporter_components_DT(transitions, G::Tuple, R::Tuple, S::Tuple, insertstep, splicetype, onstates, dttype, coupling)

Create reporter components for coupled dwell time analysis.

# Arguments
- `transitions`: Model transitions for each unit
- `G::Tuple`: Number of gene states for each unit
- `R::Tuple`: Number of RNA steps for each unit
- `S::Tuple`: Number of splice states for each unit
- `insertstep`: Insertion steps for each unit
- `splicetype`: Splicing type
- `onstates`: ON states for each unit
- `dttype`: Dwell time types
- `coupling`: Coupling structure

# Returns
- `Tuple`: (coupled sojourn states, coupled nonzero rows), components

# Notes
- Creates `TDCoupledFullComponents` for multi-unit dwell time analysis (default coupled stack)
- Applies coupling to sojourn states and nonzero rows
- Handles interactions between different model units
- Used for coupled dwell time distribution modeling
"""
function make_reporter_components_DT(transitions, G::Tuple, R::Tuple, S::Tuple, insertstep, splicetype, onstates, dttype, coupling)
    sojourn = sojourn_states(onstates, G, R, S, insertstep, dttype)
    components = TDCoupledFullComponents(coupling, transitions, G, R, S, insertstep, sojourn, dttype)
    unit_model = coupling[1]
    nT_vec = collect(T_dimension(G, R, S, unit_model))
    sojourn_c = [
        [begin
             soj_unit = sojourn[unit_model[k]][i]
             if occursin("G", dttype[unit_model[k]][i])
                 α = unit_model[k]
                 soj_unit = g_sojourn_to_T_sojourn(soj_unit, G[α], R[α], S[α])
             end
             full_state_indices_for_unit_sojourn(k, soj_unit, nT_vec)
         end
         for i in eachindex(sojourn[unit_model[k]])]
        for k in eachindex(unit_model)]
    return (sojourn_c, sojourn_c), components
end

"""
    make_reporter_components_DT(transitions, G::Tuple, R::Tuple, S::Tuple, insertstep, splicetype, dwell_specs, coupling)

Coupled dwell time reporter components from per-unit dwell_specs.

dwell_specs lists only observed units (hidden units may be omitted). Builds full
per-unit onstates and dttype in unit_model order; for units not in dwell_specs uses
a valid placeholder (R=0 needs explicit G-state onstates).
"""
function make_reporter_components_DT(transitions, G::Tuple, R::Tuple, S::Tuple, insertstep, splicetype, dwell_specs, coupling)
    unit_model = coupling[1]
    n_units = length(unit_model)
    placeholder = dwell_specs[1]
    onstates_full = Vector{typeof(placeholder.onstates)}(undef, n_units)
    dttype_full = Vector{typeof(placeholder.dttype)}(undef, n_units)
    for k in 1:n_units
        j = findfirst(s -> s.unit == unit_model[k], dwell_specs)
        if j !== nothing
            onstates_full[k] = dwell_specs[j].onstates
            dttype_full[k] = dwell_specs[j].dttype
        else
            dttype_full[k] = placeholder.dttype
            onstates_full[k] = R[k] == 0 ? [[G[k]] for _ in 1:length(placeholder.dttype)] : placeholder.onstates
        end
    end
    make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, onstates_full, dttype_full, coupling)
end

"""
    make_reporter_components_original(transitions::Tuple, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, probfn, noisepriors, coupling=tuple())

Create original reporter components for trace analysis.

# Arguments
- `transitions::Tuple`: Model transitions
- `G::Int`: Number of gene states
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep::Int`: Insertion step
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure (default: empty tuple)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Creates HMMReporter for hidden Markov model analysis
- Handles mixture models if probfn contains "Mixture"
- Creates TComponents for trace analysis
- Used for fluorescence trace data modeling
"""
function make_reporter_components_original(transitions::Tuple, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, probfn, noisepriors, coupling=tuple())
    nnoise = length(noisepriors)
    n = num_rates(transitions, R, S, insertstep)
    weightind = occursin("Mixture", "$(probfn)") ? n + nnoise : 0
    reporter = HMMReporter(nnoise, num_reporters_per_state(G, R, S, insertstep, onstates), probfn, weightind, off_states(G, R, S, insertstep, onstates), collect(n+1:n+nnoise))
    components = TComponents(transitions, G, R, S, insertstep, splicetype)
    return reporter, components
end

"""
    make_reporter_components(transitions::Tuple, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, probfn, noisepriors, coupling=tuple())

Create reporter components for trace analysis with coupling support.

# Arguments
- `transitions::Tuple`: Model transitions
- `G::Int`: Number of gene states
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep::Int`: Insertion step
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure (default: empty tuple)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Creates HMMReporter for hidden Markov model analysis
- Handles mixture models if probfn contains "Mixture"
- Creates TComponents or TForcedComponents based on coupling
- Used for fluorescence trace data modeling with optional coupling
"""
function make_reporter_components(transitions::Tuple, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, probfn, noisepriors, coupling=tuple(); coupled_stack::Symbol=:full)
    nnoise = length(noisepriors)
    n = num_rates(transitions, R, S, insertstep)
    weightind = occursin("Mixture", "$(probfn)") ? n + nnoise : 0
    reporter = HMMReporter(nnoise, num_reporters_per_state(G, R, S, insertstep, onstates), probfn, weightind, off_states(G, R, S, insertstep, onstates), collect(n+1:n+nnoise))
    if isempty(coupling)
        components = TComponents(transitions, G, R, S, insertstep, splicetype)
    else
        components = TForcedComponents(coupling, transitions, G, R, S, insertstep, splicetype)
    end
    return reporter, components
end

"""
    make_reporter_components(transitions::Tuple, G::Tuple, R::Tuple, S::Tuple, insertstep::Tuple, splicetype, onstates, probfn, noisepriors, coupling)

Create reporter components for coupled trace analysis.

# Arguments
- `transitions::Tuple`: Model transitions for each unit
- `G::Tuple`: Number of gene states for each unit
- `R::Tuple`: Number of RNA steps for each unit
- `S::Tuple`: Number of splice states for each unit
- `insertstep::Tuple`: Insertion steps for each unit
- `splicetype`: Splicing type
- `onstates`: ON states for each unit
- `probfn`: Probability function(s)
- `noisepriors`: Noise priors for each unit
- `coupling`: Coupling structure

# Returns
- `Tuple`: (reporters, components)

# Notes
- Creates HMMReporter for each unit in coupled model
- Handles different probability functions per unit
- Creates `TCoupledFullComponents` for multi-unit trace analysis (default coupled stack)
- Used for coupled fluorescence trace data modeling
- **`coupled_stack`**: `:full` (default) uses `TCoupledFullComponents`; `:legacy` uses `TCoupledComponents` (RG / Kronecker assembly).
"""
function make_reporter_components(transitions::Tuple, G::Tuple, R::Tuple, S::Tuple, insertstep::Tuple, splicetype, onstates, probfn, noisepriors, coupling; coupled_stack::Symbol=:full)
    reporter = HMMReporter[]
    nunits = length(G)
    if probfn isa Union{Tuple,Vector}
        # Pad to nunits if shorter (hidden units at the end have nnoise=0 so probfn is unused)
        if length(probfn) < nunits
            probfn = [probfn..., fill(probfn[end], nunits - length(probfn))...]
        end
    else
        probfn = fill(probfn, nunits)
    end
    n_per_state = num_reporters_per_state(G, R, S, insertstep, coupling[1], onstates)
    for i in eachindex(G)
        nnoise = length(noisepriors[i])
        n = num_rates(transitions[i], R[i], S[i], insertstep[i])
        weightind = occursin("Mixture", "$(probfn)") ? n + nnoise : 0
        push!(reporter, HMMReporter(nnoise, n_per_state[i], probfn[i], weightind, off_states(n_per_state[i]), collect(n+1:n+nnoise)))
    end
    components = if coupled_stack === :full
        TCoupledFullComponents(coupling, transitions, G, R, S, insertstep, splicetype)
    elseif coupled_stack === :legacy
        TCoupledComponents(coupling, transitions, G, R, S, insertstep, splicetype)
    else
        throw(ArgumentError("make_reporter_components (coupled trace): coupled_stack must be :full or :legacy (got $(coupled_stack))"))
    end
    return reporter, components
end


"""
    make_reporter_components(data::AbstractRNAData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1)

Create reporter components for RNA data analysis.

# Arguments
- `data::AbstractRNAData`: RNA data structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Creates MComponents for RNA abundance modeling
- Uses onstates as reporter structure
- Handles RNA decay and splicing processes
- Used for steady-state RNA histogram analysis
"""
function make_reporter_components(data::AbstractRNAData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    # `coupled_stack` is accepted for API compatibility with `load_model`, but RNA-only reporter assembly does not branch on it.
    reporter = onstates
    # Use nRNA_true from data (already computed in load_data)
    # For RNACountData: data.nRNA is already nRNA_true (computed using nhist_loss)
    # For other types: extract nRNA_true from yield tuple (computed in load_data)
    if typeof(data) <: RNACountData
        nRNA_size = data.nRNA  # Already nRNA_true from load_data
    else
        nRNA_size = get_nRNA_true(data.yield, data.nRNA)  # Extract nRNA_true from yield tuple
    end
    components = MComponents(transitions, G, R, nRNA_size, decayrate, splicetype, ejectnumber)
    return reporter, components
end

function _unit_value(x::Tuple, unit::Integer)
    x[unit]
end
function _unit_value(x::AbstractVector, unit::Integer)
    x[unit]
end
_unit_value(x, unit::Integer) = x

function make_reporter_components(data::AbstractRNAData, transitions, G::Tuple, R::Tuple, S::Tuple, insertstep::Tuple, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    unit = isempty(data.units) ? 1 : first(data.units)
    return make_reporter_components(
        data,
        transitions[unit],
        G[unit],
        R[unit],
        S[unit],
        insertstep[unit],
        splicetype,
        onstates,
        _unit_value(decayrate, unit),
        _unit_value(probfn, unit),
        _unit_value(noisepriors, unit),
        tuple(),
        ejectnumber;
        coupled_stack=coupled_stack,
    )
end

"""
    make_reporter_components(data::RNAOnOffData, transitions, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1)

Create reporter components for RNA ON/OFF data analysis.

# Arguments
- `data::RNAOnOffData`: RNA ON/OFF data structure
- `transitions`: Model transitions
- `G::Int`: Number of gene states
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep::Int`: Insertion step
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Tuple`: (onstates, components)

# Notes
- Creates MTAIComponents for RNA ON/OFF analysis
- Automatically determines ON states if not provided
- Handles RNA abundance and ON/OFF state transitions
- Used for combined RNA histogram and ON/OFF state analysis
"""
function make_reporter_components(data::RNAOnOffData, transitions, G::Int, R::Int, S::Int, insertstep::Int, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    # `coupled_stack` is accepted for API compatibility with `load_model`, but ON/OFF reporter assembly does not branch on it.
    if isempty(onstates)
        onstates = on_states(G, R, S, insertstep)
    else
        for i in eachindex(onstates)
            if isempty(onstates[i])
                onstates[i] = on_states(G, R, S, insertstep)
            end
            onstates[i] = Int64.(onstates[i])
        end
    end
    # Use nRNA_true if available (from yield tuple), otherwise use observed nRNA
    nRNA_size = get_nRNA_true(data.yield, data.nRNA)
    return onstates, MTAIComponents(transitions, G, R, S, insertstep, onstates, nRNA_size, decayrate, splicetype, ejectnumber)
end

"""
    full_onstates_dttype_from_dwell_specs(dwell_specs, n_units)

Build full-length onstates and dttype (length n_units) for model construction when some units are hidden.
Observed units get their spec; hidden units get a placeholder (copy of first spec) so coupled TD matrices are built for all units.
"""
function full_onstates_dttype_from_dwell_specs(dwell_specs, n_units)
    observed = observed_units_from_dwell_specs(dwell_specs)
    full_onstates = Vector{typeof(dwell_specs[1].onstates)}(undef, n_units)
    full_dttype = Vector{typeof(dwell_specs[1].dttype)}(undef, n_units)
    placeholder_o = dwell_specs[1].onstates
    placeholder_d = dwell_specs[1].dttype
    for k in 1:n_units
        j = findfirst(==(k), observed)
        if j !== nothing
            full_onstates[k] = dwell_specs[j].onstates
            full_dttype[k] = dwell_specs[j].dttype
        else
            full_onstates[k] = placeholder_o
            full_dttype[k] = placeholder_d
        end
    end
    full_onstates, full_dttype
end

"""
    make_reporter_components(data::DwellTimeData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; dttype_full=nothing)

Create reporter components for dwell time data analysis.

# Arguments
- `data::DwellTimeData`: Dwell time data structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)
- `dttype_full`: Optional full-length dwell type vector for all units (used when some units are hidden).

# Returns
- `Tuple`: (reporter, components)

# Notes
- Delegates to make_reporter_components_DT for dwell time analysis
- Uses dwell time types from data structure (or dttype_full when provided)
- Creates appropriate components for dwell time distribution modeling
- Used for analyzing time spent in different model states
"""
function make_reporter_components(data::DwellTimeData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; dttype_full=nothing, dwell_specs=[], coupled_stack::Symbol=:full)
    # `coupled_stack` is accepted for API compatibility with `load_model`, but dwell-only reporter assembly does not branch on it.
    if !isempty(dwell_specs)
        make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, dwell_specs, coupling)
    else
        dtype = (dttype_full !== nothing) ? dttype_full : data.DTtypes
        make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, onstates, dtype, coupling)
    end
end

"""
    make_reporter_components(data::RNADwellTimeData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1)

Create reporter components for combined RNA and dwell time data analysis.

# Arguments
- `data::RNADwellTimeData`: Combined RNA and dwell time data structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Creates MTComponents combining MComponents and TDComponents
- Handles both RNA abundance and dwell time distributions
- Combines steady-state and kinetic information
- Used for comprehensive transcription analysis
"""
function make_reporter_components(data::RNADwellTimeData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    # `coupled_stack` is accepted for API compatibility with `load_model`, but RNA+dwell reporter assembly does not branch on it.
    reporter, tcomponents = make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, onstates, data.DTtypes, coupling)
    # Use nRNA_true if available (from yield tuple), otherwise use observed nRNA
    nRNA_size = get_nRNA_true(data.yield, data.nRNA)
    mcomponents = MComponents(transitions, G, R, nRNA_size, decayrate, splicetype, ejectnumber)
    # components = MTDComponents(MComponents(transitions, G, R, data.nRNA, decayrate, splicetype, ejectnumber), tcomponents)
    return reporter, MTComponents{typeof(mcomponents),typeof(tcomponents)}(mcomponents, tcomponents)
end

"""
    make_reporter_components(data::AbstractTraceData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1)

Create reporter components for trace data analysis.

# Arguments
- `data::AbstractTraceData`: Trace data structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Delegates to make_reporter_components for trace analysis
- Creates appropriate components for fluorescence trace modeling
- Handles HMM-based analysis of time series data
- Used for live-cell imaging data analysis
"""
function make_reporter_components(data::AbstractTraceData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    make_reporter_components(transitions, G, R, S, insertstep, splicetype, onstates, probfn, noisepriors, coupling; coupled_stack=coupled_stack)
end

"""
    make_reporter_components(data::AbstractTraceHistogramData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1)

Create reporter components for combined trace and histogram data analysis.

# Arguments
- `data::AbstractTraceHistogramData`: Combined trace and histogram data structure
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Tuple`: (reporter, components)

# Notes
- Creates MTComponents combining trace and RNA abundance analysis
- Handles both time series and steady-state data
- Combines fluorescence traces with RNA histograms
- Used for comprehensive transcription analysis with multiple data types
"""
function make_reporter_components(data::AbstractTraceHistogramData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    reporter, tcomponents = make_reporter_components(transitions, G, R, S, insertstep, splicetype, onstates, probfn, noisepriors, coupling; coupled_stack=coupled_stack)
    # Use nRNA_true if available (from yield tuple), otherwise use observed nRNA
    nRNA_size = get_nRNA_true(data.yield, data.nRNA)
    mcomponents = MComponents(transitions, G, R, nRNA_size, decayrate, splicetype, ejectnumber)
    return reporter, MTComponents{typeof(mcomponents),typeof(tcomponents)}(mcomponents, tcomponents)
end

function make_reporter_components(data::CombinedData{NT}, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full) where {NT<:NamedTuple{(:rna, :trace)}}
    reporter, tcomponents = make_reporter_components(data.legs.trace, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber; coupled_stack=coupled_stack)
    nRNA_size = get_nRNA_true(data.legs.rna.yield, data.legs.rna.nRNA)
    mcomponents = MComponents(transitions, G, R, nRNA_size, decayrate, splicetype, ejectnumber)
    return reporter, MTComponents{typeof(mcomponents),typeof(tcomponents)}(mcomponents, tcomponents)
end

function make_reporter_components(data::CombinedData{NT}, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full) where {NT<:NamedTuple{(:dwelltime, :rna)}}
    # `coupled_stack` is accepted for API symmetry; RNA+dwell reporter assembly
    # follows the legacy RNADwellTimeData component structure.
    reporter, tcomponents = make_reporter_components_DT(transitions, G, R, S, insertstep, splicetype, onstates, data.legs.dwelltime.DTtypes, coupling)
    nRNA_size = get_nRNA_true(data.legs.rna.yield, data.legs.rna.nRNA)
    mcomponents = MComponents(transitions, G, R, nRNA_size, decayrate, splicetype, ejectnumber)
    return reporter, MTComponents{typeof(mcomponents),typeof(tcomponents)}(mcomponents, tcomponents)
end

function _combined_primary_modality(modalities)
    for modality in (:tracejoint, :trace, :dwelltime, :rnacount, :rna, :grid)
        modality in modalities && return modality
    end
    return first(modalities)
end

function make_reporter_components(data::CombinedData, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber=1; coupled_stack::Symbol=:full)
    modalities = combined_modalities(data)
    if length(modalities) == 1
        leg = getfield(data.legs, modalities[1])
        return make_reporter_components(leg, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber; coupled_stack=coupled_stack)
    end
    built = map(modalities) do modality
        leg = getfield(data.legs, modality)
        make_reporter_components(leg, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber; coupled_stack=coupled_stack)
    end
    reporters = NamedTuple{modalities}(Tuple(first(x) for x in built))
    components = NamedTuple{modalities}(Tuple(last(x) for x in built))
    primary = _combined_primary_modality(modalities)
    return getfield(reporters, primary), CombinedComponents(components, reporters)
end

"""
    make_grid(transitions, R::Int, S, insertstep, noisepriors, grid)

Create parameter ranges for grid-based analysis.

# Arguments
- `transitions`: Model transitions
- `R::Int`: Number of RNA steps
- `S`: Number of splice states
- `insertstep`: Insertion step
- `noisepriors`: Noise priors
- `grid`: Grid parameter

# Returns
- `Tuple`: (raterange, noiserange, gridrange)

# Notes
- Calculates parameter indices for different parameter types
- raterange: indices for rate parameters
- noiserange: indices for noise parameters
- gridrange: indices for grid parameters
- Used for grid-based parameter search and optimization
"""
function make_grid(transitions, R::Int, S, insertstep, noisepriors, grid)
    n = num_rates(transitions, R, S, insertstep)
    raterange = 1:n
    noiserange = n+1:n+length(noisepriors)
    gridrange = n+length(noisepriors)+1:n+length(noisepriors)+Int(!isnothing(grid))
    raterange, noiserange, gridrange
end

"""
    grid_indices(transitions, R, S, insertstep, reporter, coupling, grid)

Calculate grid parameter indices.

# Arguments
- `transitions`: Model transitions
- `R, S, insertstep`: Model structure parameters
- `reporter`: Reporter structure
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector`: Grid parameter indices

# Notes
- Calculates indices for grid parameters in the full parameter vector
- Used for grid-based model fitting
- Returns single-element array with grid parameter index
"""
function grid_indices(transitions, R, S, insertstep, reporter, coupling, grid)
    [num_all_parameters(transitions, R, S, insertstep, reporter, coupling, grid)]
end

"""
    coupling_indices(transitions, R, S, insertstep, reporter, coupling, grid)

Calculate coupling parameter indices.

# Arguments
- `transitions`: Model transitions
- `R, S, insertstep`: Model structure parameters
- `reporter`: Reporter structure
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector`: Coupling parameter indices

# Notes
- Calculates indices for coupling parameters in the full parameter vector
- Accounts for grid parameters if present
- Returns range of indices for coupling parameters
- Used for coupled model parameter identification
"""
function coupling_indices(transitions, R, S, insertstep, reporter, coupling, grid)
    n = num_all_parameters(transitions, R, S, insertstep, reporter, coupling, grid)
    g = isnothing(grid) ? 0 : 1
    c = ncoupling(coupling)
    collect(n-g-c+1:n-g)
end

function coupling_indices_full(transitions, R, S, insertstep, reporter, coupling, grid)
    indices = coupling_indices(transitions, R, S, insertstep, reporter, coupling, grid)
    targets = Vector{Tuple{Int,Int}}(undef, length(coupling[2]))
    for (i, c) in enumerate(coupling[2])
        targets[i] = (coupling[1][c[3]], c[4])
    end
    indices, targets
end



"""
    make_fitted_hierarchical(fittedshared, nhypersets, fittedindividual, nallparams, nindividuals)

Create fitted parameter vectors for hierarchical models.

# Arguments
- `fittedshared`: Indices of shared parameters to fit
- `nhypersets`: Number of hyperparameter sets
- `fittedindividual`: Indices of individual parameters to fit
- `nallparams`: Total number of parameters per individual
- `nindividuals`: Number of individuals

# Returns
- `Tuple`: (f, fhyper, fpriors)

# Notes
- Creates comprehensive parameter indexing for hierarchical models
- f: all fitted parameters (shared + hyper + individual)
- fhyper: fitted hyper parameters for each hyperparameter set
- fpriors: fitted parameters that have priors (shared + hyper)
- Used for hierarchical model parameter organization
"""
function make_fitted_hierarchical(fittedshared, nhypersets, fittedindividual, nallparams, nindividuals)
    f = union(fittedshared, fittedindividual) # shared parameters come first followed by hyper parameters and individual parameters
    f = sort(f)
    fhyper = [fittedindividual] # fitted hyper parameters correspond to fitted individual parameters
    for i in 1:nhypersets-1
        append!(f, fittedindividual .+ i * nallparams)
        push!(fhyper, fittedindividual .+ i * nallparams)
    end
    fpriors = sort(union(fittedshared, fhyper...)) # priors only apply to shared and hyper parameters
    for i in 1:nindividuals
        append!(f, fittedindividual .+ (i + nhypersets - 1) * nallparams)
    end
    # fhyper =[findall(x -> x in sub_target, f) for sub_target in fhyper]
    f, fhyper, fpriors
end


"""
    make_hierarchical(data, rmean, fittedparam, fixedeffects, transitions, R, S, insertstep, priorcv, noisepriors, hierarchical::Tuple, reporter, coupling=tuple(), couplingindices=nothing, grid=nothing, factor=10, ratetransforms=nothing, zeromedian=true)

Construct hierarchical model traits and priors.

# Arguments
- `data`: Data structure
- `rmean`: Prior means
- `fittedparam`: Fitted parameter indices
- `fixedeffects`: Fixed effects structure
- `transitions, R, S, insertstep`: Model structure parameters
- `priorcv`: Prior coefficient of variation
- `noisepriors`: Noise priors
- `hierarchical::Tuple`: Hierarchical structure tuple
- `reporter`: Reporter structure
- `coupling`: Coupling structure (default: empty tuple)
- `couplingindices`: Coupling parameter indices (default: nothing)
- `grid`: Grid parameter (default: nothing)
- `factor`: Prior scaling factor (default: 10)
- `ratetransforms`: Rate transformations (default: nothing)
- `zeromedian`: Whether to zero median (default: true)

# Returns
- `Tuple`: (hierarchical trait, fittedparam, fixedeffects, priord, ratetransforms)

# Notes
- Creates HierarchicalTrait for multi-level models
- Organizes parameters into shared, hyper, and individual components
- Sets up appropriate prior distributions
- Handles parameter indexing for hierarchical structure
- Population means and individual values use each parameter's physical domain.
  Population-CV blocks are always positive and therefore use log transforms,
  including CVs associated with signed noise means.
"""
function make_hierarchical(data, rmean, fittedparam, fixedeffects, transitions, R, S, insertstep, priorcv, noisepriors, hierarchical::Tuple, reporter, coupling=tuple(), couplingindices=nothing, grid=nothing, factor=10, ratetransforms=nothing, zeromedian=true)
    fittedindividual = hierarchical[2]
    fittedshared = setdiff(fittedparam, fittedindividual)
    nhypersets = hierarchical[1]
    n_all_params = num_all_parameters(transitions, R, S, insertstep, reporter, coupling, grid)
    nindividualparams = length(fittedindividual) # number of fitted params per individual
    nindividuals = length(data.trace[1])
    ratestart = nhypersets * n_all_params + 1
    paramstart = length(fittedshared) + nhypersets * nindividualparams + 1
    fittedparam, fittedhyper, fittedpriors = make_fitted_hierarchical(fittedshared, hierarchical[1], hierarchical[2], n_all_params, nindividuals)
    hierarchy = HierarchicalTrait(nhypersets, n_all_params, nindividualparams, nindividuals, ratestart, paramstart, fittedhyper, fittedshared, fittedpriors)
    fixedeffects = make_fixed(fixedeffects, hierarchical[3], n_all_params, nindividuals)
    # rprior = rmean[1:nhypersets*n_all_params]
    # priord = prior_distribution(rprior, transitions, R, S, insertstep, fittedpriors, priorcv, noisepriors, couplingindices, factor, ratetransforms)
    priord = prior_distribution(rmean, priorcv, ratetransforms, fittedpriors)
    return hierarchy, fittedparam, fixedeffects, priord, ratetransforms
end


"""
    rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates::Int, reporter, zeromedian)

Populate transformation functions for rates and noise parameters.

# Arguments
- `ftransforms`: Array to populate with forward transformations
- `invtransforms`: Array to populate with inverse transformations
- `sigmatransforms`: Array to populate with sigma transformations
- `nrates::Int`: Number of rate parameters
- `reporter`: Reporter structure
- `zeromedian`: Whether to zero-center traces

# Returns
- Nothing (modifies arrays in place)

# Notes
- Adds log/exp transformations for rate parameters
- Handles noise parameters for HMMReporter
- Applies identity transformation for zero-median noise parameters
- Used for parameter transformation in MCMC sampling
"""
function rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates::Int, reporter, zeromedian)
    for i in 1:nrates
        push!(ftransforms, log)
        push!(invtransforms, exp)
        push!(sigmatransforms, sigmalognormal)
    end
    if typeof(reporter) <: HMMReporter
        for i in eachindex(reporter.noiseparams)
            # Handle both Bool and Vector{Bool} for zeromedian
            should_zero = zeromedian isa Bool ? zeromedian :
                          (zeromedian isa Vector{Bool} && length(zeromedian) > 0 ? zeromedian[2] : false)
            # The exGaussian fifth entry is a positive tail scale, not a mean.
            positive_tail = reporter.probfn === prob_ExGaussian && i == 5
            if isodd(i) && should_zero && !positive_tail
                push!(ftransforms, identity)
                push!(invtransforms, identity)
                push!(sigmatransforms, sigmanormal)
            else
                push!(ftransforms, log)
                push!(invtransforms, exp)
                push!(sigmatransforms, sigmalognormal)
            end
        end
    end
end

"""
    rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates::Vector, reporter, zeromedian)

Populate transformation functions for multi-unit models.

# Arguments
- `ftransforms`: Array to populate with forward transformations
- `invtransforms`: Array to populate with inverse transformations
- `sigmatransforms`: Array to populate with sigma transformations
- `nrates::Vector`: Vector of rate counts for each unit
- `reporter`: Reporter structure for each unit
- `zeromedian`: Whether to zero-center traces

# Returns
- Nothing (modifies arrays in place)

# Notes
- Processes each unit in coupled models separately
- Delegates to single-unit rate_transforms! for each unit
- Used for multi-unit model parameter transformations
"""
function rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates::Vector, reporter, zeromedian)
    for n in eachindex(nrates)
        rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates[n], reporter[n], zeromedian)
    end
end


"""
    make_ratetransforms(data, nrates, transitions, G, R, S, insertstep, reporter, coupling, grid, hierarchical, zeromedian, fixedeffects=tuple())

Create transformation functions for all model parameters.

# Arguments
- `data`: Data structure
- `nrates`: Number of rate parameters
- `transitions, G, R, S, insertstep`: Model structure parameters
- `reporter`: Reporter structure
- `coupling`: Coupling structure
- `grid`: Grid parameter
- `hierarchical`: Hierarchical structure
- `zeromedian`: Whether to zero-center traces

# Returns
- `Transformation`: Struct with forward/inverse/sigma transforms

# Notes
- Creates comprehensive transformation functions for all parameters
- Handles rate parameters, noise parameters, coupling parameters, and grid parameters
- Extends transformations for hierarchical models
- Uses each parameter's ordinary transform for population means and individual
  values, and a log transform for every population coefficient of variation
- Used for parameter transformation in MCMC sampling
"""
function _rsum_transform_multiplicities(coupling, couplingindices, fixedeffects, G, R)
    multiplicities = ones(Int, length(couplingindices))
    isempty(coupling) && return multiplicities
    (G isa Tuple && R isa Tuple) || return multiplicities

    # CSV Rsum models are represented as one R-position connection per step and
    # a fixed-effect group tying their coupling parameters.  Recover that group
    # here so its shared gamma can use the correct physical lower bound -1/m.
    # Do not rescale arbitrary tied connections (for example mutually exclusive
    # promoter states), for which the contributions cannot overlap.
    for effect in fixedeffects
        locals = Int[]
        for global_index in effect
            local_index = findfirst(==(global_index), couplingindices)
            local_index === nothing || push!(locals, local_index)
        end
        length(locals) > 1 || continue

        connections = coupling[2][locals]
        β, _, α, t = first(connections)
        source_model = coupling[1][β]
        rrange = (G[source_model] + 1):(G[source_model] + R[source_model])
        is_rsum_group = all(c -> c[1] == β && c[3] == α && c[4] == t && c[2] in rrange,
                            connections)
        is_rsum_group || continue
        multiplicities[locals] .= length(locals)
    end
    multiplicities
end

function _coupling_transform_triplet(mode::Symbol, multiplicity::Int)
    multiplicity >= 1 || throw(ArgumentError("coupling overlap multiplicity must be positive"))
    lower_scale = 1.0 / multiplicity
    if mode === :activate
        return log, exp, sigmalognormal
    elseif mode === :inhibit
        # gamma in (-1/m, 0): logit(m*gamma + 1) maps to the real line.
        f = x -> logit(x / lower_scale + 1.0)
        f_inv = function (y)
            p = invlogit(y)
            δ = oftype(p, eps(Float64))
            p_open = min(max(p, δ), one(p) - δ)
            lower_scale * (p_open - one(p_open))
        end
        return f, f_inv, sigmanormal
    else
        # Free Rsum coupling has the analogous lower bound gamma > -1/m.
        f = x -> log(x + lower_scale)
        f_inv = function (y)
            shifted = max(exp(y), oftype(y, lower_scale * eps(Float64)))
            shifted - lower_scale
        end
        return f, f_inv, sigmalognormal
    end
end

function make_ratetransforms(data, nrates, transitions, G, R, S, insertstep, reporter, coupling, grid, hierarchical, zeromedian, fixedeffects=tuple())
    ftransforms = Function[]
    invtransforms = Function[]
    sigmatransforms = Function[]

    if isa(G, Int) && !isempty(coupling)
        # for forced model, assume that forced data is zero median
        rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates, reporter, true)
    else
        rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates, reporter, zeromedian)
    end

    # rate_transforms!(ftransforms, invtransforms, sigmatransforms, nrates, reporter, zeromedian)

    if !isempty(coupling)
        couplingindices = coupling_indices(transitions, R, S, insertstep, reporter, coupling, grid)
        modes = coupling_ranges(coupling)
        multiplicities = _rsum_transform_multiplicities(coupling, couplingindices, fixedeffects, G, R)
        for i in eachindex(couplingindices)
            mode = i <= length(modes) ? modes[i] : :free
            f, f_inv, f_cv = _coupling_transform_triplet(mode, multiplicities[i])
            push!(ftransforms, f)
            push!(invtransforms, f_inv)
            push!(sigmatransforms, f_cv)
        end
    end
    if !isnothing(grid)
        gridindices = grid_indices(transitions, R, S, insertstep, noisepriors, coupling, grid)
        for i in eachindex(gridindices)
            push!(ftransforms, log)
            push!(invtransforms, exp)
            push!(sigmatransforms, sigmalognormal)
        end
    end
    if !isempty(hierarchical)
        fset = copy(ftransforms)
        iset = copy(invtransforms)
        sset = copy(sigmatransforms)
        nindividuals = length(data.trace[1])
        # Hyper blocks after the first contain coefficients of variation.  A CV
        # is positive regardless of the domain of its corresponding parameter.
        for i in 1:hierarchical[1]-1
            ftransforms = vcat(ftransforms, fill(log, length(fset)))
            invtransforms = vcat(invtransforms, fill(exp, length(iset)))
            sigmatransforms = vcat(sigmatransforms, fill(sigmalognormal, length(sset)))
        end
        ftransforms = vcat(ftransforms, repeat(fset, nindividuals))
        invtransforms = vcat(invtransforms, repeat(iset, nindividuals))
        sigmatransforms = vcat(sigmatransforms, repeat(sset, nindividuals))
    end
    Transformation(ftransforms, invtransforms, sigmatransforms)
end

function _normalize_rate_families(rate_families)
    rate_families === nothing && return Dict{Any,Vector{Int}}()
    d = Dict{Any,Vector{Int}}()
    for (k, v) in pairs(rate_families)
        d[k] = collect(Int, v)
    end
    return d
end

function _recursive_hierarchy_trait(recursive_hierarchy)
    recursive_hierarchy === nothing && return nothing
    recursive_hierarchy == false && return nothing
    if recursive_hierarchy isa RecursiveHierarchyTrait
        return recursive_hierarchy
    elseif recursive_hierarchy isa RecursiveHierarchyCachePlan
        return RecursiveHierarchyTrait(recursive_hierarchy, Dict{Any,Vector{Int}}())
    elseif recursive_hierarchy isa NamedTuple || recursive_hierarchy isa AbstractDict
        plan = _spec_get_row(recursive_hierarchy, :cache_plan, _spec_get_row(recursive_hierarchy, :plan, nothing))
        plan isa RecursiveHierarchyCachePlan ||
            throw(ArgumentError("recursive_hierarchy requires a RecursiveHierarchyCachePlan in :cache_plan or :plan"))
        rate_families = _normalize_rate_families(_spec_get_row(recursive_hierarchy, :rate_families, Dict{Any,Vector{Int}}()))
        initial_rates = _spec_get_row(recursive_hierarchy, :initial_rates, Dict{Any,Any}())
        return RecursiveHierarchyTrait(plan, rate_families, initial_rates)
    end
    throw(ArgumentError("unsupported recursive_hierarchy value $(typeof(recursive_hierarchy)); pass a RecursiveHierarchyCachePlan, RecursiveHierarchyTrait, or NamedTuple/Dict"))
end

function _is_recursive_hierarchy_spec(x)
    (x isa NamedTuple || x isa AbstractDict) || return false
    kind = _spec_get_row(x, :kind, _spec_get_row(x, :type, nothing))
    kind in (:shared, "shared", :recursive, "recursive", :recursive_hierarchy, "recursive_hierarchy") && return true
    _spec_get_row(x, :cache_plan, _spec_get_row(x, :plan, nothing)) isa RecursiveHierarchyCachePlan && return true
    _spec_get_row(x, :hierarchy, _spec_get_row(x, :levels, nothing)) isa HierarchySpec && return true
    return false
end

function _recursive_hierarchy_from_hierarchical(hierarchical)
    _is_recursive_hierarchy_spec(hierarchical) || return nothing
    return hierarchical
end

function _recursive_hierarchy_datasets(recursive_hierarchy)
    recursive_hierarchy === nothing && return nothing
    (recursive_hierarchy isa NamedTuple || recursive_hierarchy isa AbstractDict) || return nothing
    datasets = _spec_get_row(
        recursive_hierarchy,
        :datasets,
        _spec_get_row(recursive_hierarchy, :dataset_specs, nothing),
    )
    datasets === nothing && return nothing
    return collect(datasets)
end

function _dataset_spec_with_root(ds::DatasetSpec, root::String)
    DatasetSpec(
        ds.name,
        ds.datatype,
        _data_folder_path(ds.datapath, root),
        ds.datacond;
        metadata=ds.metadata,
        trace_specs=ds.trace_specs,
        dwell_specs=ds.dwell_specs,
    )
end

function _metadata_to_dict(metadata)
    d = Dict{Symbol,Any}()
    if metadata isa NamedTuple
        for k in keys(metadata)
            d[Symbol(k)] = metadata[k]
        end
    elseif metadata isa AbstractDict
        for (k, v) in pairs(metadata)
            d[Symbol(k)] = v
        end
    elseif metadata !== nothing
        for k in propertynames(metadata)
            d[Symbol(k)] = getproperty(metadata, k)
        end
    end
    return d
end

function _metadata_for_loaded_trace(metadata, dataset_name::Symbol, trace_index::Integer)
    d = _metadata_to_dict(metadata)
    get!(d, :dataset, dataset_name)
    d[:trace_index] = trace_index
    d[:trace_id] = Symbol(dataset_name, "_trace", trace_index)
    names = Tuple(keys(d))
    return NamedTuple{names}(Tuple(values(d)))
end

function _trace_specs_for_dataset(ds::DatasetSpec, fallback_trace_specs)
    !isempty(ds.trace_specs) && return ds.trace_specs
    return fallback_trace_specs
end

function _recursive_traceinfo_for_dataset(traceinfo, trace_specs, dt)
    !isempty(trace_specs) && return _coalesce_traceinfo(nothing, trace_specs, dt)
    length(traceinfo) >= 3 && return (Float64(traceinfo[1]), Float64(traceinfo[2]), Float64(traceinfo[3]))
    return _LEGACY_TRACEINFO_DEFAULT[1:3]
end

function _load_recursive_trace_datasets(
    recursive_hierarchy,
    label,
    gene,
    dttype,
    traceinfo,
    temprna,
    datacol,
    zeromedian,
    yieldfactor,
    trace_specs,
    root::String,
)
    datasets = _recursive_hierarchy_datasets(recursive_hierarchy)
    datasets === nothing && return nothing
    isempty(datasets) && throw(ArgumentError("recursive hierarchy :datasets must not be empty"))

    traces = Vector[]
    expanded_specs = DatasetSpec[]
    interval = nothing
    for ds0 in datasets
        ds0 isa DatasetSpec ||
            throw(ArgumentError("recursive hierarchy :datasets entries must be DatasetSpec values; got $(typeof(ds0))"))
        ds = _dataset_spec_with_root(ds0, root)
        dt = normalize_datatype(ds.datatype)
        dt === :trace ||
            throw(ArgumentError("recursive hierarchy trace loader currently supports DatasetSpec datatype :trace; got $(repr(ds.datatype))"))
        ds_trace_specs = _trace_specs_for_dataset(ds, trace_specs)
        ds_traceinfo = _recursive_traceinfo_for_dataset(traceinfo, ds_trace_specs, dt)
        data_i = load_data(
            dt,
            dttype,
            ds.datapath,
            string(ds.name),
            gene,
            ds.datacond,
            ds_traceinfo,
            temprna,
            datacol,
            zeromedian,
            yieldfactor,
            ds_trace_specs,
            ds.dwell_specs,
        )
        data_i isa AbstractTraceData ||
            throw(ArgumentError("recursive hierarchy dataset $(ds.name) loaded $(typeof(data_i)); expected trace data"))
        if interval === nothing
            interval = data_i.interval
        elseif abs(Float64(interval) - Float64(data_i.interval)) > max(1e-9, 1e-6 * max(abs(Float64(interval)), abs(Float64(data_i.interval)), 1.0))
            throw(ArgumentError("recursive hierarchy datasets must share one trace interval; got $(interval) and $(data_i.interval)"))
        end
        for (j, tr) in enumerate(data_i.trace[1])
            push!(traces, tr)
            push!(expanded_specs, DatasetSpec(
                Symbol(ds.name, "_trace", j),
                :trace,
                ds0.datapath,
                ds0.datacond;
                metadata=_metadata_for_loaded_trace(ds0.metadata, ds0.name, j),
                trace_specs=ds_trace_specs,
                dwell_specs=[],
            ))
        end
    end
    isempty(traces) && throw(ArgumentError("recursive hierarchy datasets loaded zero traces"))
    nframes = round(Int, mean(size.(traces, 1)))
    data = TraceData{typeof(label),typeof(gene),Tuple}(label, gene, interval, (traces, Vector[], 0.0, nframes, 1.0), Int[])
    return data, expanded_specs
end

function _complete_recursive_hierarchy_spec(recursive_hierarchy, expanded_specs)
    expanded_specs === nothing && return recursive_hierarchy
    (recursive_hierarchy isa NamedTuple || recursive_hierarchy isa AbstractDict) || return recursive_hierarchy
    plan = _spec_get_row(recursive_hierarchy, :cache_plan, _spec_get_row(recursive_hierarchy, :plan, nothing))
    if plan === nothing
        hierarchy = _spec_get_row(recursive_hierarchy, :hierarchy, _spec_get_row(recursive_hierarchy, :levels, nothing))
        hierarchy isa HierarchySpec ||
            throw(ArgumentError("recursive hierarchy keyed format requires :hierarchy or :levels when :cache_plan is not supplied"))
        transition_families = _spec_get_row(recursive_hierarchy, :transition_families, nothing)
        emission_families = _spec_get_row(recursive_hierarchy, :emission_families, nothing)
        transition_families === nothing &&
            throw(ArgumentError("recursive hierarchy keyed format requires :transition_families when :cache_plan is not supplied"))
        emission_families === nothing &&
            throw(ArgumentError("recursive hierarchy keyed format requires :emission_families when :cache_plan is not supplied"))
        plan = recursive_hierarchy_cache_plan(
            hierarchy,
            expanded_specs;
            transition_families=transition_families,
            emission_families=emission_families,
        )
    end
    rate_families = _spec_get_row(recursive_hierarchy, :rate_families, Dict{Any,Vector{Int}}())
    initial_rates = _spec_get_row(recursive_hierarchy, :initial_rates, Dict{Any,Any}())
    initial_ratefiles = _spec_get_row(recursive_hierarchy, :initial_ratefiles, Dict{Any,Any}())
    return (cache_plan=plan, rate_families=rate_families, initial_rates=initial_rates, initial_ratefiles=initial_ratefiles)
end

function _resolve_recursive_ratefile_path(path, root::String, resultfolder::String)
    path === nothing && return nothing
    s = String(path)
    isempty(s) && return nothing
    isabspath(s) && return s
    results_path = joinpath(folder_path(resultfolder, root, "results"), s)
    isfile(results_path) && return results_path
    return joinpath(root, s)
end

function _materialize_recursive_initial_ratefiles(recursive_hierarchy, root::String, resultfolder::String, ratetype::String)
    recursive_hierarchy === nothing && return recursive_hierarchy
    (recursive_hierarchy isa NamedTuple || recursive_hierarchy isa AbstractDict) || return recursive_hierarchy
    ratefiles = _spec_get_row(recursive_hierarchy, :initial_ratefiles, Dict{Any,Any}())
    isempty(ratefiles) && return recursive_hierarchy
    initial_rates = Dict{Any,Any}()
    for (key, path0) in pairs(ratefiles)
        path = _resolve_recursive_ratefile_path(path0, root, resultfolder)
        if path === nothing || !isfile(path)
            @warn "recursive_hierarchy initial rate file not found" key path=path0
            continue
        end
        initial_rates[key] = readrates(path, get_row(ratetype))
    end
    existing = _spec_get_row(recursive_hierarchy, :initial_rates, Dict{Any,Any}())
    merged_rates = Dict{Any,Any}(pairs(existing))
    merge!(merged_rates, initial_rates)
    if recursive_hierarchy isa NamedTuple
        d = Dict{Symbol,Any}()
        for (k, v) in pairs(recursive_hierarchy)
            d[Symbol(k)] = v
        end
        d[:initial_rates] = merged_rates
        return (; d...)
    else
        d = Dict{Any,Any}(pairs(recursive_hierarchy))
        d[:initial_rates] = merged_rates
        return d
    end
end

function _expand_recursive_vector(v::AbstractVector, base_indices::Vector{Int}, name::Symbol)
    length(v) == length(base_indices) && return v
    maximum(base_indices; init=0) <= length(v) && return v[base_indices]
    throw(ArgumentError("recursive_hierarchy $name length $(length(v)) is incompatible with $(length(base_indices)) recursive parameters and base indices $(repr(base_indices))"))
end

_expand_recursive_priorcv(priorcv::Number, base_indices::Vector{Int}) = priorcv
_expand_recursive_priorcv(priorcv::AbstractVector, base_indices::Vector{Int}) =
    _expand_recursive_vector(priorcv, base_indices, :priorcv)

function _expand_recursive_fittedparam(fittedparam, base_indices::Vector{Int})
    isempty(fittedparam) && return collect(eachindex(base_indices))
    base_fit = Set(Int.(fittedparam))
    return [i for i in eachindex(base_indices) if base_indices[i] in base_fit]
end

function _recursive_initial_rate_candidates(assignment, family)
    candidates = Any[assignment.dataset, assignment.path]
    haskey(assignment.parameter_groups, family) && push!(candidates, assignment.parameter_groups[family])
    for k in keys(assignment.path)
        push!(candidates, assignment.path[k])
    end
    if haskey(assignment.parameter_groups, family)
        group = assignment.parameter_groups[family]
        for k in keys(group)
            push!(candidates, group[k])
        end
    end
    return candidates
end

function _recursive_initial_rate_value(initial_rates::AbstractDict, trait::RecursiveHierarchyTrait, pidx::Integer)
    base_idx = trait.parameter_base_indices[pidx]
    family = nothing
    for (fam, indices) in trait.rate_families
        if base_idx in indices
            family = fam
            break
        end
    end
    family === nothing && return nothing
    found = Float64[]
    found_keys = Any[]
    for aidx in axes(trait.assignment_parameter_indices, 2)
        trait.assignment_parameter_indices[base_idx, aidx] == pidx || continue
        assignment = trait.cache_plan.assignments[aidx]
        for key in _recursive_initial_rate_candidates(assignment, family)
            haskey(initial_rates, key) || continue
            rates = initial_rates[key]
            length(rates) >= base_idx || throw(ArgumentError("recursive_hierarchy initial rates for $(repr(key)) have length $(length(rates)); need base index $base_idx"))
            push!(found, Float64(rates[base_idx]))
            push!(found_keys, key)
            break
        end
    end
    isempty(found) && return nothing
    if any(x -> abs(x - found[1]) > max(1e-9, 1e-6 * max(abs(x), abs(found[1]), 1.0)), found)
        @warn "shared initial complete rates disagree for tied parameter; using first value" parameter_index=pidx base_index=base_idx family keys=found_keys values=found
    end
    return found[1]
end

function _initialize_recursive_rates_from_complete_rates(r, rmean, trait::RecursiveHierarchyTrait)
    isempty(trait.initial_rates) && return r, rmean
    length(r) == length(trait.parameter_base_indices) && return r, rmean
    out = similar(r, length(trait.parameter_base_indices))
    outmean = similar(rmean, length(trait.parameter_base_indices))
    for pidx in eachindex(trait.parameter_base_indices)
        value = _recursive_initial_rate_value(trait.initial_rates, trait, pidx)
        if value === nothing
            base_idx = trait.parameter_base_indices[pidx]
            length(r) >= base_idx || throw(ArgumentError("recursive_hierarchy cannot initialize parameter $pidx: no complete rate source and base index $base_idx exceeds rinit length $(length(r))"))
            value = r[base_idx]
        end
        out[pidx] = Float64(value)
        outmean[pidx] = Float64(value)
    end
    return out, outmean
end

function _fit_noise_parameter_indices(nrates::Integer, reporter::HMMReporter)
    Set(nrates+1:nrates+reporter.n)
end

function _fit_noise_parameter_indices(nrates::AbstractVector{<:Integer}, reporter::AbstractVector{<:HMMReporter})
    inds = Set{Int}()
    offset = 0
    for i in eachindex(nrates)
        union!(inds, offset+nrates[i]+1:offset+nrates[i]+reporter[i].n)
        offset += nrates[i] + reporter[i].n
    end
    return inds
end

_fit_noise_parameter_indices(nrates, reporter) = Set{Int}()

function _fit_base_parameter_index(idx::Integer, nbase::Integer)
    nbase <= 0 && return idx
    return mod1(idx, nbase)
end

_fit_proposal_scalar_fallback(propcv::AbstractVector, default_cv::Real) = Float64(default_cv)
_fit_proposal_scalar_fallback(propcv, default_cv::Real) = Float64(propcv)

function _normalize_proposal_cv_levels(proposal_cv_levels)
    proposal_cv_levels === nothing && return Dict{Any,Float64}()
    proposal_cv_levels isa AbstractDict ||
        throw(ArgumentError("propcv_levels/proposal_cv_levels must be a Dict-like object or nothing, got $(typeof(proposal_cv_levels))"))
    out = Dict{Any,Float64}()
    for (k, v) in pairs(proposal_cv_levels)
        fv = Float64(v)
        fv >= 0.0 || throw(ArgumentError("propcv_levels[$(repr(k))] must be nonnegative, got $(repr(v))"))
        out[k] = fv
    end
    if haskey(out, :shared) && !haskey(out, :top)
        out[:top] = out[:shared]
    elseif haskey(out, :top) && !haskey(out, :shared)
        out[:shared] = out[:top]
    end
    return out
end

function _fit_proposal_cv_map_value(pcv::AbstractDict, key)
    haskey(pcv, key) || return nothing
    value = pcv[key]
    value > 0.0 ? value : nothing
end

function _fit_recursive_parameter_family(trait::RecursiveHierarchyTrait, base_idx::Integer)
    for (family, inds) in pairs(trait.rate_families)
        base_idx in inds && return family
    end
    return nothing
end

function _recursive_assignment_for_parameter(trait::RecursiveHierarchyTrait, base_idx::Integer, pidx::Integer)
    size(trait.assignment_parameter_indices, 1) >= base_idx || return nothing
    for aidx in axes(trait.assignment_parameter_indices, 2)
        trait.assignment_parameter_indices[base_idx, aidx] == pidx && return aidx
    end
    return nothing
end

function _recursive_owner_level(owner::NamedTuple)
    ks = keys(owner)
    isempty(ks) && return nothing
    return ks[end]
end

function _recursive_proposal_cv_override(pcv::AbstractDict, trait::RecursiveHierarchyTrait, fitted_idx::Integer)
    1 <= fitted_idx <= length(trait.parameter_base_indices) || return nothing
    base_idx = trait.parameter_base_indices[fitted_idx]
    family = _fit_recursive_parameter_family(trait, base_idx)
    family === nothing && return nothing
    aidx = _recursive_assignment_for_parameter(trait, base_idx, fitted_idx)
    aidx === nothing && return nothing
    assignment = trait.cache_plan.assignments[aidx]
    haskey(assignment.parameter_groups, family) || return nothing
    owner = assignment.parameter_groups[family]
    level = _recursive_owner_level(owner)

    candidates = Any[
        (family=family, owner=owner),
        (family, owner),
        owner,
    ]
    for k in reverse(keys(owner))
        v = owner[k]
        push!(candidates, (family=family, level=k, value=v))
        push!(candidates, (family, k, v))
        push!(candidates, (k, v))
        k === :top || push!(candidates, v)
    end
    if level !== nothing
        push!(candidates, (family=family, level=level))
        push!(candidates, (family, level))
    end
    push!(candidates, family)
    level !== nothing && push!(candidates, level)

    for key in candidates
        value = _fit_proposal_cv_map_value(pcv, key)
        value === nothing || return value
    end
    return nothing
end

function _assemble_proposalcv(
    propcv,
    fittedparam,
    nrates,
    reporter,
    recursive_trait::Union{Nothing,RecursiveHierarchyTrait};
    proposal_cv_rates::Real=0.0,
    proposal_cv_noise::Real=0.0,
    proposal_cv_levels=nothing,
)
    pcv_rates = Float64(proposal_cv_rates)
    pcv_noise = Float64(proposal_cv_noise)
    pcv_rates >= 0.0 || throw(ArgumentError("propcv_rate/proposal_cv_rates must be nonnegative, got $(repr(proposal_cv_rates))"))
    pcv_noise >= 0.0 || throw(ArgumentError("propcv_noise/proposal_cv_noise must be nonnegative, got $(repr(proposal_cv_noise))"))
    pcv_levels = _normalize_proposal_cv_levels(proposal_cv_levels)
    (pcv_rates > 0.0 || pcv_noise > 0.0 || !isempty(pcv_levels)) || return propcv
    if propcv isa Tuple || propcv isa AbstractMatrix
        @warn "split proposal CV options ignored because proposal covariance is matrix-based"
        return propcv
    end
    fallback_cv = _fit_proposal_scalar_fallback(propcv, one(Float64))
    noise_inds = _fit_noise_parameter_indices(nrates, reporter)
    nbase = nrates isa Integer ? nrates + reporter.n : 0
    cv = Vector{Float64}(undef, length(fittedparam))
    for i in eachindex(fittedparam)
        base_idx = _fit_base_parameter_index(fittedparam[i], nbase)
        rate_cv = pcv_rates > 0.0 ? pcv_rates : fallback_cv
        noise_cv = pcv_noise > 0.0 ? pcv_noise : rate_cv
        cv[i] = base_idx in noise_inds ? noise_cv : rate_cv
    end
    if recursive_trait !== nothing && !isempty(pcv_levels)
        for i in eachindex(fittedparam)
            override = _recursive_proposal_cv_override(pcv_levels, recursive_trait, fittedparam[i])
            override === nothing || (cv[i] = override)
        end
    end
    @info "Assembled proposal CV vector" proposal_cv_rates=pcv_rates proposal_cv_noise=pcv_noise proposal_cv_levels=pcv_levels nparams=length(cv)
    return cv
end

function _compile_recursive_trait_and_layout(
    recursive_trait,
    r,
    rmean,
    priorcv,
    fittedparam,
    ratetransforms,
    nrates,
    reporter,
)
    recursive_trait === nothing && return recursive_trait, r, rmean, priorcv, fittedparam, ratetransforms
    nrates isa Int ||
        throw(ArgumentError("recursive_hierarchy currently supports flat single-unit trace models; coupled/multi-unit rate splitting will be added separately"))
    reporter isa HMMReporter ||
        throw(ArgumentError("recursive_hierarchy currently requires a single HMMReporter"))
    isempty(recursive_trait.rate_families) &&
        throw(ArgumentError("recursive_hierarchy requires rate_families covering transition and emission parameter indices"))
    nbase = nrates + reporter.n
    trait = isempty(recursive_trait.parameter_base_indices) ?
        compile_recursive_hierarchy_trait(
            recursive_trait.cache_plan,
            recursive_trait.rate_families,
            nbase;
            transition_indices=1:nrates,
            emission_indices=(nrates + 1):nbase,
        ) :
        recursive_trait
    if isempty(trait.initial_rates) && !isempty(recursive_trait.initial_rates)
        trait = RecursiveHierarchyTrait(
            trait.cache_plan,
            trait.rate_families,
            recursive_trait.initial_rates,
            trait.parameter_base_indices,
            trait.assignment_parameter_indices,
            trait.transition_group_parameter_indices,
            trait.emission_group_parameter_indices,
        )
    end
    base_indices = trait.parameter_base_indices
    r, rmean = _initialize_recursive_rates_from_complete_rates(r, rmean, trait)
    r = _expand_recursive_vector(r, base_indices, :rinit)
    rmean = _expand_recursive_vector(rmean, base_indices, :priormean)
    priorcv = _expand_recursive_priorcv(priorcv, base_indices)
    fittedparam = _expand_recursive_fittedparam(fittedparam, base_indices)
    ratetransforms = Transformation(
        ratetransforms.f[base_indices],
        ratetransforms.f_inv[base_indices],
        ratetransforms.f_cv[base_indices],
    )
    return trait, r, rmean, priorcv, fittedparam, ratetransforms
end


"""
    load_model(data, r, rmean, fittedparam, fixedeffects, transitions, G, R, S, insertstep, splicetype, nalleles, priorcv, onstates, decayrate, propcv, probfn, noisepriors, method, hierarchical, coupling, grid, zeromedian=true, ejectnumber=1, factor=10, dwell_dttype_full=nothing)

Construct and return the appropriate model struct for the given data and options.
When `dwell_dttype_full` is provided and data is DwellTimeData, it is used (full-length dttype for all units) so that coupled TD matrices are built correctly when some units are hidden.

For **coupled trace** / `AbstractTraceData`, keyword **`coupled_stack`** selects the transition-matrix assembly:
`:full` (default, `TCoupledFullComponents`) or `:legacy` (`TCoupledComponents`). Dwell-time and RNA paths ignore this keyword.

# Arguments
- `data`: Data structure
- `r`: Initial rate parameters
- `rmean`: Prior means
- `fittedparam`: Fitted parameter indices
- `fixedeffects`: Fixed effects structure
- `transitions, G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type
- `nalleles`: Number of alleles
- `priorcv`: Prior coefficient of variation
- `onstates`: ON states for the model
- `decayrate`: Decay rate
- `propcv`: Proposal coefficient of variation
- `probfn`: Probability function
- `noisepriors`: Noise priors
- `method`: Numerical method
- `hierarchical`: Hierarchical structure
- `coupling`: Coupling structure
- `grid`: Grid parameter
- `zeromedian`: Whether to zero-center traces (default: true)
- `ejectnumber`: Number of mRNAs per burst (default: 1)
- `factor`: Prior scaling factor (default: 10)

# Returns
- Model struct (e.g., `GMmodel`, `GRSMmodel`)

# Notes
- Creates appropriate model based on parameter combinations
- Handles hierarchical, coupled, and grid models
- Sets up traits and prior distributions
- Returns concrete model type based on model complexity
"""
function load_model(data, r, rmean, fittedparam, fixedeffects, transitions, G, R, S, insertstep, splicetype, nalleles, priorcv, onstates, decayrate, propcv, probfn, noisepriors, method, hierarchical, coupling, grid, zeromedian=true, ejectnumber=1, factor=10, dwell_specs=[]; coupled_stack::Symbol=:full, shared_parameters=nothing, recursive_hierarchy=nothing, proposal_cv_rates::Real=0.0, proposal_cv_noise::Real=0.0, proposal_cv_levels=nothing)
    dwell_specs = (dwell_specs === nothing) ? [] : dwell_specs
    # For coupled dwell models, extract full onstates from dwell_specs here.
    if !isempty(dwell_specs) && !isempty(coupling) && G isa Tuple
        n_units = length(coupling[1])
        full_onstates, _ = full_onstates_dttype_from_dwell_specs(dwell_specs, n_units)
        onstates = full_onstates
    end
    insertstep = normalize_insertstep(R, insertstep)
    has_trace_leg = data isa AbstractTraceData || (data isa CombinedData && !isdisjoint((:trace, :tracejoint), combined_modalities(data)))
    reporter, components = if data isa DwellTimeData
        make_reporter_components(data, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber; dwell_specs=dwell_specs, coupled_stack=coupled_stack)
    elseif has_trace_leg
        make_reporter_components(data, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber; coupled_stack=coupled_stack)
    else
        make_reporter_components(data, transitions, G, R, S, insertstep, splicetype, onstates, decayrate, probfn, noisepriors, coupling, ejectnumber)
    end

    nrates = num_rates(transitions, R, S, insertstep)
    ratetransforms = make_ratetransforms(data, nrates, transitions, G, R, S, insertstep, reporter, coupling, grid, hierarchical, zeromedian, fixedeffects)

    if !isempty(coupling)
        couplingindices = coupling_indices(transitions, R, S, insertstep, reporter, coupling, grid)
        ncp = ncoupling(coupling)
        couplingtrait = CouplingTrait(ncp, couplingindices)
    else
        couplingindices = nothing
    end
    if !isnothing(grid)
        gridindices = grid_indices(transitions, R, S, insertstep, noisepriors, coupling, grid)
        gridtrait = GridTrait(grid, gridindices)
    else
        gridindices = nothing
    end
    recursive_hierarchy = recursive_hierarchy === nothing ? shared_parameters : recursive_hierarchy
    recursive_trait = _recursive_hierarchy_trait(recursive_hierarchy)
    recursive_trait, r, rmean, priorcv, fittedparam, ratetransforms = _compile_recursive_trait_and_layout(
        recursive_trait,
        r,
        rmean,
        priorcv,
        fittedparam,
        ratetransforms,
        nrates,
        reporter,
    )
    if isempty(hierarchical)
        propcv = _assemble_proposalcv(
            propcv,
            fittedparam,
            nrates,
            reporter,
            recursive_trait;
            proposal_cv_rates=proposal_cv_rates,
            proposal_cv_noise=proposal_cv_noise,
            proposal_cv_levels=proposal_cv_levels,
        )
    end
    if !isempty(hierarchical)
        hierarchicaltrait, fittedparam, fixedeffects, priord = make_hierarchical(data, rmean, fittedparam, fixedeffects, transitions, R, S, insertstep, priorcv, noisepriors, hierarchical, reporter, coupling, couplingindices, grid, factor, ratetransforms, zeromedian)
        propcv = _assemble_proposalcv(
            propcv,
            fittedparam,
            nrates,
            reporter,
            recursive_trait;
            proposal_cv_rates=proposal_cv_rates,
            proposal_cv_noise=proposal_cv_noise,
            proposal_cv_levels=proposal_cv_levels,
        )
    else
        # priord = prior_distribution(rmean, transitions, R, S, insertstep, fittedparam, priorcv, noisepriors, couplingindices, factor, ratetransforms)
        priord = prior_distribution(rmean, priorcv, ratetransforms, fittedparam)
    end

    CBool = isempty(coupling)
    GBool = isnothing(grid)
    HBool = isempty(hierarchical)

    if recursive_trait !== nothing
        extras = NamedTuple()
        !CBool && (extras = merge(extras, (coupling=couplingtrait,)))
        !GBool && (extras = merge(extras, (grid=gridtrait,)))
        !HBool && (extras = merge(extras, (hierarchical=hierarchicaltrait,)))
        trait = merge(extras, (recursive_hierarchy=recursive_trait,))
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif CBool && GBool && HBool
        if R == 0
            if has_trace_leg
                # For trace data with R=0, still use GRSMmodel but with simplified components
                return GRSMmodel{Nothing,typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(nothing, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
            else
                # For non-trace data with R=0, use GMmodel
                return GMmodel{typeof(r),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(r, transitions, G, nalleles, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
            end
        else
            return GRSMmodel{Nothing,typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(nothing, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
        end
    elseif CBool && GBool && !HBool
        trait = (hierarchical=hierarchicaltrait,)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif CBool && !GBool && HBool
        trait = (grid=gridtrait,)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif CBool && !GBool && !HBool
        trait = (hierarchical=hierarchicaltrait, grid=gridtrait)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif !CBool && GBool && HBool
        trait = (coupling=couplingtrait,)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif !CBool && GBool && !HBool
        trait = (coupling=couplingtrait, hierarchical=hierarchicaltrait)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
    elseif !CBool && !GBool && HBool
        trait = (coupling=couplingtrait, grid=gridtrait)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
        # return GRSMcoupledgridmodel()
    elseif !CBool && !GBool && !HBool
        trait = (coupling=couplingtrait, hierarchical=hierarchicaltrait, grid=gridtrait)
        return GRSMmodel{typeof(trait),typeof(r),typeof(nrates),typeof(G),typeof(priord),typeof(propcv),typeof(fittedparam),typeof(method),typeof(components),typeof(reporter)}(trait, r, ratetransforms, nrates, transitions, G, R, S, insertstep, nalleles, splicetype, priord, propcv, fittedparam, fixedeffects, method, components, reporter)
        # return GRSMcoupledgridhierarchicalmodel()
    end
end

"""
    checklength(r, transitions, R, S, insertstep, reporter)

Check if parameter vector has correct length for the model.

# Arguments
- `r`: Parameter vector
- `transitions`: Model transitions
- `R, S, insertstep`: Model structure parameters
- `reporter`: Reporter structure

# Returns
- Nothing

# Notes
- Validates parameter vector length against expected model parameters
- Includes rate parameters and noise parameters if HMMReporter
- Throws error if parameter vector has wrong length
- Used for parameter validation before model fitting
"""
function checklength(r, transitions, R, S, insertstep, reporter)
    n = num_rates(transitions, R, S, insertstep)
    if typeof(reporter) <: HMMReporter
        (length(r) != n + reporter.n) && throw("r has wrong length")
    else
        (length(r) != n) && throw("r has wrong length")
    end
    nothing
end

"""
    prior_hypercv(transitions, R::Int, S, insertstep, noisepriors)

Generate default hyperparameter coefficient of variation values.

# Arguments
- `transitions`: Model transitions
- `R::Int`: Number of RNA steps
- `S`: Number of splice states
- `insertstep`: Insertion step
- `noisepriors`: Noise priors

# Returns
- `Vector{Float64}`: Coefficient of variation values for hyperparameters

# Notes
- Creates default CV values for hierarchical model hyperparameters
- Uses 1.0 for most parameters, 0.1 for RNA shifts and noise parameters
- Provides reasonable starting values for hyperparameter priors
- Used for hierarchical model setup
"""
function prior_hypercv(transitions, R::Int, S, insertstep, noisepriors)
    [fill(1.0, length(transitions)); 1.0; fill(0.1, R - 1); 1.0; fill(1.0, max(0, S - insertstep + 1)); 1.0; fill(0.1, length(noisepriors))]
end

"""
    prior_hypercv(transitions, R::Tuple, S, insertstep, noisepriors, coupling)

Generate default hyperparameter CV values for coupled models.

# Arguments
- `transitions`: Model transitions for each unit
- `R::Tuple`: Number of RNA steps for each unit
- `S`: Number of splice states for each unit
- `insertstep`: Insertion steps for each unit
- `noisepriors`: Noise priors for each unit
- `coupling`: Coupling structure

# Returns
- `Vector{Float64}`: Coefficient of variation values for hyperparameters

# Notes
- Processes each unit in coupled model separately
- Appends coupling parameter CV values
- Used for hierarchical coupled model setup
"""
function prior_hypercv(transitions, R::Tuple, S, insertstep, noisepriors, coupling)
    rm = Float64[]
    for i in eachindex(R)
        append!(rm, prior_hypercv(transitions[i], R[i], S[i], insertstep[i], noisepriors[i]))
    end
    [rm; fill(1.0, ncoupling(coupling))]
end

"""
    prior_hypercv(transitions, R, S, insertstep, noisepriors, coupling, grid)

Generate default hyperparameter CV values with grid support.

# Arguments
- `transitions`: Model transitions
- `R, S, insertstep`: Model structure parameters
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector{Float64}`: Coefficient of variation values for hyperparameters

# Notes
- Delegates to appropriate prior_hypercv function based on coupling
- Appends grid parameter CV if grid is not nothing
- Used for hierarchical models with optional grid and coupling
"""
function prior_hypercv(transitions, R, S, insertstep, noisepriors, coupling, grid)
    if isempty(coupling)
        pcv = prior_hypercv(transitions, R, S, insertstep, noisepriors)
    else
        pcv = prior_hypercv(transitions, R, S, insertstep, noisepriors, coupling)
    end
    if !isnothing(grid)
        append!(pcv, 1.0)
    end
    pcv
end

# function prior_ratemean_hierarchical(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, nhypersets, coupling=tuple(), cv::Float64=1.0)
#     r = isempty(coupling) ? prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime) : prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, coupling)
#     hypercv = prior_hypercv(transitions, R, S, insertstep, noisepriors, coupling)
#     # hypercv = [fill(1.0, length(transitions)); 1.0; fill(0.1, R - 1); 1.0; fill(1.0, max(0, S - insertstep + 1)); 1.0; fill(.1,length(noisepriors))]
#     append!(r, hypercv)
#     for i in 3:nhypersets
#         append!(r, fill(cv, length(rm)))
#     end
#     r
# end

"""
    prior_ratemean_hierarchical(priormean, hypercv, nhypersets, cv::Float64=1.0)

Create prior means for hierarchical models.

# Arguments
- `priormean`: Base prior means
- `hypercv`: Hyperparameter coefficient of variation values
- `nhypersets`: Number of hyperparameter sets
- `cv::Float64`: Coefficient of variation for additional hyperparameter sets (default: 1.0)

# Returns
- `Vector{Float64}`: Extended prior means for hierarchical model

# Notes
- Extends base prior means with hyperparameter values
- Adds additional hyperparameter sets with specified CV
- Used for hierarchical model prior setup
- Arranges parameters as: shared + hyper + individual
"""
function prior_ratemean_hierarchical(priormean, hypercv, nhypersets, cv::Float64=1.0)
    r = copy(priormean)
    append!(r, hypercv)
    for i in 3:nhypersets
        append!(r, fill(cv, length(priormean)))
    end
    r
end


# function prior_ratemean_grid(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime)
#     [prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime); 0.5]
#     # [fill(0.01, length(transitions)); initprior; fill(R / elongationtime, R); fill(0.1, max(0, S - insertstep + 1)); decayrate; noisepriors; 0.5]
# end

"""
    prior_ratemean_grid(priormean)

Add grid parameter to prior means.

# Arguments
- `priormean`: Base prior means

# Returns
- `Vector{Float64}`: Prior means with grid parameter

# Notes
- Appends grid probability parameter (0.5) to prior means
- Used for grid-based model fitting
- Grid parameter represents probability of grid state
"""
function prior_ratemean_grid(priormean)
    [priormean; 0.5]
end

"""
    AbstractPriorContext

Supertype for which **default prior mean recipe** applies given data (`datatype`) and model layout
(`coupling`, `R` scalar vs tuple, `grid`, `hierarchical`, `transitions`). Used by [`prior_context`](@ref)
and [`set_priormean_empty`](@ref). You may add subtypes and methods to `set_priormean_empty` for custom
workflows.
"""
abstract type AbstractPriorContext end

"""`PriorContextCoupled` selects coupled multi-unit prior construction via `prior_ratemean(..., coupling)`."""
struct PriorContextCoupled <: AbstractPriorContext end

"""Trace-like single-unit GRSM (`datatype` contains `\"trace\"`), no grid/hierarchical, ≥2 transition pairs: use `prior_ratemean_trace`."""
struct PriorContextTraceSingleUnit <: AbstractPriorContext end

"""`PriorContextGenericSingle` selects the default single-unit GRSM `prior_ratemean` recipe."""
struct PriorContextGenericSingle <: AbstractPriorContext end

"""
    prior_context(datatype, coupling, R, grid, hierarchical, transitions) -> AbstractPriorContext

Classify data + model for default **base** prior means (before grid append and hierarchical hyper
rows). **Order:** (1) coupled; (2) trace single-unit recipe; (3) generic single-unit.

See also: [`set_priormean`](@ref), [`set_priormean_empty`](@ref).
"""
function prior_context(datatype::String, coupling, R, grid, hierarchical, transitions)
    if !isempty(coupling)
        return PriorContextCoupled()
    end
    if occursin("trace", datatype) && R isa Int && isnothing(grid) && isempty(hierarchical) && length(transitions) >= 2
        return PriorContextTraceSingleUnit()
    end
    return PriorContextGenericSingle()
end

"""
    set_priormean_empty(ctx, transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, coupling, grid)

Build the **base** prior mean vector for empty `priormean`; `set_priormean` then appends grid and
hierarchical blocks. Extend by adding methods on new `AbstractPriorContext` subtypes.
"""
function set_priormean_empty(::PriorContextTraceSingleUnit, transitions, R::Int, S::Int, insertstep, decayrate, noisepriors, elongationtime, coupling, grid)
    prior_ratemean_trace(transitions, R, S, insertstep, Float64(decayrate), noisepriors, Float64(elongationtime))
end

function set_priormean_empty(::PriorContextCoupled, transitions, R::Tuple, S::Tuple, insertstep::Tuple, decayrate, noisepriors, elongationtime, coupling, grid)
    prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, coupling)
end

function set_priormean_empty(::PriorContextGenericSingle, transitions, R::Int, S::Int, insertstep, decayrate, noisepriors, elongationtime, coupling, grid)
    prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime)
end

"""
    prior_ratemean(transitions, R::Int, S::Int, insertstep, decayrate, noisepriors::Vector, elongationtime::Float64, initprior::Float64=0.1)

Generate default prior means for rate parameters.

# Arguments
- `transitions`: Model transitions
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep`: Insertion step
- `decayrate`: Decay rate
- `noisepriors::Vector`: Noise priors
- `elongationtime::Float64`: RNA elongation time
- `initprior::Float64`: Initial prior value (default: 0.1)

# Returns
- `Vector{Float64}`: Prior means for all parameters

# Notes
- Creates default prior means for all model parameters
- Uses 0.01 for gene transitions, initprior for initiation
- Calculates RNA processing rates from elongation time
- Uses 0.1 for splicing, provided decay rate, and noise priors
- Used for model initialization when no prior means provided
- For **trace** single-unit fits with empty `priormean`, `set_priormean` uses
  `prior_ratemean_trace` instead (see `datatype` in `make_structures`).
"""
function prior_ratemean(transitions, R::Int, S::Int, insertstep, decayrate, noisepriors::Vector, elongationtime::Float64, initprior::Float64=0.1)
    [fill(0.01, length(transitions)); initprior; fill(R / elongationtime, R); fill(0.1, max(0, S - insertstep + 1)); decayrate; noisepriors]
end

"""
    prior_ratemean_trace(transitions, R::Int, S::Int, insertstep, decayrate, noisepriors, elongationtime, initprior=0.1)

Default **prior means** for single-unit **trace** GRSM fits (MS2-style live traces): first two G
transition edges at `0.001`, remaining edges at `0.01`, then initiation, elongation, splicing, decay,
and noise blocks matching the legacy `set_variables` / `trace_prior_variables` recipe.

This is used automatically by `set_priormean` when `priormean` is empty, `datatype` contains
`"trace"`, and the model is a non-coupled, non-hierarchical, non-grid single unit with at least two
transition pairs. Otherwise `prior_ratemean` (generic GRSM) is used.

Coupled (`tracejoint`), hierarchical trace, or grid models keep the previous generic `prior_ratemean`
path unless you pass explicit `priormean`.
"""
function prior_ratemean_trace(transitions, R::Int, S::Int, insertstep, decayrate::Float64, noisepriors::Vector, elongationtime::Float64, initprior::Float64=0.1)
    n_t = length(transitions)
    if n_t < 2
        return prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, initprior)
    end
    [fill(0.001, 2); fill(0.01, n_t - 2); initprior; fill(R / elongationtime, R); fill(0.05, max(0, S - insertstep + 1)); decayrate; noisepriors]
end

"""
    priorcv_trace_grsm(transitions, R, S, insertstep, noisepriors)

Structured **prior CV** vector matching `prior_ratemean_trace` (same block layout). Applied inside
[`set_priormean`](@ref) when `priorcv` is still a scalar and `priormean` was auto-filled for a trace
single-unit fit (`priorcv` keyword passed).
"""
function priorcv_trace_grsm(transitions, R::Int, S::Int, insertstep, noisepriors::Vector)
    nn = length(noisepriors)
    noise_cv = nn == 4 ? [0.2, 0.2, 0.1, 0.1] : fill(0.2, nn)
    [fill(1.0, length(transitions)); 0.2; fill(0.2, R); fill(0.2, max(0, S - insertstep + 1)); 0.1; noise_cv]
end

"""
    trace_prior_variables(transitions, R, S, insertstep, hierarchical, fixed, noisepriors, elongationtime, propcv;
        initprior=0.1, ejectprior=0.05, nfitted=[1, 3], coupling=false, fitcoupling=false)

Construct prior means, prior CVs, fitted-parameter indices, fixed-effects tuple, hierarchical spec, Kolmogorov
`method` (`:auto` or `(:auto, true)`), and proposal CV for **trace-oriented GRSM** single-unit models (common for live-cell
traces and single-gene batches). For **non-hierarchical, non-coupling** cases, `priormean` and `priorcv`
match the same `prior_ratemean_trace` / `priorcv_trace_grsm` construction used automatically by
`fit(...)` when `priormean` is empty (see `set_priormean`). For hierarchical or fixed-rates recipes,
this helper still fills `fittedparam`, `fixedeffects`, and hyperparameter blocks.

**Prefer** calling `fit` with empty `priormean` for standard trace fits so defaults stay in one place.

# Returns
`(priormean, priorcv, fittedparam, fixedeffects, hierarchical, method, propcv)` where `hierarchical` is
`tuple()` or a 3-tuple compatible with the `fit` keyword `hierarchical`.

# Notes
- `ejectprior` is reserved for compatibility with older scripts; the current prior vector uses the
  fixed decay constant `0.03165055618995184` in the same position as generic `prior_ratemean` trace priors.
- Does not set `samplesteps`; choose `samplesteps` in your run spec (e.g. `1_000_000` non-hierarchical,
  `100_000` hierarchical) to match your cluster budget.
"""
function trace_prior_variables(transitions, R::Int, S::Int, insertstep, hierarchical::Bool, fixed::Bool, noisepriors, elongationtime, propcv, initprior=0.1, ejectprior=0.05, nfitted=[1, 3], coupling=false, fitcoupling=false)
    n = num_rates(transitions, R, S, insertstep)
    if hierarchical
        method = (:auto, true)
        propcv == 0.0 && (propcv = 0.001)
    else
        method = :auto
        propcv == 0.0 && (propcv = 0.005)
    end
    if fixed
        if hierarchical
            fitted = [collect(1:length(transitions) + 2); collect(length(transitions) + R + 1:n - 1 - max(0, S - 1))]
        else
            fitted = [collect(1:length(transitions) + 2); collect(length(transitions) + R + 1:n - 1 - max(0, S - 1)); n .+ nfitted]
        end
        f = R > 2 ? (collect(length(transitions) + 2:length(transitions) + R),) : tuple()
    else
        if hierarchical
            fitted = collect(1:n - 1 - max(0, S - 1))
        else
            fitted = [collect(1:n - 1 - max(0, S - 1)); n .+ nfitted]
        end
        f = tuple()
    end
    if fitcoupling
        fitted = vcat(fitted, [n + 5])
    end
    priormean = prior_ratemean_trace(transitions, R, S, insertstep, 0.03165055618995184, noisepriors, elongationtime, initprior)
    priorcv = priorcv_trace_grsm(transitions, R, S, insertstep, noisepriors)
    if coupling
        priormean = vcat(priormean, [0.0])
        priorcv = vcat(priorcv, [2.0])
    end
    if hierarchical
        hypercv = [fill(1.0, length(transitions)); 1.0; fill(0.25, R - 1); 1.0; fill(1.0, max(0, S - insertstep + 1)); 1.0; fill(0.25, 4)]
        coupling && (hypercv = vcat(hypercv, [1.0]))
        priormean = [priormean; hypercv]
        priorcv = [priorcv; fill(2.0, length(priorcv))]
        h = (2, n .+ nfitted, tuple())
    else
        h = tuple()
    end
    return priormean, priorcv, fitted, f, h, method, propcv
end

"""
    prior_ratemean(transitions, R::Tuple, S::Tuple, insertstep::Tuple, decayrate, noisepriors::Union{Vector,Tuple}, elongationtime::Union{Vector,Tuple}, coupling, initprior=[0.1, 0.1])

Generate default prior means for coupled models.

# Arguments
- `transitions`: Model transitions for each unit
- `R::Tuple`: Number of RNA steps for each unit
- `S::Tuple`: Number of splice states for each unit
- `insertstep::Tuple`: Insertion steps for each unit
- `decayrate`: Decay rates for each unit
- `noisepriors::Union{Vector,Tuple}`: Noise priors for each unit
- `elongationtime::Union{Vector,Tuple}`: RNA elongation times for each unit
- `coupling`: Coupling structure
- `initprior`: Initial prior values for each unit (default: [0.1, 0.1])

# Returns
- `Vector{Float64}`: Prior means for all parameters including coupling

# Notes
- Processes each unit in coupled model separately
- Appends coupling parameter prior means using coupling sign modes:
  * `:free`     ⇒ 0.0
  * `:activate` ⇒ +0.5
  * `:inhibit`  ⇒ -0.5
- Used for coupled model initialization
"""
function prior_ratemean(transitions, R::Tuple, S::Tuple, insertstep::Tuple, decayrate, noisepriors::Union{Vector,Tuple}, elongationtime::Union{Vector,Tuple}, coupling, initprior=[0.1, 0.1])
    length(initprior) < length(R) && (initprior = vcat(initprior, fill(0.1, length(R) - length(initprior))))
    rm = Float64[]
    for i in eachindex(R)
        append!(rm, prior_ratemean(transitions[i], R[i], S[i], insertstep[i], decayrate, noisepriors[i], elongationtime[i], initprior[i]))
    end
    ranges = coupling_ranges(coupling)
    coupling_means = Float64[
        mode === :activate ? 0.5 :
        mode === :inhibit  ? -0.5 :
        0.0
        for mode in ranges
    ]
    [rm; coupling_means]
end

"""
    set_priormean(priormean, transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, hierarchical, coupling, grid, datatype=""; ctx=nothing, priorcv=nothing)

Set default prior means (and optionally prior CVs) when the user left them at defaults.

# Arguments
- `priormean`: Prior means (if empty, filled via [`prior_context`](@ref) and [`set_priormean_empty`](@ref))
- `transitions, R, S, insertstep`, `decayrate`, `noisepriors`, `elongationtime`, `hierarchical`, `coupling`, `grid`, `datatype`: Same role as in [`make_structures`](@ref).
- `ctx`: Optional [`AbstractPriorContext`](@ref); when `nothing`, `prior_context(datatype, coupling, R, grid, hierarchical, transitions)` is used.
- `priorcv`: When `nothing` (default), only prior means are considered and the return value is just `priormean`.
  When passed (e.g. scalar default from `make_structures`), returns `(priormean, priorcv)`; if `priormean` was
  empty and `priorcv` is still a scalar and the context is [`PriorContextTraceSingleUnit`](@ref), `priorcv`
  is replaced by [`priorcv_trace_grsm`](@ref) to match the filled `priormean`.

# Returns
- If `priorcv === nothing`: `Vector{Float64}` prior means only.
- Otherwise: `(priormean, priorcv)` with the same conventions as above.

# Notes
- All branching on empty `priormean`, model/data context, and trace structured CV lives here, not in callers.
"""
function set_priormean(priormean, transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, hierarchical, coupling, grid, datatype::String=""; ctx=nothing, priorcv=nothing)
    adjust_priorcv = priorcv !== nothing
    priormean_was_empty = isempty(priormean)
    ctx = ctx === nothing ? prior_context(datatype, coupling, R, grid, hierarchical, transitions) : ctx
    if !priormean_was_empty
        priormean = synchronize_decay_prior_placeholders(priormean, decayrate, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
        return adjust_priorcv ? (priormean, priorcv) : priormean
    end
    priormean = set_priormean_empty(ctx, transitions, R, S, insertstep, decayrate, noisepriors, elongationtime, coupling, grid)
    if !isnothing(grid)
        priormean = prior_ratemean_grid(priormean)
    end
    if !isempty(hierarchical)
        priormean = prior_ratemean_hierarchical(priormean, prior_hypercv(transitions, R, S, insertstep, noisepriors, coupling, grid), hierarchical[1])
    end
    priormean = synchronize_decay_prior_placeholders(priormean, decayrate, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    if adjust_priorcv && !(priorcv isa AbstractVector) && ctx isa PriorContextTraceSingleUnit
        priorcv = priorcv_trace_grsm(transitions, R, S, insertstep, noisepriors)
    end
    return adjust_priorcv ? (priormean, priorcv) : priormean
end

"""
    prior_distribution(rprior, priorcv, ratetransforms, fittedparam)

Create prior distribution for fitted parameters.

# Arguments
- `rprior`: Prior means
- `priorcv`: Prior coefficient of variation
- `ratetransforms`: Rate transformations
- `fittedparam`: Indices of fitted parameters

# Returns
- Prior distribution array

# Notes
- Creates prior distributions for fitted parameters only
- Handles scalar and vector priorcv values
- Validates that priorcv length matches rprior length
- Delegates to prior_distribution_array for actual distribution creation
"""
function prior_distribution(rprior, priorcv, ratetransforms, fittedparam)
    if priorcv isa Number
        priorcv = fill(priorcv, length(rprior))
    end
    if length(priorcv) == length(rprior)
        return prior_distribution_array(rprior, priorcv, ratetransforms, fittedparam)
    else
        throw(ArgumentError("priorcv not the same length as prior mean"))
    end
end



# function prior_distribution_coupling(rm, transitions, R::Tuple, S::Tuple, insertstep::Tuple, fittedparam::Vector, priorcv, noisepriors, couplingindices, factor, ratetransforms)
#     if isempty(rm)
#         throw(ArgumentError("No prior mean"))
#         # rm = prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors)
#     end
#     if priorcv isa Number
#         rcv = fill(priorcv, length(rm))
#         s = 0
#         for i in eachindex(R)
#             lnp = isempty(noisepriors) ? 0 : length(noisepriors[i])
#             n = num_rates(transitions[i], R[i], S[i], insertstep[i])
#             rcv[s+n] = 0.1
#             rcv[couplingindices] ./= factor
#             s += n + lnp
#         end
#     else
#         rcv = priorcv
#     end
#     if length(rcv) == length(rm)
#         # return distribution_array(apply_transform(rm[fittedparam], ratetransforms.f[fittedparam]), prior_sigma(rm[fittedparam], rcv[fittedparam], ratetransforms.f_cv[fittedparam]), Normal)
#         return prior_distribution_array(rm, rcv, ratetransforms, fittedparam)
#     else
#         throw(ArgumentError("priorcv not the same length as prior mean"))
#     end
# end

# """
#     prior_distribution(rm, transitions, R::Int, S::Int, insertstep, fittedparam::Vector, priorcv, noisepriors, factor=10)
#     prior_distribution(rm, transitions, R::Tuple, S::Tuple, insertstep::Tuple, fittedparam::Vector, priorcv, noisepriors, factor=10)


# """
# function prior_distribution(rm, transitions, R::Int, S::Int, insertstep, fittedparam::Vector, priorcv, noisepriors, factor, ratetransforms)
#     if isempty(rm)
#         throw(ArgumentError("No prior mean"))
#         # rm = prior_ratemean(transitions, R, S, insertstep, decayrate, noisepriors)
#     end
#     if priorcv isa Number
#         n = num_rates(transitions, R, S, insertstep)
#         rcv = fill(priorcv, length(rm))
#         rcv[n] = 0.1
#         rcv[n+1:n+length(noisepriors)] /= factor
#     else
#         rcv = priorcv
#     end
#     if length(rcv) == length(rm)
#         # return distribution_array(apply_transform(rm[fittedparam], ratetransforms.f[fittedparam]), prior_sigma(rm[fittedparam], rcv[fittedparam], ratetransforms.f_cv[fittedparam]), Normal)
#         return prior_distribution_array(rm, rcv, ratetransforms, fittedparam)
#     else
#         throw(ArgumentError("priorcv not the same length as prior mean"))
#     end
# end

# # prior_distribution(rm, transitions, R::Tuple, S::Tuple, insertstep::Tuple, fittedparam::Vector, priorcv, noisepriors, couplingindices, factor=10) = prior_distribution_coupling(rm, transitions, R, S, insertstep, fittedparam, priorcv, noisepriors, couplingindices, factor)

# function prior_distribution(rm, transitions, R, S, insertstep, fittedparam::Vector, priorcv, noisepriors, couplingindices, factor, ratetransforms)
#     if isnothing(couplingindices)
#         prior_distribution(rm, transitions, R, S, insertstep, fittedparam, priorcv, noisepriors, factor, ratetransforms)
#     else
#         prior_distribution_coupling(rm, transitions, R, S, insertstep, fittedparam, priorcv, noisepriors, couplingindices, factor, ratetransforms)
#     end
# end

"""
    prior_sigma(r, cv, sigmatransforms)

Calculate prior standard deviations using transformation functions.

# Arguments
- `r`: Parameter values
- `cv`: Coefficient of variation values
- `sigmatransforms`: Sigma transformation functions

# Returns
- `Vector{Float64}`: Prior standard deviations

# Notes
- Applies sigma transformation functions to calculate standard deviations
- Handles both normal and log-normal parameter transformations
- Used for prior distribution setup in MCMC sampling
"""
function prior_sigma(r, cv, sigmatransforms)
    sigma = Vector{Float64}(undef, length(sigmatransforms))
    for i in eachindex(sigmatransforms)
        f = sigmatransforms[i]
        if f === sigmanormal
            sigma[i] = f(r[i], cv[i])
        else
            sigma[i] = f(cv[i])
        end
    end
    return sigma
end

"""
    prior_distribution_array(rm, rcv, ratetransforms, fittedparam)

Create prior distribution array for fitted parameters.

# Arguments
- `rm`: Prior means
- `rcv`: Prior coefficient of variation values
- `ratetransforms`: Rate transformations
- `fittedparam`: Indices of fitted parameters

# Returns
- Prior distribution array

# Notes
- Applies transformations to prior means and calculates standard deviations
- Creates distribution array for fitted parameters only
- Delegates to prior_distribution_array with transformed parameters
"""
function prior_distribution_array(rm, rcv, ratetransforms, fittedparam)
    means = apply_transform(rm[fittedparam], ratetransforms.f[fittedparam])
    sigmas = prior_sigma(rm[fittedparam], rcv[fittedparam], ratetransforms.f_cv[fittedparam])
    transforms = ratetransforms.f[fittedparam]
    prior_distribution_array(means, sigmas, transforms)
end

"""
    prior_distribution_array(position::Vector, scale::Vector, transforms::Vector{Function}, k=10)

Create array of prior distributions for parameters.

# Arguments
- `position::Vector`: Transformed parameter means
- `scale::Vector`: Parameter standard deviations
- `transforms::Vector{Function}`: Transformation functions
- `k`: Truncation factor for log-normal distributions (default: 10)

# Returns
- `Vector`: Array of prior distributions

# Notes
- Creates appropriate distribution type based on transformation function
- Uses truncated normal for log and log_shift1 transformations
- Uses normal distribution for identity transformations
- Used for MCMC prior setup
"""
function prior_distribution_array(position::Vector, scale::Vector, transforms::Vector{Function}, k=10)
    d = []
    for i in eachindex(transforms)
        if transforms[i] == log || transforms[i] == log_shift1
            push!(d, truncated_normal(position[i], scale[i], k))
        else
            push!(d, Normal(position[i], scale[i]))
        end
    end
    return d
end

# function set_rinit(infolder, label, gene, priormean, transitions,G, R, S, insertstep, nalleles, ratetype, hierarchical)

"""
    set_rinit(r, priormean, minval=1e-10, maxval=1e10)

Set initial rate parameters to prior if empty or invalid.

# Arguments
- `r`: Initial rate parameters
- `priormean`: Prior means
- `minval`: Minimum valid value (default: 1e-10)
- `maxval`: Maximum valid value (default: 1e10)

# Returns
- `Vector{Float64}`: Valid initial rate parameters

# Notes
- Uses prior means if r is empty
- Checks for NaN and Inf values
- Prints warning messages for invalid parameters
- Used for model initialization
"""
function set_rinit(r, priormean, minval=1e-10, maxval=1e10)
    if isempty(r)
        println("No rate file, set rate to prior")
        r = priormean
    elseif any(isnan.(r)) || any(isinf.(r))
        println("r out of bounds: ", r)
        r = priormean
    end
    println("initial: ", r)
    Vector{Float64}(r)
end

function _decay_indices(transitions, R::Int, S, insertstep, noisepriors)
    [num_rates(transitions, R, S, insertstep)]
end

function _decay_indices(transitions, R::Tuple, S::Tuple, insertstep::Tuple, noisepriors)
    inds = Int[]
    offset = 0
    for i in eachindex(R)
        nr = num_rates(transitions[i], R[i], S[i], insertstep[i])
        push!(inds, offset + nr)
        offset += num_all_parameters(transitions[i], R[i], S[i], insertstep[i], noisepriors[i])
    end
    inds
end

_decay_values(decayrate::Tuple) = collect(Float64.(decayrate))
_decay_values(decayrate) = [Float64(decayrate)]

function _base_parameter_count(transitions, R, S, insertstep, noisepriors, coupling, grid)
    num_all_parameters(transitions, R, S, insertstep, noisepriors, coupling, grid)
end

function _synchronize_fixed_decay_block!(r::Vector{Float64}, offset::Int, decay_indices::Vector{Int}, decay_values::Vector{Float64}, fittedparam)
    for (i, idx) in enumerate(decay_indices)
        global_idx = offset + idx
        global_idx in fittedparam && continue
        global_idx <= length(r) || continue
        r[global_idx] = decay_values[min(i, length(decay_values))]
    end
    return r
end

function _replace_decay_prior_placeholders_block!(r::Vector{Float64}, offset::Int, decay_indices::Vector{Int}, decay_values::Vector{Float64})
    for (i, idx) in enumerate(decay_indices)
        global_idx = offset + idx
        global_idx <= length(r) || continue
        if r[global_idx] < 0
            r[global_idx] = decay_values[min(i, length(decay_values))]
        end
    end
    return r
end

"""
    synchronize_decay_prior_placeholders(priormean, decayrate, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)

Replace negative decay sentinels in a prior-mean vector with the resolved decay
rate. `set_decayrate` has already converted `decayrate=-1` to the gene-specific
halflife value, or to `1.0` when no halflife is available.
"""
function synchronize_decay_prior_placeholders(priormean, decayrate, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    isempty(priormean) && return priormean
    r = Vector{Float64}(priormean)
    decay_indices = _decay_indices(transitions, R, S, insertstep, noisepriors)
    decay_values = _decay_values(decayrate)
    if isempty(hierarchical)
        return _replace_decay_prior_placeholders_block!(r, 0, decay_indices, decay_values)
    end
    nbase = _base_parameter_count(transitions, R, S, insertstep, noisepriors, coupling, grid)
    nbase <= 0 && return r
    nblocks = fld(length(r), nbase)
    for b in 0:nblocks-1
        _replace_decay_prior_placeholders_block!(r, b * nbase, decay_indices, decay_values)
    end
    return r
end

"""
    synchronize_fixed_decay_rates(r, decayrate, fittedparam, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)

Ensure the complete model-rate vector carries resolved fixed decay rates.

`priormean` may be user-supplied and may contain placeholders such as `-1.0` in
fixed structural slots. Those placeholders must not become `model.rates`, because
`rates_*.txt` files are complete model-rate files and are reused for continuation
and downstream analysis. This function keeps fitted decay entries untouched, but
for non-fitted decay entries it writes the resolved `decayrate` into each base
rate block before `load_model` constructs the model.
"""
function synchronize_fixed_decay_rates(r, decayrate, fittedparam, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    isempty(r) && return r
    r = Vector{Float64}(r)
    decay_indices = _decay_indices(transitions, R, S, insertstep, noisepriors)
    decay_values = _decay_values(decayrate)
    if isempty(hierarchical)
        return _synchronize_fixed_decay_block!(r, 0, decay_indices, decay_values, fittedparam)
    end
    nbase = _base_parameter_count(transitions, R, S, insertstep, noisepriors, coupling, grid)
    nbase <= 0 && return r
    nblocks = fld(length(r), nbase)
    for b in 0:nblocks-1
        _synchronize_fixed_decay_block!(r, b * nbase, decay_indices, decay_values, fittedparam)
    end
    return r
end

function assert_fixed_decay_rates_resolved(r, fittedparam, transitions, R, S, insertstep, noisepriors, coupling, grid, hierarchical)
    isempty(r) && return nothing
    decay_indices = _decay_indices(transitions, R, S, insertstep, noisepriors)
    nbase = isempty(hierarchical) ? length(r) : _base_parameter_count(transitions, R, S, insertstep, noisepriors, coupling, grid)
    nbase <= 0 && return nothing
    nblocks = isempty(hierarchical) ? 1 : fld(length(r), nbase)
    for b in 0:nblocks-1
        offset = b * nbase
        for idx in decay_indices
            global_idx = offset + idx
            global_idx <= length(r) || continue
            global_idx in fittedparam && continue
            if r[global_idx] < 0
                throw(ArgumentError(
                    "fixed decay rate at complete-rate index $global_idx is unresolved ($(r[global_idx])). " *
                    "Use decayrate=-1 only as an input sentinel; after halflife lookup it must be replaced by " *
                    "the gene-specific decay rate or by the fallback value 1.0 before fitting."
                ))
            end
        end
    end
    return nothing
end

"""
    set_rinit(r, priormean, transitions, R, S, insertstep, noisepriors, nindividuals, coupling=tuple(), grid=nothing; nhypersets=1, ...)

Set initial parameters for hierarchical models.

# Arguments
- `r`: Initial parameters
- `priormean`: Prior means
- `transitions, R, S, insertstep`: Model structure parameters
- `noisepriors`: Noise priors
- `nindividuals`: Number of individuals (trace trials)
- `coupling`: Coupling structure (default: empty tuple)
- `grid`: Grid parameter (default: nothing)
- `nhypersets`: Number of hyperparameter blocks at the start of `r` (must match `hierarchical[1]` in `load_model`; default `1`)
- `minval`: Minimum valid value (default: 1e-7)
- `maxval`: Maximum valid value (default: 300.0)

# Returns
- `Vector{Float64}`: Valid initial parameters for hierarchical model

# Notes
- Builds `r` with `(nhypersets + nindividuals)` blocks of `n_all_params` each, matching `make_hierarchical`.
- If `length(priormean) ≥ nhypersets * n_all_params`, hyper blocks are taken from successive slices of `priormean`; otherwise each hyper block is filled from the first block of `priormean` / loaded rates.
- Used for hierarchical model initialization
"""
function set_rinit(r, priormean, transitions, R, S, insertstep, noisepriors, nindividuals, coupling=tuple(), grid=nothing; nhypersets::Int=1, minval=1e-7, maxval=300.0)
    c = ncoupling(coupling)
    g = isnothing(grid) ? 0 : 1
    n_all_params = num_all_parameters(transitions, R, S, insertstep, noisepriors) + c + g
    # Stacked layout matches `make_hierarchical`: nhypersets full blocks + one block per individual
    total_expected = (nhypersets + nindividuals) * n_all_params
    if isempty(r) || any(isnan.(r)) || any(isinf.(r)) || length(r) < total_expected
        isempty(r) && println("No rate file, set rate to prior")
        any(isnan.(r)) && println("r contains NaN, set rate to prior")
        any(isinf.(r)) && println("r contains Inf, set rate to prior")
        length(r) < total_expected && !isempty(r) && println("Rate file too short ($(length(r)) < $total_expected), expanding from prior")
        # Seed individual inits from loaded rates when available, else fall back to priormean
        seed = Vector{Float64}(
            (length(r) >= n_all_params && !any(isnan.(Float64.(r[1:n_all_params])))) ?
            r[1:n_all_params] : priormean[1:n_all_params]
        )
        # Validate coupling parameters match their specified sign mode
        if c > 0
            modes = coupling_ranges(coupling)
            coupling_start = n_all_params - g - c + 1
            for k in 1:c
                idx = coupling_start + k - 1
                mode = k <= length(modes) ? modes[k] : :free
                γ = seed[idx]
                # Check if initial coupling parameter sign matches the specified mode
                if mode === :activate && γ <= 0.0
                    throw(ArgumentError("Coupling parameter $k (value $γ) is invalid for mode $mode; must be > 0"))
                elseif mode === :inhibit && (γ >= 0.0 || γ <= -1.0)
                    throw(ArgumentError("Coupling parameter $k (value $γ) is invalid for mode $mode; must be in (-1, 0)"))
                elseif mode === :free && γ <= -1.0
                    throw(ArgumentError("Coupling parameter $k (value $γ) is invalid for mode $mode; must be > -1"))
                end
            end
        end
        r = Vector{Float64}()
        if length(priormean) >= nhypersets * n_all_params
            for b in 1:nhypersets
                lo = (b - 1) * n_all_params + 1
                hi = b * n_all_params
                append!(r, priormean[lo:hi])
            end
        else
            for _ in 1:nhypersets
                append!(r, seed)
            end
        end
        for _ in 1:nindividuals
            append!(r, seed)
        end
    end
    r
end

"""
    num_noiseparams(datatype, noisepriors)

Calculate the number of noise parameters for a given data type.

# Arguments
- `datatype`: Type of data being analyzed
- `noisepriors`: Noise prior specifications

# Returns
- `Int`: Number of noise parameters

# Notes
- Returns 0 for non-trace data types
- Returns length of noisepriors for trace data types
- Used for parameter counting in model setup
"""
function num_noiseparams(datatype, noisepriors)
    if occursin("trace", lowercase(datatype))
        if eltype(noisepriors) <: Number
            return length(noisepriors)
        else
            return length.(noisepriors)
        end
    else
        return 0
    end
end

"""
    default_fitted(datatype::String, transitions, R::Tuple, S::Tuple, insertstep::Tuple, noiseparams::Tuple, coupling, grid)

Generate default fitted parameter indices for coupled models.

# Arguments
- `datatype::String`: Type of data being analyzed
- `transitions`: Model transitions for each unit
- `R::Tuple`: Number of RNA steps for each unit
- `S::Tuple`: Number of splice states for each unit
- `insertstep::Tuple`: Insertion steps for each unit
- `noiseparams::Tuple`: Number of noise parameters for each unit
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector{Int}`: Default fitted parameter indices

# Notes
- Processes each unit in coupled model separately
- Includes coupling parameters if coupling is not empty
- Includes grid parameter if grid is not nothing
- Used for coupled model parameter setup
"""
function default_fitted(datatype::String, transitions, R::Tuple, S::Tuple, insertstep::Tuple, noiseparams::Tuple, coupling, grid)
    fittedparam = Int[]
    totalrates = 0
    for i in eachindex(R)
        fittedparam = vcat(fittedparam, totalrates .+ default_fitted(datatype, transitions[i], R[i], S[i], insertstep[i], noiseparams[i], coupling, grid))
        totalrates += num_rates(transitions[i], R[i], S[i], insertstep[i]) + noiseparams[i]
    end
    [fittedparam; collect(fittedparam[end]+1:fittedparam[end]+ncoupling(coupling))]
end

"""
    default_fitted(datatype::String, transitions, R::Int, S::Int, insertstep::Int, noiseparams, coupling, grid)

Generate default fitted parameter indices for single-unit models.

# Arguments
- `datatype::String`: Type of data being analyzed
- `transitions`: Model transitions
- `R::Int`: Number of RNA steps
- `S::Int`: Number of splice states
- `insertstep::Int`: Insertion step
- `noiseparams`: Number of noise parameters
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector{Int}`: Default fitted parameter indices

# Notes
- Creates indices for all rate parameters except decay rate
- Includes noise parameters for trace data types
- Includes coupling parameters if coupling is not empty
- Includes grid parameter if grid is not nothing
- Used for single-unit model parameter setup
"""
function default_fitted(datatype::String, transitions, R::Int, S::Int, insertstep::Int, noiseparams, coupling, grid)
    n = num_rates(transitions, R, S, insertstep)
    fittedparam = collect(1:n-1)
    if occursin("trace", datatype)
        if isnothing(grid)
            isempty(noiseparams) && throw(ArgumentError("noisepriors cannot be empty for trace data"))
            fittedparam = vcat(fittedparam, collect(n+1:n+noiseparams))
        else
            fittedparam = vcat(fittedparam, collect(n+1:n+noiseparams+1))
        end
    end
    fittedparam
end

"""
    set_fittedparam(fittedparam, datatype, transitions, R, S, insertstep, noisepriors, coupling, grid)

Set fitted parameter indices if empty, using default values.

# Arguments
- `fittedparam`: Fitted parameter indices (if empty, will be generated)
- `datatype`: Type of data being analyzed
- `transitions, R, S, insertstep`: Model structure parameters
- `noisepriors`: Noise priors
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Vector{Int}`: Fitted parameter indices

# Notes
- Generates default fitted parameter indices if fittedparam is empty
- Handles both single-unit and coupled models
- Delegates to appropriate default_fitted function
- Used for model parameter setup
"""
function set_fittedparam(fittedparam, datatype, transitions, R, S, insertstep, noisepriors, coupling, grid)
    if isempty(fittedparam)
        return default_fitted(datatype, transitions, R, S, insertstep, num_noiseparams(datatype, noisepriors), coupling, grid)
    else
        return fittedparam
    end
end


"""
    make_fixed(fixedshared, fixedindividual, nallparams, nindividuals)

Create fixed parameter indices for hierarchical models.

# Arguments
- `fixedshared`: Indices of fixed shared parameters
- `fixedindividual`: Indices of fixed individual parameters
- `nallparams`: Total number of parameters per individual
- `nindividuals`: Number of individuals

# Returns
- `Tuple`: (f, fhyper, fpriors)

# Notes
- Creates comprehensive fixed parameter indexing for hierarchical models
- f: all fixed parameters (shared + hyper + individual)
- fhyper: fixed hyper parameters for each hyperparameter set
- fpriors: fixed parameters that have priors (shared + hyper)
- Used for hierarchical model parameter organization
"""
function make_fixed(fixedshared, fixedindividual, nallparams, nindividuals)
    fixed = Vector{Int}[]
    for f in fixedshared
        push!(fixed, f)
    end
    for h in fixedindividual
        push!(fixed, [h + i * nallparams for i in 0:nindividuals-1])
    end
    tuple(fixed...)
end

"""
    make_fixedfitted(datatype, fixedeffects::String, transitions, R, S, insertstep, noiseparams, coupling, grid)

Create fixed and fitted parameter indices based on fixedeffects string.

# Arguments
- `datatype`: Type of data being analyzed
- `fixedeffects::String`: String specifying which parameters to fix
- `transitions, R, S, insertstep`: Model structure parameters
- `noiseparams`: Number of noise parameters
- `coupling`: Coupling structure
- `grid`: Grid parameter

# Returns
- `Tuple`: (fixedeffects, fittedparam)

# Notes
- Parses fixedeffects string to determine which parameters to fix
- Creates complementary fitted parameter indices
- Handles both single-unit and coupled models
- Used for model parameter setup with fixed effects
"""
function make_fixedfitted(datatype, fixedeffects::String, transitions, R, S, insertstep, noiseparams, coupling, grid)
    fittedparam = default_fitted(datatype, transitions, R, S, insertstep, noiseparams, coupling, grid)
    fixed = split(fixedeffects, "-")
    if length(fixed) > 1
        fixed = parse.(Int, fixed)
        deleteat!(fittedparam, fixed[2:end])
        fixed = tuple(fixed)
    else
        fixed = tuple()
    end
    return fixed, fittedparam
end

"""
lossfn(x,data,model)

Compute loss function

"""
lossfn(x, data, model) = -loglikelihood(x, data, model)[1]

"""
    burstsize(fits, model::AbstractGMmodel)

Calculate burst size from fitted parameters for gene-only models.

# Arguments
- `fits`: Fitted parameters and statistics
- `model::AbstractGMmodel`: Gene-only model

# Returns
- [`BurstMeasures`](@ref): mean, standard deviation, median, MAD, and quantiles
  of burst size across stored posterior samples; returns `0` when `G == 1`.

# Notes
- Calculates burst size as the ratio of the RNA production/ejection rate to
  the gene inactivation rate
- Uses every stored posterior parameter sample, not `fits.parml`
- Used for gene-only model analysis
"""
function burstsize(fits, model::AbstractGMmodel)
    if model.G > 1
        b = Float64[]
        for p in eachcol(fits.param)
            r = get_rates(p, model)
            push!(b, r[2*model.G-1] / r[2*model.G-2])
        end
        return BurstMeasures(mean(b), std(b), median(b), mad(b, normalize=false), quantile(b, [0.025; 0.5; 0.975]))
    else
        return 0
    end
end
"""
    burstsize(fits::Fit, model::AbstractGRSMmodel)

Calculate burst size from fitted parameters for GRS models.

# Arguments
- `fits::Fit`: Fitted parameters and statistics
- `model::AbstractGRSMmodel`: GRS model

# Returns
- [`BurstMeasures`](@ref): posterior burst-size summary; returns `0` when
  `G == 1`.

# Notes
- Calculates burst size using model-specific burstsize function
- Draws an approximately 100-sample subset of the stored posterior for the
  potentially more expensive GRS calculation
- Delegates to burstsize(r, transitions, G, R, S, insertstep, splicetype, ejectnumber)
- Used for GRS model analysis
"""
function burstsize(fits::Fit, model::AbstractGRSMmodel)
    if model.G > 1
        b = Float64[]
        L = size(fits.param, 2)
        rho = 100 / L
        println(rho)
        for p in eachcol(fits.param)
            r = get_rates(p, model)
            if rand() < rho
                push!(b, burstsize(r, model))
            end
        end
        return BurstMeasures(mean(b), std(b), median(b), mad(b), quantile(b, [0.025; 0.5; 0.975]))
    else
        return 0
    end
end

burstsize(r, model::AbstractGRSMmodel, ejectnumber=1) = burstsize(r, model.Gtransitions, model.G, model.R, model.S, model.insertstep, model.splicetype, ejectnumber)

"""
    burstsize(r, transitions, G, R, S, insertstep, splicetype="", ejectnumber=1)

Calculate burst size from rate parameters for GRS models.

Burst size = mean emission rate (while in state G) / k_off (rate of leaving state G)

# Arguments
- `r`: Rate parameters
- `transitions`: Model transitions
- `G, R, S, insertstep`: Model structure parameters
- `splicetype`: Splicing type (default: "")
- `ejectnumber`: Number of mRNAs per burst (default: 1)

# Returns
- `Float64`: Mean burst size (mean number of mRNA produced per burst)

# Notes
- For classic telegraph models (GM, R=0), burst size = eject_rate / off_rate
- For GRSM models (R>0), this function:
  1. Computes k_off: sum of all transition rates from gene state G to other gene states
  2. Computes steady-state distribution over R states while in gene state G
  3. Computes mean emission rate = sum(P(R config) * emission_rate(R config))
  4. Returns mean emission rate / k_off

The lifetime of state G is exponential with rate k_off, so the mean number of mRNA
produced during a burst is the mean emission rate divided by k_off.
"""
function burstsize(r, transitions, G, R, S, insertstep, splicetype="", ejectnumber=1)
    ntransitions = num_rates(transitions, R, S, insertstep)
    
    # Step 1: Compute k_off (rate of leaving gene state G)
    # Find all transitions that start from gene state G
    k_off = 0.0
    nG_transitions = length(transitions)
    for (i, trans) in enumerate(transitions)
        if trans[1] == G  # Transition starts from state G
            k_off += r[i]
        end
    end
    
    if k_off == 0.0
        # If state G never transitions away, burst size is infinite
        return Inf
    end
    
    # Step 2: Compute mean emission rate while in state G
    # For R=0: emission rate is just the ejection/initiation rate
    if R == 0
        # For R=0, ejection rate is at index ntransitions (before decay)
        # Rate order: G transitions, then ejection, then decay
        emission_rate = r[ntransitions] * ejectnumber
        return emission_rate / k_off
    end
    
    # For R>0: Need to compute steady-state distribution over R states while in gene state G
    # Set up reduced master equation: only R state transitions, no gene state transitions, no mRNA
    # State space: only R configurations with gene state = G
    nR_configs = 2^R  # Number of R configurations
    nT = G * 2^R
    
    # Identify R configurations that correspond to gene state G
    # For gene state G: config indices are G, 2*G, 3*G, ..., nR_configs*G
    # But we need to map these to a reduced state space (just R configs)
    R_configs_in_G = Int[]
    for z in 1:nR_configs
        config_idx = state_index(G, G, z)  # Gene state G, R config z
        push!(R_configs_in_G, config_idx)
    end
    
    # Build reduced transition matrix for R states only (within gene state G)
    # This includes: R step transitions, S transitions, and ejection
    # Need to extract relevant elements from the full TComponents
    tcomponents = TComponents(transitions, G, R, S, insertstep, splicetype)
    T_full = make_mat_T(tcomponents, r)
    
    # Extract submatrix for R states in gene state G
    # Only include transitions within gene state G (R state transitions)
    # Exclude transitions from gene state G to other gene states
    nR = length(R_configs_in_G)
    T_reduced = zeros(nR, nR)
    for i in 1:nR
        for j in 1:nR
            if i != j
                # Off-diagonal: transitions between R configs within gene state G
                T_reduced[i, j] = T_full[R_configs_in_G[i], R_configs_in_G[j]]
            end
        end
        # Diagonal: negative sum of all outgoing transitions within gene state G only
        # (excludes transitions to other gene states, which we don't want in reduced matrix)
        T_reduced[i, i] = -sum(T_reduced[i, :])
    end
    
    # Compute steady-state distribution over R states
    T_reduced_sparse = sparse(T_reduced)
    pss_R = normalized_nullspace(T_reduced_sparse)
    
    # Step 3: Compute mean emission rate
    # Emission occurs from R states where the final R step is occupied
    # For each R config z, check if final R step is occupied and get emission rate
    mean_emission_rate = 0.0
    nG_rates = length(transitions)
    # Rate order: G transitions (1 to nG_rates), initiation (nG_rates+1), 
    # R transitions (nG_rates+2 to nG_rates+1+R), S transitions, ejection (ntransitions), decay (ntransitions+1)
    # Ejection rate is at index ntransitions (before decay)
    eject_rate_idx = ntransitions
    eject_rate = r[eject_rate_idx] * ejectnumber
    
    for (i, config_idx) in enumerate(R_configs_in_G)
        # Extract R config z from config_idx
        z = div(config_idx - 1, G) + 1
        
        # Check if final R step is occupied in config z
        # R config z is represented as binary: digits(z-1, base=2, pad=R)
        R_binary = digits(z - 1, base=2, pad=R)
        if R > 0 && R_binary[R] == 1  # Final R step is occupied
            mean_emission_rate += pss_R[i] * eject_rate
        end
    end
    
    # Step 4: Burst size = mean emission rate / k_off
    mean_emission_rate / k_off
end

"""
    check_genename(gene::String, p1)

Check if gene name matches expected pattern.

# Arguments
- `gene::String`: Gene name to check
- `p1`: Expected pattern or reference

# Returns
- `String`: Validated gene name

# Notes
- Validates gene name against expected pattern
- Returns gene name if valid, otherwise returns default
- Used for gene name validation in data processing
"""
function check_genename(gene::String, p1)
    if occursin(p1, gene)
        if p1 == "["
            gene = replace(gene, "[" => "(")
            gene = replace(gene, "]" => ")")
        elseif p1 == "("
            gene = replace(gene, "(" => "]")
            gene = replace(gene, ")" => "]")
        end
    end
    return gene
end

"""
    check_genename(gene::Vector, p1)

Check if gene names in vector match expected pattern.

# Arguments
- `gene::Vector`: Vector of gene names to check
- `p1`: Expected pattern or reference

# Returns
- `Vector{String}`: Validated gene names

# Notes
- Validates each gene name in vector against expected pattern
- Returns vector of validated gene names
- Used for gene name validation in coupled model data processing
"""
function check_genename(gene::Vector, p1)
    for i in eachindex(gene)
        gene[i] = check_genename(gene[i], p1)
    end
    return gene
end

"""
    print_ll(param, data, model, message)

compute and print initial loglikelihood
"""
function print_ll(param, data, model, message)
    ll, _ = loglikelihood(param, data, model)
    println(message, ll)
end
function print_ll(data, model, message="initial ll: ")
    println("number of rates: ", length(model.rates))
    ll, _ = loglikelihood(get_param(model), data, model)
    println(message, ll)
end

"""
    printinfo(gene, G, R, S, insertstep, …)

Print gene / data / folder lines. With an [`Options`](@ref) argument, [`print_inference_options_info`](@ref) is called for MH vs NUTS vs ADVI details.
"""
# function printinfo(gene, G, datacond, datapath, resultfolder, maxtime)
#     println("Gene: ", gene, " G: ", G, " Treatment:  ", datacond)
#     println("data: ", datapath)
#     println("results folder: ", resultfolder)
#     println("maxtime: ", maxtime)
# end

function _println_runtime_versions()
    sg = try
        Base.pkgversion(StochasticGene)
    catch
        nothing
    end
    if sg === nothing
        println("StochasticGene: (version unknown), Julia: ", VERSION)
    else
        println("StochasticGene: v", sg, ", Julia: ", VERSION)
    end
    return nothing
end

function printinfo(gene, G::Int, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv)
    _println_runtime_versions()
    if R == 0
        println("Gene: ", gene, " G: ", G, " Treatment:  ", datacond, ", nalleles: ", nalleles)
    else
        println("Gene: ", gene, ", datacond: ", datacond, ", GRSinsertstep: ", G, R, S, insertstep, ", nalleles: ", nalleles)
    end
    println("data: ", datapath)
    println("results folder: ", resultfolder)
    println("maxtime: ", maxtime, ", propcv: ", propcv)
end

function printinfo(gene, G::Tuple, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv)
    _println_runtime_versions()
    println("Gene: ", gene)
    for i in eachindex(G)
        cond = i <= length(datacond) ? datacond[i] : "(hidden)"
        println("datacond: ", cond, ", GRSinsertstep: ", G[i], R[i], S[i], insertstep[i], ", nalleles: ", nalleles)
    end
    println("data: ", datapath)
    println("results folder: ", resultfolder)
    println("maxtime: ", maxtime, ", propcv: ", propcv)
end

"""
    printinfo(gene, G, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv, options)

Same as [`printinfo`](@ref) without `options`, then prints sampler-specific lines via [`print_inference_options_info`](@ref).
"""
function printinfo(gene, G::Int, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv, options::Options)
    printinfo(gene, G, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv)
    print_inference_options_info(options)
    return nothing
end

function printinfo(gene, G::Tuple, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv, options::Options)
    printinfo(gene, G, R, S, insertstep, datacond, datapath, resultfolder, maxtime, nalleles, propcv)
    print_inference_options_info(options)
    return nothing
end

"""
    print_inference_options_info(options)

Print one block of inference-specific settings (MCMC vs NUTS vs ADVI) after the generic [`printinfo`](@ref) lines.
"""
function print_inference_options_info(options::MHOptions)
    println("inference: Metropolis–Hastings (MH)")
    println("  samplesteps: ", options.samplesteps, ", warmupsteps: ", options.warmupsteps, ", sample_stride: ", options.sample_stride, ", wall maxtime (s): ", options.maxtime, ", temperature: ", options.temp)
    println("  init_jitter: ", options.init_jitter, ", init_jitter_individual: ", options.init_jitter_individual, ", init_jitter_noise: ", options.init_jitter_noise)
    println("  proposal_cv_rates: ", options.proposal_cv_rates, ", proposal_cv_noise: ", options.proposal_cv_noise)
    println("  merge_max_memory: ", round(options.merge_max_memory / 1024^3; digits=2), " GiB")
    if options.likelihood_executor === :batched
        println("  hmm_batchsize: ", options.hmm_batchsize, ", tune_hmm_batchsize: ", options.tune_hmm_batchsize,
            ", hmm_batch_tuning_seconds: ", options.hmm_batch_tuning_seconds)
    end
    println("  device: ", options.device, ", parallel: ", options.parallel, ", likelihood_executor: ", options.likelihood_executor,
        ", gradient_checkpoint_length: ", options.gradient_checkpoint_length === nothing ? "default" : options.gradient_checkpoint_length)
    return nothing
end

function print_inference_options_info(options::NUTSOptions)
    println("inference: NUTS (AdvancedHMC)")
    println("  n_samples: ", options.n_samples, ", n_adapts: ", options.n_adapts, ", δ: ", options.δ, ", gradient: ", options.gradient,
        ", fd_ε: ", options.fd_ε)
    println("  verbose: ", options.verbose, ", progress: ", options.progress, " (ProgressMeter bar when true and nchains==1)")
    println("  max_depth: ", options.max_depth === nothing ? "default" : options.max_depth)
    println("  device: ", options.device, ", parallel: ", options.parallel, ", likelihood_executor: ", options.likelihood_executor,
        ", gradient_checkpoint_length: ", options.gradient_checkpoint_length === nothing ? "default" : options.gradient_checkpoint_length)
    return nothing
end

function print_inference_options_info(options::ADVIOptions)
    println("inference: mean-field ADVI (Optim LBFGS)")
    println("  maxiter: ", options.maxiter, ", n_mc: ", options.n_mc, ", σ_floor: ", options.σ_floor, ", gradient: ", options.gradient,
        ", time_limit: ", options.time_limit === nothing ? "none" : options.time_limit)
    println("  verbose: ", options.verbose, ", zygote_trace: ", options.zygote_trace, ", device: ", options.device, ", parallel: ", options.parallel,
        ", likelihood_executor: ", options.likelihood_executor,
        ", gradient_checkpoint_length: ", options.gradient_checkpoint_length === nothing ? "default" : options.gradient_checkpoint_length)
    return nothing
end



"""
    finalize(data,model,fits,stats,measures,temp,resultfolder,optimized,burst,writesamples)

Write out run results and print final loglikelihood and deviance. When invoked from the top-level `fit(; key=..., ...)`, writes info_<stem>.toml for reproducibility (run_spec/name_override are taken from internal refs).
"""
function _has_trace_observations(data)
    data isa AbstractTraceData && return true
    data isa CombinedData || return false
    any(getfield(data.legs, modality) isa AbstractTraceData for modality in combined_modalities(data))
end

function _diagnostic_label_class(label::AbstractString)
    occursin("noiseparam", label) && return :noise_parameters
    occursin("Coupling", label) && return :coupling_parameters
    occursin("GridProb", label) && return :grid_parameters
    occursin("Decay", label) && return :decay_parameters
    return :transition_rates
end

function diagnostic_groups(data, model)
    if !_has_trace_observations(data) || !(model isa AbstractGRSMmodel)
        return [(:all_parameters, collect(eachindex(model.fittedparam)))]
    end
    labels = vec(rlabels(model))
    if isempty(model.fittedparam) || maximum(model.fittedparam) > length(labels)
        return [(:all_parameters, collect(eachindex(model.fittedparam)))]
    end
    fitted_labels = labels[model.fittedparam]
    order = (:transition_rates, :noise_parameters, :coupling_parameters, :grid_parameters, :decay_parameters)
    grouped = Pair{Symbol, Vector{Int}}[]
    for group in order
        idx = findall(label -> _diagnostic_label_class(label) == group, fitted_labels)
        isempty(idx) || push!(grouped, group => idx)
    end
    isempty(grouped) ? [(:all_parameters, collect(eachindex(model.fittedparam)))] : grouped
end

function _measure_group_summary(measures::Measures, idx::AbstractVector{<:Integer})
    rhat = measures.rhat[idx]
    ess = measures.ess[idx]
    geweke = measures.geweke[idx]
    mcse = measures.mcse[idx]
    (
        nparams=length(idx),
        rhat_max=maximum(rhat),
        ess_min=minimum(ess),
        geweke_max_abs=maximum(abs.(geweke)),
        mcse_max=maximum(mcse),
    )
end

function diagnostic_group_summaries(data, model, measures::Measures)
    groups = diagnostic_groups(data, model)
    [(group=group, indices=idx, _measure_group_summary(measures, idx)...) for (group, idx) in groups if !isempty(idx)]
end

function summary_rhat(measures::Measures, model)
    if model isa AbstractGRSMmodel
        labels = vec(rlabels(model))
        if !isempty(model.fittedparam) &&
                maximum(model.fittedparam) <= length(labels) &&
                length(measures.rhat) == length(model.fittedparam)
            fitted_labels = labels[model.fittedparam]
            transition = findall(label -> _diagnostic_label_class(label) == :transition_rates, fitted_labels)
            isempty(transition) || return maximum(measures.rhat[transition])
        end
    end
    return maximum(measures.rhat)
end

function finalize(data, model, fits, stats, measures, temp, writefolder, optimized, burst, writesamples; inference_info=nothing)
    run_spec = _current_run_spec[]
    name_override = _current_name_override[]
    println("final max ll: ", fits.llml)
    print_ll(transform_rates(vec(stats.medparam), model), data, model, "ll at coordinate-wise median rates: ")
    println("Median fitted rates: ", stats.medparam[:, 1])
    println("ML rates: ", inverse_transform_params(fits.parml, model))
    println("Acceptance: ", fits.accept, "/", fits.total, " (", fits.accept / fits.total * 100, "% )    ")
    if is_histogram_compatible(data)
        println("Deviance: ", deviance(fits, data, model))
    end
    for s in diagnostic_group_summaries(data, model, measures)
        println(
            string(s.group), " diagnostics: ",
            "rhat=", s.rhat_max,
            ", ess=", s.ess_min,
            ", geweke_abs=", s.geweke_max_abs,
            ", mcse=", s.mcse_max,
            " (n=", s.nparams, ")",
        )
    end
    println("waic: ", measures.waic)
    println("aic: ", aic(fits))
    # println("aic_onstates: ", aic_onstates(fits.parml, data, model))
    if optimized != 0
        println("Optimized max ll: ", -Optim.minimum(optimized))
        println("Optimized objective (-ll): ", Optim.minimum(optimized))
        println("Optimized rates: ", exp.(Optim.minimizer(optimized)))
    end
    writeall(writefolder, fits, stats, measures, data, temp, model, optimized=optimized, burst=burst, writesamples=writesamples, name_override=name_override, run_spec=run_spec, inference_info=inference_info)
end

"""
    get_propcv(propcv, results_dir, label, gene, G, R, S, insertstep, nalleles, fittedparam, Gtransitions)

Load or generate proposal coefficient of variation for MCMC sampling.

# Arguments
- `propcv`: Proposal coefficient of variation (if positive, used directly; if negative, loaded from file)
- `results_dir`: Directory containing previous fit results (resolved under `root` / `results` the same way as [`resultfolder`](@ref))
- `label`: Dataset label for locating proposal covariance file
- `gene`: Gene name
- `G, R, S, insertstep`: Model structure parameters
- `nalleles`: Number of alleles
- `fittedparam`: Vector of fitted parameter indices (used for metadata validation)
- `Gtransitions`: Gene transition structure (used for metadata validation)

# Returns
- Proposal coefficient of variation: either a scalar (if positive propcv or load fails) or tuple `(scaled_cov_matrix, abs(propcv))`

# Notes
- If `propcv < 0`, attempts to load covariance matrix from previous fit's proposal-cov.jld2 file
- Validates loaded covariance metadata: fittedparam, G, R, S, insertstep, Gtransitions, nalleles must all match
- If metadata mismatch, falls back to `abs(propcv)` and prints diagnostic message
- Scales covariance by `2.38^2 / n_parameters` for optimal MCMC acceptance rate (~23.4% for high-dimensional)
"""
function get_propcv(propcv, results_dir, label, gene, G, R, S, insertstep, nalleles, fittedparam, Gtransitions; name_override=nothing)
    if propcv isa AbstractVector
        length(propcv) == length(fittedparam) || throw(ArgumentError("Vector propcv length $(length(propcv)) must match fitted parameter count $(length(fittedparam))"))
        all(x -> x > 0.0, propcv) || throw(ArgumentError("Vector propcv entries must all be positive"))
        println("Using vector propcv with ", length(propcv), " entries")
        return Float64.(propcv)
    end
    if propcv < 0.0
        proposal_cov_files = String[]
        # Prefer the key-based covariance written by fit(; key=...) / writeall(name_override=...).
        if name_override !== nothing
            name = string(name_override)
            name = occursin(r"\.(csv|txt)$", name) ? name : filename(name)
            push!(proposal_cov_files, joinpath(results_dir, replace("proposal-cov" * name, r"\.(csv|txt)$" => ".jld2")))
        end
        param_stats_file = get_resultfile("param-stats", results_dir, label, gene, G, R, S, insertstep, nalleles)
        generated_cov_file = replace(param_stats_file, "param-stats" => "proposal-cov", r"\.(csv|txt)$" => ".jld2")
        generated_cov_file ∉ proposal_cov_files && push!(proposal_cov_files, generated_cov_file)

        for proposal_cov_file in proposal_cov_files
            isfile(proposal_cov_file) || (println("No proposal covariance file found at: ", proposal_cov_file); continue)
            try
                cv = jldopen(proposal_cov_file, "r") do f
                    # Validate metadata matches current parameters
                    r_saved = haskey(f, "metadata/R") ? f["metadata/R"] : 0
                    s_saved = haskey(f, "metadata/S") ? f["metadata/S"] : 0
                    insert_saved = haskey(f, "metadata/insertstep") ? f["metadata/insertstep"] : 1
                    if !haskey(f, "metadata/fittedparam") ||
                       !haskey(f, "metadata/G") ||
                       !haskey(f, "metadata/Gtransitions") ||
                       !haskey(f, "metadata/nalleles") ||
                       f["metadata/fittedparam"] != fittedparam ||
                       f["metadata/G"] != G ||
                       r_saved != R ||
                       s_saved != S ||
                       insert_saved != insertstep ||
                       f["metadata/Gtransitions"] != Gtransitions ||
                       f["metadata/nalleles"] != nalleles
                        println("Proposal covariance metadata mismatch for ", basename(proposal_cov_file), "; trying next candidate.")
                        return nothing
                    end
                    
                    covparam = f["covparam"]
                    scale_factor = 2.38^2 / size(covparam, 1)
                    scaled_cov = scale_factor .* covparam
                    
                    if isposdef(scaled_cov)
                        println("Loaded proposal covariance from ", basename(proposal_cov_file))
                        flush(stdout)
                        return (scaled_cov, abs(propcv))
                    else
                        @warn "Scaled covariance from $(basename(proposal_cov_file)) is not positive definite; trying next candidate."
                        return nothing
                    end
                end
                cv === nothing || return cv
            catch e
                @warn "Failed to load proposal covariance from $proposal_cov_file: $e"
            end
        end
        println("Using propcv = ", abs(propcv))
        return abs(propcv)
    else
        println("Using propcv = ", propcv)
        return propcv
    end
end

"""
    getcv(gene, G, nalleles, fittedparam, label, resultfolder, root, verbose=true)

Obsolete helper: reads a param-stats file under the resolved results directory (same layout as [`get_resultfile`](@ref) for `R=0`).
"""
function getcv(gene, G, nalleles, fittedparam, label, resultfolder, root, verbose=true)
    results_dir = folder_path(string(resultfolder), root, "results")
    paramfile = get_resultfile("param-stats", results_dir, label, gene, G, 0, 0, 1, nalleles)
    if isfile(paramfile)
        cv = read_covlogparam(paramfile)
        cv = float.(cv)
        if !isposdef(cv) || size(cv)[1] != length(fittedparam)
            cv = 0.02
        end
    else
        cv = 0.02
    end
    if verbose
        println("cv: ", cv)
    end
    return cv
end
"""
    get_decay(gene::String,cell::String,root::String,col::Int=2)
    get_decay(gene::String,path::String,col::Int)
    get_decay(a, gene::String)
    get_decay(a::Float64)

    Get decay rate for gene and cell

"""
function get_decay(gene::String, cell::String, root::String, col::Int=2)
    if uppercase(cell) == "HBEC"
        if uppercase(gene) ∈ uppercase.(genes_hbec())
            # return log(2.0) / (60 .* halflife_hbec()[gene])
            return get_decay(halflife_hbec()[gene])
        else
            println(gene, " has no decay time, set to 1.0")
            return 1.0
        end
    else
        path = get_file(root, "data/halflives", cell, "csv")
        if isnothing(path)
            println(gene, " has no decay time, set to 1.0")
            return 1.0
        else
            return get_decay(gene, path, col)
        end
    end
end
function get_decay(gene::String, path::String, col::Int)
    a = nothing
    in = readdlm(path, ',')
    genes = strip.(string.(in[:, 1]))
    gene_key = strip(gene)
    ind = findfirst(genes .== gene_key)
    if isnothing(ind)
        ind = findfirst(uppercase.(genes) .== uppercase(gene_key))
    end
    if !isnothing(ind)
        a = in[ind, col]
    end
    get_decay(a, gene)
end
function get_decay(a, gene::String)
    if typeof(a) <: Number
        av = float(a)
    else
        av = tryparse(Float64, strip(string(a)))
    end
    if av !== nothing && av > 0
        return get_decay(av)
    end
    println(gene, " has no positive decay time, set to 1.0")
    return 1.0
end
function get_decay(a::Float64)
    a > 0 || return 1.0
    log(2) / a / 60.0
end

"""
    alleles(gene::String,cell::String,root::String,col::Int=3)
    alleles(gene::String,path::String,col::Int=3)

    Get allele number for gene and cell
"""
function alleles(gene::String, cell::String, root::String; nalleles::Int=2, col::Int=3)
    path = get_file(root, "data/alleles", cell, "csv")
    if isnothing(path)
        return nalleles
    else
        alleles(gene, path, nalleles=nalleles, col=col)
    end
end

function alleles(gene::String, path::String; nalleles::Int=2, col::Int=3)
    a = nothing
    in, h = readdlm(path, ',', header=true)
    ind = findfirst(in[:, 1] .== gene)
    if isnothing(ind)
        return nalleles
    else
        a = in[ind, col]
        return isnothing(a) ? nalleles : Int(a)
    end
end
