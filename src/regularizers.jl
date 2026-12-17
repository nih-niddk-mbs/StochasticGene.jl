# This file is part of StochasticGene.jl

"""
    AbstractRegularizer

Abstract category for optional penalties, separate from priors and data likelihoods.
"""
abstract type AbstractRegularizer end

"""
    JointResidenceRegularizer(target; covariance, strength=1.0, units=(1, 2))

Penalize stationary reporter ON/OFF occupancy for two coupled units. `target`
and the rows/columns of `covariance` use order `(ON_ON, ON_OFF, OFF_ON, OFF_OFF)`.
ON means at least one reporter, not promoter activation. Unit order is explicit.
The penalty is `strength/2 * delta' * pinv(covariance) * delta`; covariance
may be singular because the fractions sum to one. Supply uncertainty of the
estimated fractions (e.g. paired-trace bootstrap covariance), not frame counts.

Pass one or more penalties as `fit(; regularizers=(regularizer, ...))`.
Initially supported only for coupled MH trace fits with one shared stationary
distribution. This is a composite objective when targets come from the fitted
traces; it is not additional independent data or a trace-centered statistic.
`strength=0` disables this term. No regularization is enabled by default.
"""
struct JointResidenceRegularizer <: AbstractRegularizer
    target::NTuple{4,Float64}
    covariance::Matrix{Float64}
    strength::Float64
    units::Tuple{Int,Int}
    function JointResidenceRegularizer(target; covariance, strength=1.0, units=(1, 2))
        length(target) == 4 || throw(ArgumentError("joint residence target needs four fractions"))
        t = Tuple(Float64.(target))
        all(x -> isfinite(x) && 0 <= x <= 1, t) && isapprox(sum(t), 1; atol=1e-10, rtol=0) ||
            throw(ArgumentError("joint residence fractions must be finite, nonnegative and sum to one"))
        c = Matrix{Float64}(covariance)
        size(c) == (4, 4) && all(isfinite, c) && isapprox(c, c'; atol=1e-14, rtol=1e-10) ||
            throw(ArgumentError("joint residence covariance must be a finite symmetric 4x4 matrix"))
        e = eigvals(Symmetric(c))
        maximum(e) > 0 && minimum(e) >= -1e-10 * maximum(e) ||
            throw(ArgumentError("joint residence covariance must be positive semidefinite and nonzero"))
        s = Float64(strength)
        isfinite(s) && s >= 0 || throw(ArgumentError("regularizer strength must be finite and nonnegative"))
        length(units) == 2 && all(u -> u isa Integer && u > 0, units) && units[1] != units[2] ||
            throw(ArgumentError("units must be two distinct positive unit indices"))
        new(t, c, s, (Int(units[1]), Int(units[2])))
    end
end

# Keep generated fitscripts reproducible using the validated public constructor.
function Base.show(io::IO, r::JointResidenceRegularizer)
    print(io, "StochasticGene.JointResidenceRegularizer(")
    show(io, r.target)
    print(io, "; covariance="); show(io, r.covariance)
    print(io, ", strength=", r.strength, ", units=", r.units, ")")
end

"""
    CrossCorrelationRegularizer(lags, target; covariance, strength=1.0, units=(1, 2),
        observable=:reporters, trace_center=true, window_lengths=nothing)

Penalize the theoretical cross-covariance (or autocovariance when `units[1] == units[2]`)
of two coupled units against an empirical curve `target` evaluated at signed `lags` (in
time units matching `data.interval`). Positive lag means `units[1]` at `t` against
`units[2]` at `t + lag`.

`observable` may be `:reporters` (latent reporter count) or `:ON` (binary `reporters > 0`).
When `trace_center=true` (the default), the predicted curve matches
`finite_trace_center_correlation` using `window_lengths` (or the trace lengths of
`data` when `window_lengths === nothing`). When `trace_center=false`, the infinite-record
centered covariance `E[X(t)Y(t+lag)] - E[X]E[Y]` is used.

`covariance` may be a symmetric positive-semidefinite `L x L` matrix or a length-`L`
vector of positive variances. The penalty is `strength/2 * delta' * pinv(covariance) * delta`.
Pass one or more penalties as `fit(; regularizers=(regularizer, ...))`.
`strength=0` disables this term.
"""
struct CrossCorrelationRegularizer <: AbstractRegularizer
    lags::Vector{Float64}
    target::Vector{Float64}
    covariance::Matrix{Float64}
    strength::Float64
    units::Tuple{Int,Int}
    observable::Symbol
    trace_center::Bool
    window_lengths::Union{Nothing,Vector{Int}}
    function CrossCorrelationRegularizer(lags, target;
        covariance, strength=1.0, units=(1, 2),
        observable::Symbol=:reporters, trace_center::Bool=true,
        window_lengths=nothing)
        lv = Float64.(collect(lags))
        tv = Float64.(collect(target))
        isempty(lv) && throw(ArgumentError("lags cannot be empty"))
        length(lv) == length(tv) || throw(ArgumentError("lags and target must have the same length"))
        all(isfinite, lv) || throw(ArgumentError("lags must be finite"))
        all(isfinite, tv) || throw(ArgumentError("target must be finite"))
        L = length(lv)
        c = if covariance isa AbstractVector
            length(covariance) == L || throw(ArgumentError("variance vector length must match lags"))
            v = Float64.(collect(covariance))
            all(x -> isfinite(x) && x > 0, v) || throw(ArgumentError("variance entries must be finite and positive"))
            Matrix(Diagonal(v))
        else
            m = Matrix{Float64}(covariance)
            size(m) == (L, L) && all(isfinite, m) && isapprox(m, m'; atol=1e-14, rtol=1e-10) ||
                throw(ArgumentError("cross-correlation covariance must be a finite symmetric $(L)x$(L) matrix"))
            e = eigvals(Symmetric(m))
            maximum(e) > 0 && minimum(e) >= -1e-10 * maximum(e) ||
                throw(ArgumentError("cross-correlation covariance must be positive semidefinite and nonzero"))
            m
        end
        s = Float64(strength)
        isfinite(s) && s >= 0 || throw(ArgumentError("regularizer strength must be finite and nonnegative"))
        length(units) == 2 && all(u -> u isa Integer && u > 0, units) ||
            throw(ArgumentError("units must be two positive unit indices"))
        observable in (:reporters, :ON) ||
            throw(ArgumentError("observable must be :reporters or :ON (got $(repr(observable)))"))
        wl = if window_lengths === nothing
            nothing
        else
            w = window_lengths isa Integer ? [Int(window_lengths)] : Int.(collect(window_lengths))
            isempty(w) && throw(ArgumentError("window_lengths cannot be empty"))
            any(n -> n < 2, w) && throw(ArgumentError("every window length must be at least 2 frames"))
            w
        end
        new(lv, tv, c, s, (Int(units[1]), Int(units[2])), observable, Bool(trace_center), wl)
    end
end

function Base.show(io::IO, r::CrossCorrelationRegularizer)
    print(io, "StochasticGene.CrossCorrelationRegularizer(")
    show(io, r.lags)
    print(io, ", ")
    show(io, r.target)
    print(io, "; covariance="); show(io, r.covariance)
    print(io, ", strength=", r.strength)
    print(io, ", units=", r.units)
    print(io, ", observable=", repr(r.observable))
    print(io, ", trace_center=", r.trace_center)
    print(io, ", window_lengths="); show(io, r.window_lengths)
    print(io, ")")
end

_regularizer_is_disabled(r::AbstractRegularizer) = hasproperty(r, :strength) && r.strength == 0

function _normalize_regularizers(regularizers)
    terms = regularizers === nothing ? () : regularizers isa AbstractRegularizer ? (regularizers,) : Tuple(regularizers)
    all(r -> r isa AbstractRegularizer, terms) || throw(ArgumentError("regularizers must contain AbstractRegularizer objects"))
    Tuple(r for r in terms if !_regularizer_is_disabled(r))
end

function _validate_coupled_trace_regularizer_model(data, model, units, label::AbstractString)
    data isa AbstractTraceData && model isa AbstractGRSMmodel && model.G isa Tuple &&
        model.components isa Union{TCoupledComponents,TCoupledFullComponents} && !hastrait(model, :grid) ||
        throw(ArgumentError("$label requires a coupled trace model without a grid"))
    if hastrait(model, :hierarchical)
        model.method isa Tuple && model.method[2] === true ||
            throw(ArgumentError("$label requires shared hierarchical kinetics"))
    end
    maximum(units) <= length(model.reporter) || throw(ArgumentError("regularizer unit index out of range"))
    all(u -> model.R[u] > 0, units) || throw(ArgumentError("$label requires reporter-bearing units (R > 0)"))
    nothing
end

function _whitener_from_covariance(covariance::Matrix{Float64})
    e = eigen(Symmetric(covariance))
    threshold = 1e-10 * maximum(e.values)
    Diagonal([v > threshold ? inv(sqrt(v)) : 0.0 for v in e.values]) * e.vectors'
end

function _regularizer_trace_lengths(data::AbstractTraceData)
    traces = data.trace[1]
    isempty(traces) && throw(ArgumentError("trace data cannot be empty for trace-centered correlation regularization"))
    lengths = Int[tr isa AbstractMatrix ? size(tr, 1) : length(tr) for tr in traces]
    any(n -> n < 2, lengths) && throw(ArgumentError("every trace must have at least 2 frames for trace-centered correlation regularization"))
    return lengths
end

"""
    _trace_center_linear_operator(steps, window_lengths)

Precompute the exact linear operator `M` such that `M * moment` equals
`finite_trace_center_correlation(moment, window_lengths)[center .+ steps]`,
where `moment` has length `2 * maximum(window_lengths) - 1` centered at lag 0.
"""
function _trace_center_linear_operator(steps::Vector{Int}, window_lengths::Vector{Int})
    nmax = maximum(window_lengths)
    center = nmax
    ncols = 2 * nmax - 1
    L = length(steps)
    M = zeros(Float64, L, ncols)
    length_counts = Dict{Int,Int}()
    for n in window_lengths
        length_counts[n] = get(length_counts, n, 0) + 1
    end
    for (r, lag) in enumerate(steps)
        alag = abs(lag)
        total_w = 0
        for (n, mult) in length_counts
            alag < n && (total_w += mult)
        end
        total_w > 0 || throw(ArgumentError("lag step $lag exceeds all trace window lengths (max $(nmax - 1))"))
        inv_total = 1.0 / total_w
        @inbounds for (n, mult) in length_counts
            alag < n || continue
            w = mult * inv_total
            overlap = n - alag
            inv_n_ov = 1.0 / (n * overlap)
            inv_n2 = 1.0 / (n * n)
            M[r, center + lag] += w
            for d in -(n - 1):(n - 1)
                col = center + d
                # grand mean contribution
                c_grand = (n - abs(d)) * inv_n2
                # rowmean[i] contribution
                if lag >= 0
                    lo_r = max(1, 1 - d)
                    hi_r = min(n - lag, n - d)
                    lo_c = max(1 + lag, 1 + d)
                    hi_c = min(n, n + d)
                else
                    lo_r = max(1 - lag, 1 - d)
                    hi_r = min(n, n - d)
                    lo_c = max(1, 1 + d)
                    hi_c = min(n + lag, n + d)
                end
                c_row = hi_r >= lo_r ? (hi_r - lo_r + 1) * inv_n_ov : 0.0
                c_col = hi_c >= lo_c ? (hi_c - lo_c + 1) * inv_n_ov : 0.0
                M[r, col] += w * (c_grand - c_row - c_col)
            end
        end
    end
    return M
end

function _prepare_regularizer(r::JointResidenceRegularizer, data, model)
    _validate_coupled_trace_regularizer_model(data, model, r.units, "joint residence regularization")
    a = model.reporter[r.units[1]].per_state .> 0
    b = model.reporter[r.units[2]].per_state .> 0
    length(a) == length(b) || throw(DimensionMismatch("joint reporter state counts"))
    masks = Float64.(permutedims(hcat(a .& b, a .& .!b, .!a .& b, .!a .& .!b)))
    whitener = _whitener_from_covariance(r.covariance)
    (kind=:joint_residence, spec=r, masks=masks, whitener=whitener,
        pred_len=4, delta=zeros(Float64, 4), whitened=zeros(Float64, 4))
end

function _prepare_regularizer(r::CrossCorrelationRegularizer, data, model)
    _validate_coupled_trace_regularizer_model(data, model, r.units, "cross-correlation regularization")
    u1, u2 = r.units
    x = r.observable === :reporters ? Float64.(model.reporter[u1].per_state) : Float64.(model.reporter[u1].per_state .> 0)
    y = r.observable === :reporters ? Float64.(model.reporter[u2].per_state) : Float64.(model.reporter[u2].per_state .> 0)
    length(x) == length(y) || throw(DimensionMismatch("coupled observable state counts"))
    N = length(x)
    interval = Float64(data.interval)
    isfinite(interval) && interval > 0 || throw(ArgumentError("data.interval must be finite and positive"))
    steps = round.(Int, r.lags ./ interval)
    all(isapprox.(r.lags, steps .* interval; atol=1e-8, rtol=1e-8)) ||
        throw(ArgumentError("every regularizer lag must be an integer multiple of data.interval=$interval"))
    if r.trace_center
        lengths = r.window_lengths === nothing ? _regularizer_trace_lengths(data) : r.window_lengths
        nmax = maximum(lengths)
        all(s -> abs(s) < nmax, steps) ||
            throw(ArgumentError("regularizer lags must be strictly shorter than the longest window ($nmax frames)"))
        max_step = nmax - 1
        center_matrix = _trace_center_linear_operator(steps, lengths)
    else
        max_step = maximum(abs, steps)
        center_matrix = nothing
    end
    L = length(r.target)
    whitener = _whitener_from_covariance(r.covariance)
    (kind=:cross_correlation, spec=r, x=x, y=y, same_unit=(u1 == u2),
        steps=steps, max_step=max_step, center=max_step + 1,
        center_matrix=center_matrix, whitener=whitener, pred_len=L,
        wx=zeros(Float64, N), wy=zeros(Float64, N),
        vx=zeros(Float64, N), vx_next=zeros(Float64, N),
        vy=zeros(Float64, N), vy_next=zeros(Float64, N),
        moment=zeros(Float64, 2 * max_step + 1),
        delta=zeros(Float64, L), whitened=zeros(Float64, L))
end

mutable struct RegularizerContext
    prepared::Tuple
    predictions::Vector{Vector{Float64}}
    penalties::Vector{Float64}
    seen::Int
    active::Bool
end

function _with_regularizers(f, terms, data, model)
    isempty(terms) && return f()
    prepared = map(r -> _prepare_regularizer(r, data, model), terms)
    context = RegularizerContext(prepared, [zeros(Float64, p.pred_len) for p in prepared], zeros(length(terms)), 0, false)
    task_local_storage(f, :stochasticgene_regularizers, context)
end

function _eval_prepared_regularizer!(q::Vector{Float64}, term, a, p0)
    if term.kind === :joint_residence
        mul!(q, term.masks, p0)
        @inbounds for j in 1:4
            term.delta[j] = q[j] - term.spec.target[j]
        end
        mul!(term.whitened, term.whitener, term.delta)
        return term.spec.strength / 2 * sum(abs2, term.whitened)
    elseif term.kind === :cross_correlation
        a === nothing && throw(ArgumentError("cross-correlation regularizer requires the HMM transition matrix"))
        x = term.x
        y = term.y
        wx = term.wx
        wy = term.wy
        vx = term.vx
        vx_next = term.vx_next
        vy = term.vy
        vy_next = term.vy_next
        moment = term.moment
        center = term.center
        max_step = term.max_step
        @inbounds for j in eachindex(p0)
            wx[j] = x[j] * p0[j]
            wy[j] = y[j] * p0[j]
            vy[j] = y[j]
        end
        moment[center] = dot(wx, vy)
        if term.same_unit
            for k in 1:max_step
                mul!(vy_next, a, vy)
                vy, vy_next = vy_next, vy
                v = dot(wx, vy)
                @inbounds moment[center + k] = v
                @inbounds moment[center - k] = v
            end
        else
            copyto!(vx, x)
            for k in 1:max_step
                mul!(vy_next, a, vy)
                vy, vy_next = vy_next, vy
                @inbounds moment[center + k] = dot(wx, vy)
                mul!(vx_next, a, vx)
                vx, vx_next = vx_next, vx
                @inbounds moment[center - k] = dot(wy, vx)
            end
        end
        if term.center_matrix !== nothing
            mul!(q, term.center_matrix, moment)
        else
            mxy = dot(x, p0) * dot(y, p0)
            steps = term.steps
            @inbounds for j in eachindex(steps)
                q[j] = moment[center + steps[j]] - mxy
            end
        end
        target = term.spec.target
        delta = term.delta
        @inbounds for j in eachindex(target)
            delta[j] = q[j] - target[j]
        end
        mul!(term.whitened, term.whitener, delta)
        return term.spec.strength / 2 * sum(abs2, term.whitened)
    else
        throw(ArgumentError("unsupported prepared regularizer kind $(term.kind)"))
    end
end

function _record_regularizer_hmm!(a, p0)
    context = get(task_local_storage(), :stochasticgene_regularizers, nothing)
    context === nothing && return nothing
    context.active || return nothing
    context.seen += 1
    context.seen == 1 || throw(ArgumentError("regularizer expected one shared stationary distribution"))
    for i in eachindex(context.prepared)
        context.penalties[i] = _eval_prepared_regularizer!(context.predictions[i], context.prepared[i], a, p0)
    end
    nothing
end

_record_regularizer_stationary!(p0) = _record_regularizer_hmm!(nothing, p0)

function _evaluate_with_regularizers(f, terms)
    isempty(terms) && return (f()..., 0.0)
    context = get(task_local_storage(), :stochasticgene_regularizers, nothing)
    context === nothing && throw(ArgumentError("regularized evaluation requires a regularizer context"))
    context.seen = 0
    fill!(context.penalties, 0)
    context.active = true
    ll, pointwise = try
        f()
    finally
        context.active = false
    end
    context.seen == 1 || throw(ArgumentError("likelihood path did not supply a shared stationary distribution"))
    penalty = sum(context.penalties)
    isfinite(penalty) && penalty >= 0 || throw(ArgumentError("invalid regularization penalty"))
    ll, pointwise, penalty
end

"""
    regularization_report(param, data, model; regularizers=(), likelihood_executor=:fast)

Evaluate raw likelihood, prior, regularization penalties and predicted summary statistics
without sampling. `objective = loglikelihood + logprior - penalty`. Pointwise
likelihoods remain unpenalized. Does not refit or modify rates or source data.
"""
function regularization_report(param, data, model; regularizers=(), likelihood_executor=HMM_STACK_MH)
    terms = _normalize_regularizers(regularizers)
    _with_regularizers(terms, data, model) do
        ll, pointwise, penalty = _evaluate_with_regularizers(terms) do
            _mh_loglikelihood(param, data, model, likelihood_executor)
        end
        context = get(task_local_storage(), :stochasticgene_regularizers, nothing)
        prior = logprior(param, model)
        preds = isempty(terms) ? Vector{Float64}[] : deepcopy(context.predictions)
        (loglikelihood=ll, pointwise=pointwise, logprior=prior, penalty=penalty,
            objective=ll + prior - penalty,
            fractions=preds,
            predictions=preds,
            penalties=isempty(terms) ? Float64[] : copy(context.penalties))
    end
end

function _write_regularization_report(folder, data, model, fits, stats, options)
    rows = DataFrame()
    for (label, param) in (("ml", fits.parml), ("median", transform_rates(vec(stats.medparam), model)))
        report = regularization_report(param, data, model;
            regularizers=options.regularizers, likelihood_executor=options.likelihood_executor)
        for i in eachindex(options.regularizers)
            r = options.regularizers[i]
            q = report.predictions[i]
            on_on, on_off, off_on, off_off = r isa JointResidenceRegularizer ? (q[1], q[2], q[3], q[4]) : (NaN, NaN, NaN, NaN)
            push!(rows, (point=label, term=i, kind=string(nameof(typeof(r))),
                unit1=r.units[1], unit2=r.units[2], strength=r.strength,
                ON_ON=on_on, ON_OFF=on_off, OFF_ON=off_on, OFF_OFF=off_off,
                penalty=report.penalties[i], total_penalty=report.penalty,
                loglikelihood=report.loglikelihood, logprior=report.logprior, objective=report.objective))
        end
    end
    name = _current_name_override[] === nothing ? filename(data, model) : _current_name_override[]
    file = splitext("regularization" * name)[1] * ".csv"
    CSV.write(joinpath(folder, file), rows)
    @info "Regularized MH fit: reported likelihood/AIC are unpenalized; WAIC uses trace likelihoods under a regularized sampling distribution" file=file
end
