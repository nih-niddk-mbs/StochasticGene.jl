# This file is part of StochasticGene.jl   

### hmm.jl
### Fit discrete HMMs and continuous hidden Markov process models directly to observations (e.g. intensity traces)
###
### Notation in discrete HMM algorithms follows Rabier, 1989
###
### Functions for forward, backward, and Viterbi HMM algorihms
### For continuous processes, numerically solve forward Kolmogorov equation to obtain transition probability matrix
###

# using CUDA
# using CUDA: @allowscalar

using ForwardDiff: value as _fd_value
using Zygote: checkpointed

"""Use chunked Zygote checkpointing when trace length `T` exceeds chunk size `ck`."""
@inline _use_hmm_checkpoint(ck, T) = ck !== nothing && ck > 0 && T > ck

"""Checkpoint a zero-argument closure only on the reverse-mode HMM path."""
@inline function _maybe_trace_checkpoint(f::Function, hmm_stack::Symbol)
    hmm_stack === HMM_STACK_AD ? checkpointed(f) : f()
end

# Support both direct-call and do-block argument orders.
@inline _maybe_trace_checkpoint(hmm_stack::Symbol, f::Function) = _maybe_trace_checkpoint(f, hmm_stack)

"""
    _norm_primal(x)

Scalar magnitude from the primal part of `x` (for norms used only to choose numerical scaling).
"""
_norm_primal(x::ForwardDiff.Dual) = abs(_fd_value(x))
_norm_primal(x::Real) = abs(float(x))

"""
    _matrix_opnorm1_primal(A)

Column 1-norm `opnorm(A, 1)` computed from the **primal** part of each entry.

`LinearAlgebra.opnorm(A, 1)` is not reliable when `eltype(A)` is `ForwardDiff.Dual` on large coupled
CTMC generators (e.g. `Float64(::Dual)` in the norm). The exponent `s` in scaling-and-squaring is a
numerical device; the Taylor series and squaring steps still differentiate through `A`.

Accepts any 2D indexed array (including `Matrix{Real}` from widened promotions under ForwardDiff).
"""
function _matrix_opnorm1_primal(A)
    m, n = size(A)
    mx = 0.0
    @inbounds for j in 1:n
        c = 0.0
        for i in 1:m
            c += _norm_primal(A[i, j])
        end
        mx = max(mx, c)
    end
    return mx
end

"""
    _matrix_exp_taylor(A; order)

Taylor approximation to `exp(A)` using only `+`, `*`, `/` — works for `ForwardDiff.Dual` eltypes.
`LinearAlgebra.exp` uses `exp!` and only supports `BlasFloat` matrices.
"""
function _matrix_exp_taylor(A::AbstractMatrix{T}; order::Int=50) where T
    n = LinearAlgebra.checksquare(A)
    Id = Matrix{T}(I, n, n)
    term = copy(Id)
    S = copy(Id)
    @inbounds for k in 1:order
        term = term * A / k
        S = S + term
    end
    return S
end

function _dense_concrete_matrix(A::AbstractMatrix)
    T = _concrete_value_eltype(A)
    B = Matrix{T}(undef, size(A)...)
    @inbounds for j in axes(A, 2), i in axes(A, 1)
        B[i, j] = A[i, j]
    end
    return B
end

"""
`exp(A)` for matrices whose **eltype** is plain `Float32`/`Float64` only.

If `eltype(A)` is `Real`, `ForwardDiff.Dual`, etc., we must **not** call `LinearAlgebra.exp`: it uses
`opnorm`/`Float64` internally (`Float64(::Dual)` fails). Use Taylor + primal-norm scaling instead.
"""
function _matrix_exp_dispatch(A::AbstractMatrix)
    A_use = isconcretetype(eltype(A)) ? A : _dense_concrete_matrix(A)
    TA = eltype(A_use)
    if TA <: Union{Float32, Float64}
        return exp(Matrix(A_use))
    end
    vn = _matrix_opnorm1_primal(A_use)
    s = vn <= 0 ? 0 : max(0, ceil(Int, log2(vn)))
    scale = inv(Base.float(2^s))
    Aₛ = A_use * scale
    E = _matrix_exp_taylor(Aₛ)
    for _ in 1:s
        E = E * E
    end
    return E
end

"""
    fkf(u::Matrix, p, t)

update of u of Kolmogorov forward equation for DifferentialEquations.jl
"""
function fkf(u::Matrix, p, t)
    u * p
end

"""
    fkf!(du, u::Matrix, p, t)

In-place update `du = u * p` of the Kolmogorov forward equation for DifferentialEquations.jl.
Uses `mul!` to avoid allocating a dense `N × N` matrix at every RHS evaluation.
"""
function fkf!(du, u::Matrix, p, t)
    mul!(du, u, p)
end

"""
    fkb(u::Matrix, p, t)

update of u of Kolmogorov backward equation for DifferentialEquations.jl
"""
function fkb(u::Matrix, p, t)
    -u * p
end

"""
    fkb!(du, u::Matrix, p, t)

In-place update `du = -u * p` of the Kolmogorov backward equation for DifferentialEquations.jl.
"""
function fkb!(du, u::Matrix, p, t)
    mul!(du, u, p, -1.0, 0.0)
end

const _KOLMOGOROV_SPARSE_DENSITY_THRESHOLD = 0.25
const _KOLMOGOROV_UNIF_LAMBDA_CAP = 24.0
const _KOLMOGOROV_UNIF_TOL = 1e-15

_is_sparse_generator(Q::SparseMatrixCSC) = true
_is_sparse_generator(Q::Adjoint{<:Any,<:SparseMatrixCSC}) = true
_is_sparse_generator(Q::Transpose{<:Any,<:SparseMatrixCSC}) = true
_is_sparse_generator(::AbstractMatrix) = false

_sparse_nnz_generator(Q::SparseMatrixCSC) = nnz(Q)
_sparse_nnz_generator(Q::Adjoint{<:Any,<:SparseMatrixCSC}) = nnz(parent(Q))
_sparse_nnz_generator(Q::Transpose{<:Any,<:SparseMatrixCSC}) = nnz(parent(Q))

# Validate in a single pass whether Q is a finite (sub-)stochastic CTMC generator:
# diagonals <= 0, off-diagonals >= 0, and row sums <= 0 (up to floating-point rounding).
# Returns (valid::Bool, gamma::Float64, is_zero::Bool) where gamma = max_i(-Q[i,i]).
function _validate_ctmc_generator(Q::Union{Adjoint{T,<:SparseMatrixCSC{T}},Transpose{T,<:SparseMatrixCSC{T}}}) where {T<:Union{Float32,Float64}}
    Qtr = parent(Q)
    n, m = size(Qtr)
    n == m || return (false, 0.0, false)
    n == 0 && return (true, 0.0, true)
    rv = rowvals(Qtr)
    nz = nonzeros(Qtr)
    gamma = 0.0
    max_pos_diag = 0.0
    min_offdiag = 0.0
    max_rowsum = -Inf
    any_nonzero = false
    @inbounds for j in 1:n
        rs = 0.0
        for idx in nzrange(Qtr, j)
            v = Float64(nz[idx])
            isfinite(v) || return (false, 0.0, false)
            if v != 0.0
                any_nonzero = true
            end
            rs += v
            i = rv[idx]
            if i == j
                if v > max_pos_diag
                    max_pos_diag = v
                elseif -v > gamma
                    gamma = -v
                end
            else
                if v < min_offdiag
                    min_offdiag = v
                end
            end
        end
        if rs > max_rowsum
            max_rowsum = rs
        end
    end
    scale = max(gamma, 1.0)
    valid = isfinite(gamma) &&
        max_pos_diag <= 1e-13 * scale &&
        min_offdiag >= -1e-13 * scale &&
        max_rowsum <= 1e-11 * scale
    return (valid, gamma, !any_nonzero)
end

function _validate_ctmc_generator(Q::SparseMatrixCSC{T}) where {T<:Union{Float32,Float64}}
    n, m = size(Q)
    n == m || return (false, 0.0, false)
    n == 0 && return (true, 0.0, true)
    rv = rowvals(Q)
    nz = nonzeros(Q)
    rowsums = zeros(Float64, n)
    gamma = 0.0
    max_pos_diag = 0.0
    min_offdiag = 0.0
    any_nonzero = false
    @inbounds for j in 1:n
        for idx in nzrange(Q, j)
            v = Float64(nz[idx])
            isfinite(v) || return (false, 0.0, false)
            if v != 0.0
                any_nonzero = true
            end
            i = rv[idx]
            rowsums[i] += v
            if i == j
                if v > max_pos_diag
                    max_pos_diag = v
                elseif -v > gamma
                    gamma = -v
                end
            else
                if v < min_offdiag
                    min_offdiag = v
                end
            end
        end
    end
    scale = max(gamma, 1.0)
    valid = isfinite(gamma) &&
        max_pos_diag <= 1e-13 * scale &&
        min_offdiag >= -1e-13 * scale &&
        maximum(rowsums) <= 1e-11 * scale
    return (valid, gamma, !any_nonzero)
end

function _validate_ctmc_generator(Q::AbstractMatrix)
    n, m = size(Q)
    n == m || return (false, 0.0, false)
    eltype(Q) <: Union{Float32,Float64} || return (false, 0.0, false)
    n == 0 && return (true, 0.0, true)
    gamma = 0.0
    max_pos_diag = 0.0
    min_offdiag = 0.0
    max_rowsum = -Inf
    any_nonzero = false
    @inbounds for i in 1:n
        rs = 0.0
        for j in 1:n
            v = Float64(Q[i, j])
            isfinite(v) || return (false, 0.0, false)
            if v != 0.0
                any_nonzero = true
            end
            rs += v
            if i == j
                if v > max_pos_diag
                    max_pos_diag = v
                elseif -v > gamma
                    gamma = -v
                end
            else
                if v < min_offdiag
                    min_offdiag = v
                end
            end
        end
        if rs > max_rowsum
            max_rowsum = rs
        end
    end
    scale = max(gamma, 1.0)
    valid = isfinite(gamma) &&
        max_pos_diag <= 1e-13 * scale &&
        min_offdiag >= -1e-13 * scale &&
        max_rowsum <= 1e-11 * scale
    return (valid, gamma, !any_nonzero)
end

# Write `scale * Q` directly into a dense Float64 buffer without creating intermediate sparse arrays.
function _materialize_scaled!(A::Matrix{Float64}, Q::Union{Adjoint{<:Real,<:SparseMatrixCSC},Transpose{<:Real,<:SparseMatrixCSC}}, scale::Float64)
    fill!(A, 0.0)
    Qtr = parent(Q)
    rv = rowvals(Qtr)
    nz = nonzeros(Qtr)
    n = size(Qtr, 2)
    @inbounds for j in 1:n
        for idx in nzrange(Qtr, j)
            A[j, rv[idx]] = scale * Float64(nz[idx])
        end
    end
    return A
end

function _materialize_scaled!(A::Matrix{Float64}, Q::SparseMatrixCSC{<:Real}, scale::Float64)
    fill!(A, 0.0)
    rv = rowvals(Q)
    nz = nonzeros(Q)
    n = size(Q, 2)
    @inbounds for j in 1:n
        for idx in nzrange(Q, j)
            A[rv[idx], j] = scale * Float64(nz[idx])
        end
    end
    return A
end

function _materialize_scaled!(A::Matrix{Float64}, Q::AbstractMatrix, scale::Float64)
    A .= scale .* Q
    return A
end

# Build uniformized substochastic transition matrix P = I + inv_gamma * Q while preserving sparsity layout.
function _scale_and_shift_sparse_copy(S::SparseMatrixCSC{<:Real}, inv_gamma::Float64)
    n = size(S, 1)
    P = SparseMatrixCSC{Float64,Int}(S)
    rv = rowvals(P)
    nz = nonzeros(P)
    missing_diags = Int[]
    @inbounds for j in 1:n
        has_diag = false
        for idx in nzrange(P, j)
            v = nz[idx] * inv_gamma
            if rv[idx] == j
                v += 1.0
                nz[idx] = v < 0.0 ? 0.0 : v
                has_diag = true
            else
                nz[idx] = v < 0.0 ? 0.0 : v
            end
        end
        if !has_diag
            push!(missing_diags, j)
        end
    end
    if !isempty(missing_diags)
        for j in missing_diags
            P[j, j] = 1.0
        end
    end
    return P
end

_build_uniformized_P(Q::Adjoint{<:Real,<:SparseMatrixCSC}, inv_gamma::Float64) =
    _scale_and_shift_sparse_copy(parent(Q), inv_gamma)'

_build_uniformized_P(Q::Transpose{<:Real,<:SparseMatrixCSC}, inv_gamma::Float64) =
    transpose(_scale_and_shift_sparse_copy(parent(Q), inv_gamma))

_build_uniformized_P(Q::SparseMatrixCSC{<:Real}, inv_gamma::Float64) =
    _scale_and_shift_sparse_copy(Q, inv_gamma)

function _build_uniformized_P(Q::AbstractMatrix, inv_gamma::Float64)
    n = size(Q, 1)
    P = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:n
        v = Float64(Q[i, j]) * inv_gamma + (i == j ? 1.0 : 0.0)
        P[i, j] = v < 0.0 ? 0.0 : v
    end
    return P
end

function _poisson_truncation(lambda::Float64, tol::Float64=_KOLMOGOROV_UNIF_TOL)
    w = exp(-lambda)
    cdf = w
    k = 0
    while 1.0 - cdf > tol && k < 256
        k += 1
        w *= lambda / k
        cdf += w
    end
    return k
end

function _kolmogorov_forward_exp(Q, interval)
    if interval == 0
        T = promote_type(float(eltype(Q)), float(typeof(interval)))
        return Matrix{T}(I, size(Q))
    end
    if eltype(Q) <: Union{Float32,Float64} && interval isa Union{Float32,Float64,Integer}
        n = size(Q, 1)
        A = Matrix{Float64}(undef, n, n)
        _materialize_scaled!(A, Q, Float64(interval))
        return LinearAlgebra.exp!(A)
    end
    return _matrix_exp_dispatch(interval * Matrix(Q))
end

function _optimal_uniformization_squarings(lam_tot::Float64, n::Int, nnz_q::Int, tol::Float64)
    # Cap per-step lambda so exp(-lambda) >= 3.7e-11 (no Float64 underflow) and K <= 75.
    s_min = lam_tot <= _KOLMOGOROV_UNIF_LAMBDA_CAP ? 0 : ceil(Int, log2(lam_tot / _KOLMOGOROV_UNIF_LAMBDA_CAP))
    s_max = lam_tot <= 0.5 ? 0 : max(s_min, ceil(Int, log2(lam_tot / 0.5)))
    nthreads = max(1, LinearAlgebra.BLAS.get_num_threads())
    nnz_per_row = max(1.0, nnz_q / max(1, n))
    # Approximate cost of one dense BLAS3 dgemm relative to one sparse-by-dense mul!.
    dense_to_sparse = n / (5.0 * nthreads * nnz_per_row)
    best_s = s_min
    best_cost = Inf
    for s in s_min:s_max
        lam = ldexp(lam_tot, -s)
        K = _poisson_truncation(lam, tol)
        cost = K + s * dense_to_sparse
        if cost < best_cost
            best_cost = cost
            best_s = s
        end
    end
    return best_s
end

function _kolmogorov_forward_uniformization(
    Q,
    interval;
    lambda_max::Union{Nothing,Float64}=nothing,
    tol::Float64=_KOLMOGOROV_UNIF_TOL,
    _validated=nothing,
)
    interval isa Union{Float32,Float64,Integer} ||
        throw(ArgumentError("Uniformization requires a real Float32/Float64/Integer interval; got $(typeof(interval)). Use :exp for AD/generic types."))
    dt = Float64(interval)
    (isfinite(dt) && dt >= 0.0) ||
        throw(ArgumentError("Uniformization requires a finite nonnegative interval; got $interval."))
    valid, gamma, is_zero = _validated === nothing ? _validate_ctmc_generator(Q) : _validated
    valid ||
        throw(ArgumentError("Uniformization requires a finite Float32/Float64 (sub-)stochastic CTMC generator (nonpositive diagonals, nonnegative off-diagonals, nonpositive row sums). Use :exp or :auto for general matrices."))
    n = size(Q, 1)
    if dt == 0.0 || is_zero || gamma == 0.0
        return Matrix{Float64}(I, n, n)
    end
    lam_tot = gamma * dt
    isfinite(lam_tot) || return _kolmogorov_forward_exp(Q, dt)
    s = if lambda_max === nothing
        nnz_q = _is_sparse_generator(Q) ? _sparse_nnz_generator(Q) : n * n
        _optimal_uniformization_squarings(lam_tot, n, nnz_q, tol)
    else
        lam_tot <= lambda_max ? 0 : ceil(Int, log2(lam_tot / lambda_max))
    end
    lam = ldexp(lam_tot, -s)
    K = _poisson_truncation(lam, tol)

    P = _build_uniformized_P(Q, inv(gamma))

    w = Vector{Float64}(undef, K + 1)
    w[1] = exp(-lam)
    @inbounds for k in 1:K
        w[k + 1] = w[k] * (lam / k)
    end

    S = Matrix{Float64}(undef, n, n)
    tmp = Matrix{Float64}(undef, n, n)
    if K == 0
        fill!(S, 0.0)
        @inbounds for i in 1:n
            S[i, i] = w[1]
        end
    else
        _materialize_scaled!(S, P, w[K + 1])
        @inbounds for i in 1:n
            S[i, i] += w[K]
        end
        for k in (K - 1):-1:1
            mul!(tmp, S, P)
            @inbounds for i in 1:n
                tmp[i, i] += w[k]
            end
            S, tmp = tmp, S
        end
    end

    for _ in 1:s
        mul!(tmp, S, S)
        S, tmp = tmp, S
    end
    return S
end

"""
    select_kolmogorov_method(Q, interval) -> Symbol

Choose the fastest exact solver for [`kolmogorov_forward`](@ref) on `(Q, interval)` when `method=:auto`:

- Returns `:uniformization` when `Q` is a sparse `Float32`/`Float64` (sub-)stochastic CTMC generator
  with density `< 25%` and `interval >= 0` (sparse uniformization with Horner evaluation and BLAS3
  scaling-and-squaring: `O(N * nnz(Q))` when non-stiff, logarithmic in stiffness, and guaranteed nonnegative).
- Returns `:exp` otherwise (dense matrices, high fill-in `>= 25%`, negative `interval`, non-generator
  matrices, or generic/AD element types such as `ForwardDiff.Dual`), using Higham's scaling-and-squaring
  Padé matrix exponential (`LinearAlgebra.exp!`) or `_matrix_exp_dispatch`.
"""
function select_kolmogorov_method(Q, interval)
    if !(eltype(Q) <: Union{Float32,Float64}) || !(interval isa Union{Float32,Float64,Integer})
        return :exp
    end
    dt = Float64(interval)
    if !(isfinite(dt) && dt >= 0.0)
        return :exp
    end
    n, m = size(Q)
    if n == m && n > 0 && _is_sparse_generator(Q) && _sparse_nnz_generator(Q) < _KOLMOGOROV_SPARSE_DENSITY_THRESHOLD * n * n
        valid, _, _ = _validate_ctmc_generator(Q)
        valid && return :uniformization
    end
    return :exp
end

"""
    kolmogorov_forward_ad(Q, interval, method=:auto, save=false)

Return the solution `exp(interval * Q)` of the Kolmogorov forward equation along the AD path.
Uses `_matrix_exp_dispatch`, which supports `ForwardDiff.Dual` and avoids ODE adjoints for Zygote.

- `Q`: transition rate matrix
- `interval`: interval between frames (total integration time)
"""
function kolmogorov_forward_ad(Q, interval, method=:auto, save=false)
    # For Zygote path, avoid differentiating through ODE adjoints (very high memory use).
    # The exact solution of dU/dt = UQ with U(0)=I is U(t)=exp(tQ).
    # Use `_matrix_exp_dispatch`: `LinearAlgebra.exp`/`exp!` do not support ForwardDiff.Dual.
    Qp = Matrix(Q)
    _matrix_exp_dispatch(interval * Qp)
end

"""
    kolmogorov_forward(Q, interval, method=:auto, save=false)

Solve the Kolmogorov forward equation `dU/dt = U * Q`, `U(0) = I`, to time `interval`.

# Supported `method` values
- `:auto` (default): automatically selects `:uniformization` for sparse (sub-)stochastic CTMC generators
  and `:exp` for dense, non-generator, or AD/generic matrices (see [`select_kolmogorov_method`](@ref)).
- `:uniformization`: sparse uniformization with Horner evaluation and BLAS3 scaling-and-squaring
  (strictly nonnegative, exact to machine precision, logarithmic in stiffness).
- `:exp`: Higham scaling-and-squaring Padé matrix exponential (`LinearAlgebra.exp!` for `Float32`/`Float64`,
  `_matrix_exp_dispatch` for generic/AD types).
- `:tsit5` or any `OrdinaryDiffEq` algorithm (e.g. `Tsit5()`, `Vern7()`, `Rodas5()`): integrates the
  matrix ODE using the in-place `mul!`-based RHS `fkf!`.

For Zygote / ForwardDiff differentiation through the trace HMM likelihood, use [`kolmogorov_forward_ad`](@ref)
or `hmm_stack=HMM_STACK_AD`.

# Arguments
- `Q`: transition rate matrix
- `interval`: interval between frames (total integration time)
- `method`: solver choice (`:auto`, `:uniformization`, `:exp`, `:tsit5`, or an ODE algorithm)
- `save`: passed to `save_everystep` when using an ODE algorithm (default `false`)
"""
function kolmogorov_forward(Q, interval, method=:auto, save=false)
    if method === :auto
        if eltype(Q) <: Union{Float32,Float64} && interval isa Union{Float32,Float64,Integer}
            dt = Float64(interval)
            n, m = size(Q)
            if isfinite(dt) && dt >= 0.0 && n == m && n > 0 && _is_sparse_generator(Q) &&
                    _sparse_nnz_generator(Q) < _KOLMOGOROV_SPARSE_DENSITY_THRESHOLD * n * n
                validated = _validate_ctmc_generator(Q)
                if validated[1]
                    return _kolmogorov_forward_uniformization(Q, dt; _validated=validated)
                end
            end
        end
        return _kolmogorov_forward_exp(Q, interval)
    elseif method === :uniformization
        return _kolmogorov_forward_uniformization(Q, interval)
    elseif method === :exp
        return _kolmogorov_forward_exp(Q, interval)
    elseif method === :tsit5
        return kolmogorov_forward(Q, interval, Tsit5(), save)
    elseif method isa Symbol
        throw(ArgumentError("Unknown Kolmogorov forward method :$method. Expected :auto, :uniformization, :exp, :tsit5, or an OrdinaryDiffEq solver such as Tsit5()."))
    end
    t_end = float(interval)
    tspan = (zero(t_end), t_end)
    u0 = Matrix{float(eltype(Q))}(I, size(Q))
    prob = ODEProblem(fkf!, u0, tspan, Q)
    sol = solve(prob, method, save_everystep=save)
    sol.u[end]
end


"""
    kolmogorov_backward_ad(Q, interval, method=:auto, save=false)

Return the solution `exp(-interval * Q)` of the Kolmogorov backward equation along the AD path.

- `Q`: transition rate matrix
- `interval`: interval between frames (total integration time)
"""
function kolmogorov_backward_ad(Q, interval, method=:auto, save=false)
    Qp = Matrix(Q)
    _matrix_exp_dispatch(-interval * Qp)
end


"""
    kolmogorov_backward(Q, interval, method=:auto, save=false)

Solve the Kolmogorov backward equation `dU/dt = -U * Q`, `U(0) = I`, to time `interval`.
Supports `method` values `:auto` (default, uses matrix exponential), `:exp`, `:tsit5`,
or any `OrdinaryDiffEq` algorithm (using the in-place `mul!`-based RHS `fkb!`).

- `Q`: transition rate matrix
- `interval`: interval between frames (total integration time)
"""
function kolmogorov_backward(Q, interval, method=:auto, save=false)
    if method === :auto || method === :exp
        return _kolmogorov_forward_exp(Q, -interval)
    elseif method === :tsit5
        return kolmogorov_backward(Q, interval, Tsit5(), save)
    elseif method isa Symbol
        throw(ArgumentError("Unknown Kolmogorov backward method :$method. Expected :auto, :exp, :tsit5, or an OrdinaryDiffEq solver such as Tsit5()."))
    end
    t_end = float(interval)
    tspan = (zero(t_end), t_end)
    u0 = Matrix{float(eltype(Q))}(I, size(Q))
    prob = ODEProblem(fkb!, u0, tspan, Q)
    sol = solve(prob, method, save_everystep=save)
    sol.u[end]
end


"""
    prob_Gaussian(par, reporters::Int)

Create a Gaussian distribution for a single reporter count.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters::Int`: Number of reporters

# Returns
- `Normal`: Gaussian distribution with mean = background_mean + reporters * reporter_mean and 
  variance = background_std² + reporters * reporter_std²
"""
function prob_Gaussian(par, reporters::Int)
    Normal(par[1] + reporters * par[3], sqrt(par[2]^2 + reporters * par[4]^2))
end

"""
    ExGaussianNoise(mu, sigma, tau)

Gaussian location `mu`, Gaussian SD `sigma`, and exponential scale `tau`.
The mean is `mu + tau`. Used by `prob_ExGaussian`; `tau=0` is exactly Gaussian.
"""
struct ExGaussianNoise{T<:Real} <: ContinuousUnivariateDistribution
    mu::T
    sigma::T
    tau::T
    function ExGaussianNoise(mu::Real, sigma::Real, tau::Real)
        sigma > 0 || throw(DomainError(sigma, "Gaussian SD must be positive"))
        tau >= 0 || throw(DomainError(tau, "exponential scale must be nonnegative"))
        values = promote(float(mu), float(sigma), float(tau))
        new{typeof(values[1])}(values...)
    end
end

function Distributions.logpdf(d::ExGaussianNoise, x::Real)
    iszero(d.tau) && return logpdf(Normal(d.mu, d.sigma), x)
    isinf(x) && return oftype(x + d.mu, -Inf)
    q = (x - d.mu) / d.sigma
    a = d.sigma / d.tau
    z = q - a
    # erfcx avoids both exponential overflow and cancellation in the left tail
    # and as tau approaches zero. The other branch avoids erfcx of large negatives.
    if z <= 0
        return -log(2 * d.tau) - q*q/2 + log(erfcx(-z / sqrt(2)))
    end
    -log(d.tau) + a*(a/2 - q) + logcdf(Normal(), z)
end
Distributions.pdf(d::ExGaussianNoise, x::Real) = exp(logpdf(d, x))
Statistics.mean(d::ExGaussianNoise) = d.mu + d.tau
Statistics.var(d::ExGaussianNoise) = d.sigma^2 + d.tau^2
Statistics.std(d::ExGaussianNoise) = sqrt(var(d))
Random.rand(rng::AbstractRNG, d::ExGaussianNoise) =
    d.mu + d.sigma * randn(rng) + d.tau * randexp(rng)
Base.minimum(::ExGaussianNoise) = -Inf
Base.maximum(::ExGaussianNoise) = Inf
Distributions.insupport(::ExGaussianNoise, x::Real) = !isnan(x)

function Distributions.logcdf(d::ExGaussianNoise, x::Real)
    iszero(d.tau) && return logcdf(Normal(d.mu, d.sigma), x)
    isinf(x) && return x > 0 ? zero(x + d.mu) : oftype(x + d.mu, -Inf)
    first = logcdf(Normal(d.mu, d.sigma), x)
    second = log(d.tau) + logpdf(d, x)
    first + log(-expm1(min(zero(first), second - first)))
end
Distributions.cdf(d::ExGaussianNoise, x::Real) = exp(logcdf(d, x))

"""
    prob_ExGaussian(par, reporters)

Gaussian reporter signal plus right-skewed exGaussian background. Five noise
parameters: `[background_mean, background_gaussian_sd, reporter_mean,
reporter_sd, background_tail_scale]`. The exponential contribution is centered:
`I = background_mean + n*reporter_mean + Normal(0, sqrt(sigma_bg^2+n*sigma_r^2))
     + Exponential(tau) - tau`.

Mean = `par[1] + n*par[3]`; variance = `par[2]^2 + n*par[4]^2 + par[5]^2`.
`par[2]` is the Gaussian component SD, not the total background SD. `tau=0`
recovers Gaussian emissions; if fitting tau, initialize it strictly positive.
Omit its rate index from both `fittedparam` and individual hierarchy indices to
hold an independently calibrated tail fixed. This does not model temporal noise.
"""
function prob_ExGaussian(par, reporters::Int)
    length(par) == 5 || throw(ArgumentError("exGaussian emissions require five noise parameters"))
    ExGaussianNoise(par[1] + reporters * par[3] - par[5],
        sqrt(par[2]^2 + reporters * par[4]^2), par[5])
end
prob_ExGaussian(par, reporters::AbstractVector) = [prob_ExGaussian(par, n) for n in reporters]
prob_ExGaussian(par, reporters::AbstractVector, N::Integer) =
    [prob_ExGaussian(par, reporters[i]) for i in 1:N]
"""
    prob_Gaussian(par, reporters_per_state, N)

return Gaussian Distribution 
mean = background + number of reporters_per_state * reporter mean
variance = sum of variances of background and reporters_per_state

- `par`: 4 dimemsional vector of mean and std parameters
- `reporters_per_state`: number of reporters per HMM state
-`N`: number of HMM states
"""
function prob_Gaussian(par, reporters_per_state::T, N) where {T<:Vector}
    [prob_Gaussian(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_Gaussian_ad(par, reporters_per_state::T, N) where {T<:Vector}

Create an array of Gaussian distributions using automatic differentiation-friendly approach.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `N`: Number of HMM states

# Returns
- `Vector{Normal}`: Array of Gaussian distributions, one for each state
"""
function prob_Gaussian_ad(par, reporters_per_state::T, N) where {T<:Vector}
    [prob_Gaussian(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_Gaussian(par, reporters_per_state::T) where {T<:Vector}

Create an array of Gaussian distributions for multiple states.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state

# Returns
- `Vector{Normal}`: Array of Gaussian distributions, one for each state
"""
function prob_Gaussian(par, reporters_per_state::T) where {T<:Vector}
    N = length(reporters_per_state)
    prob_Gaussian(par, reporters_per_state, N)
    # d = Array{Distribution{Univariate,Continuous}}(undef, N)
    # for i in 1:N
    #     d[i] = prob_Gaussian(par, reporters_per_state[i])
    # end
    # d
end

function prob_Gaussian_ad(par, reporters_per_state::T) where {T<:Vector}
    N = length(reporters_per_state)
    [prob_Gaussian(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_GaussianMixture(par, reporters::Int)

Create a Gaussian mixture distribution for a single reporter count.

# Arguments
- `par`: 5-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, weight]
- `reporters::Int`: Number of reporters

# Returns
- `MixtureModel`: Gaussian mixture with two components:
  1. Background + reporters: mean = background_mean + reporters * reporter_mean, 
     std = sqrt(background_std² + reporters * reporter_std²)
  2. Background only: mean = background_mean, std = background_std
  Weight of first component = par[5], weight of second component = 1 - par[5]
"""
function prob_GaussianMixture(par, reporters::Int)
    MixtureModel(Normal, [(par[1] + reporters * par[3], sqrt(par[2]^2 + reporters * par[4]^2)), (par[1], par[2])], [par[5], 1 - par[5]])
end

"""
    prob_GaussianMixture(par, reporters_per_state::T, N) where {T<:Vector}

Create an array of Gaussian mixture distributions for multiple states.

# Arguments
- `par`: 5-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, weight]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `N`: Number of HMM states

# Returns
- `Vector{MixtureModel}`: Array of Gaussian mixture distributions, one for each state
"""
function prob_GaussianMixture(par, reporters_per_state::T, N) where {T<:Vector}
    [prob_GaussianMixture(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_GaussianMixture(par, reporters_per_state::T) where {T<:Vector}

Create an array of Gaussian mixture distributions for multiple states.

# Arguments
- `par`: 5-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, weight]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state

# Returns
- `Vector{MixtureModel}`: Array of Gaussian mixture distributions, one for each state
"""
function prob_GaussianMixture(par, reporters_per_state::T) where {T<:Vector}
    N = length(reporters_per_state)
    [prob_GaussianMixture(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_GaussianMixture_6(par, reporters)

Create a Gaussian mixture distribution with 6 parameters for a single reporter count.

# Arguments
- `par`: 7-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, 
         second_mean, second_std, weight]
- `reporters::Int`: Number of reporters

# Returns
- `MixtureModel`: Gaussian mixture with two components:
  1. Background + reporters: mean = background_mean + reporters * reporter_mean, 
     std = sqrt(background_std² + reporters * reporter_std²)
  2. Second component: mean = par[5], std = par[6]
  Weight of first component = par[7], weight of second component = 1 - par[7]
"""
function prob_GaussianMixture_6(par, reporters)
    MixtureModel(Normal, [(par[1] + reporters * par[3], sqrt(par[2]^2 + reporters * par[4]^2)), (par[5], par[6])], [par[7], 1 - par[7]])
end

"""
    prob_GaussianMixture_6(par, reporters_per_state, N)

Create an array of Gaussian mixture distributions with 6 parameters for multiple states.

# Arguments
- `par`: 7-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, 
         second_mean, second_std, weight]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `N`: Number of HMM states

# Returns
- `Vector{MixtureModel}`: Array of Gaussian mixture distributions, one for each state
"""
function prob_GaussianMixture_6(par, reporters_per_state, N)
    [prob_GaussianMixture_6(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_GaussianMixture_6(par, reporters_per_state::T) where {T<:Vector}

Create an array of Gaussian mixture distributions with 6 parameters for multiple states.

# Arguments
- `par`: 7-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std, 
         second_mean, second_std, weight]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state

# Returns
- `Vector{MixtureModel}`: Array of Gaussian mixture distributions, one for each state
"""
function prob_GaussianMixture_6(par, reporters_per_state::T) where {T<:Vector}
    N = length(reporters_per_state)
    [prob_GaussianMixture_6(par, reporters_per_state[i]) for i in 1:N]
end


"""
    prob_Gaussian_ind(par, reporters::Int)

Create an independent Gaussian distribution for a single reporter count.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters::Int`: Number of reporters

# Returns
- `Normal`: Gaussian distribution
  If reporters > 0: mean = reporters * reporter_mean, std = sqrt(reporters) * reporter_std
  If reporters = 0: mean = background_mean, std = background_std
"""
function prob_Gaussian_ind(par, reporters::Int)
    if reporters > 0
        return Normal(reporters * par[3], sqrt(reporters) * par[4])
    else
        return Normal(par[1], par[2])
    end
end

"""
    prob_Gaussian_ind(par, reporters_per_state, N)

Create an array of independent Gaussian distributions for multiple states.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `N`: Number of HMM states

# Returns
- `Vector{Normal}`: Array of Gaussian distributions, one for each state
  If reporters > 0: mean = reporters * reporter_mean, std = sqrt(reporters) * reporter_std
  If reporters = 0: mean = background_mean, std = background_std
"""
function prob_Gaussian_ind(par, reporters_per_state, N)
    [prob_Gaussian_ind(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_Gaussian_ind(par, reporters_per_state::T) where {T<:Vector}

Create an array of independent Gaussian distributions for multiple states.

# Arguments
- `par`: 4-dimensional vector of parameters [background_mean, background_std, reporter_mean, reporter_std]
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state

# Returns
- `Vector{Normal}`: Array of Gaussian distributions, one for each state
  If reporters > 0: mean = reporters * reporter_mean, std = sqrt(reporters) * reporter_std
  If reporters = 0: mean = background_mean, std = background_std
"""
function prob_Gaussian_ind(par, reporters_per_state::T) where {T<:Vector}
    N = length(reporters_per_state)
    [prob_Gaussian_ind(par, reporters_per_state[i]) for i in 1:N]
end

"""
    prob_Gaussian_grid(par, reporters_per_state, Nstate, Ngrid, f::Function=kronecker_delta)

Generates a 3D array of Normal distributions based on the given parameters and reporters per state.

# Arguments
- `par`: Parameters for the Gaussian distribution.
- `reporters_per_state`: Number of reporters per state.
- `Nstate`: Number of states.
- `Ngrid`: Number of positions.
- `f::Function`: Function to use for Kronecker delta (default is `kronecker_delta`).

# Returns
- `Array{Distribution{Univariate,Continuous}}`: A 3D array of Normal distributions.
"""
function prob_Gaussian_grid(par, reporters_per_state, Nstate::Int, Ngrid::Int, f::Function=kronecker_delta)
    d = Array{Distribution{Univariate,Continuous}}(undef, Nstate, Ngrid, Ngrid)
    for l in 1:Nstate
        for k in 1:Ngrid
            for j in 1:Ngrid
                σ = sqrt(par[2]^2 + reporters_per_state[j] * par[4]^2 * f(k, l))
                d[j, k, l] = Normal(par[1] + reporters_per_state[j] * par[3] * f(k, l), σ)
            end
        end
    end
    return d
end

function prob_Gaussian_grid(par, reporters_per_state, N::Tuple, f::Function=kronecker_delta)
    Nstate, Ngrid = N
    prob_Gaussian_grid(par, reporters_per_state, Nstate, Ngrid, f)
end

function prob_Gaussian_grid(par, reporters_per_state, Ngrid::Int, f::Function=kronecker_delta)
    Nstate = length(reporters_per_state)
    prob_Gaussian_grid(par, reporters_per_state, Nstate, Ngrid, f)
end

"""
    make_ap(r, interval, components, method)

Return computed discrete HMM transition probability matrix a and equilibrium state probability p0
a is computed by numerically integrating Kolmogorov Forward equation for the underlying stochastic continuous time Markov process behind the GRSM model
p0 is left nullspace of transition rate matrix Q (right nullspace of Q')

Arguments:
- `r`: transition rates
- `interval`: time interval between intensity observations (frame interval)
- `components`: T matrix components

Qtr is the transpose of the Markov process transition rate matrix Q

"""

# function make_ap(rates, interval, components::TComponents, method=Tsit5())
#     Qtr = make_mat_T(components, rates) ##  transpose of the Markov process transition rate matrix Q
#     kolmogorov_forward(Qtr', interval, method), normalized_nullspace(Qtr)
# end

function make_ap(rates::Vector, interval, components::TComponents, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    Qtr = make_mat_T(components, rates) ##  transpose of the Markov process transition rate matrix Q
    kolmogorov_forward_fn(Qtr', interval, method), steady_state_vector(Qtr; solver=steady_state_solver)
end

function make_ap(rates, couplingStrength, interval, components::TCoupledComponents, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    Qtr = make_mat_TC(components, rates, couplingStrength)
    kolmogorov_forward_fn(Qtr', interval, method), steady_state_vector(Qtr; solver=steady_state_solver)
end

function make_ap(rates, coupling_rates, interval, components::TCoupledFullComponents, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    Qtr = make_mat_TC(components, rates, coupling_rates)
    kolmogorov_forward_fn(Qtr', interval, method), steady_state_vector(Qtr; solver=steady_state_solver)
end

function make_ap(r::Tuple{<:Vector}, interval, components::TComponents, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    r, couplingStrength = r
    Qtr = make_mat_TC(components, r, couplingStrength)
    kolmogorov_forward_fn(Qtr', interval, method), steady_state_vector(Qtr; solver=steady_state_solver)
end

function make_ap(rates, couplingStrength, interval, components::TForcedComponents, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    r = set_rates_forced(rates,couplingStrength,components)
    Q = [make_mat_T(components, r[i]) for i in 1:2]
    a = [kolmogorov_forward_fn(Qtr', interval, method) for Qtr in Q]
    p0 = [steady_state_vector(Qtr; solver=steady_state_solver) for Qtr in Q]
    return a, p0
end

function set_rates_forced(rates, couplingStrength, components::TForcedComponents)
    r = [deepcopy(rates) for _ in 1:2]  # Create two independent copies
    r[2][components.targets[2]] *= (1. + couplingStrength[1])
    return r
end

"""
    make_ap(r, interval, elementsT::Vector, N)

Arguments:
- `r`: transition rates
- `interval`: time interval between intensity observations (frame interval)
- `elementsT`: vector of T matrix elements
- `N`: number of HMM states

"""
function make_ap(r, interval, elementsT::Vector, N, method=:auto; steady_state_solver::Symbol=:default, kolmogorov_forward_fn=kolmogorov_forward)
    Qtr = make_mat(elementsT, r, N) ##  transpose of the Markov process transition rate matrix Q
    kolmogorov_forward_fn(Qtr', interval, method), steady_state_vector(Qtr; solver=steady_state_solver)
end
"""
    make_logap(r, transitions, interval, G)

return log of a and p0
"""
function make_logap(r, interval, elementsT, N)
    a, p0 = make_ap(r, interval, elementsT, N)
    log.(max.(a, 0)), log.(max.(p0, 0))
end

"""
    make_a_grid(param, Ngrid)

Create a grid transition probability matrix using Gaussian kernel.

# Arguments
- `param`: Standard deviation parameter for the Gaussian kernel
- `Ngrid`: Number of grid points

# Returns
- `Matrix{Float64}`: Normalized transition probability matrix where each row sums to 1
  The transition probability from position i to j is proportional to exp(-distance(i,j)²/(2*param²))
"""
function make_a_grid(param, Ngrid)
    as = zeros(Ngrid, Ngrid)
    # d = zeros(Ngrid, Ngrid)
    for j in 1:Ngrid
        for i in 1:Ngrid
            as[i, j] = exp(-grid_distance(i, j, round(Int, sqrt(Ngrid)))^2 / (2 * param^2))
            # d[i, j] = grid_distance(i, j, div(Ngrid, 2))
        end
    end
    as ./ sum(as, dims=2)
end

function make_a_grid(parN)
    par, Ngrid = parN
    make_a_grid(par, Ngrid)
end


"""
    set_d_background(noiseparams, sigma2, reporters_per_state, probfn, N)

Create emission distributions with additional background noise variance.

# Arguments
- `noiseparams`: Vector of noise parameters [background_mean, background_std, reporter_mean, reporter_std, ...]
- `sigma2`: Additional variance to add to background noise
- `reporters_per_state`: Number of reporters per HMM state
- `probfn`: Function to create probability distributions
- `N`: Number of HMM states

# Returns
- `Vector{Distribution}`: Array of emission distributions with modified background variance
  The background standard deviation is modified as sqrt(background_std² + sigma2²)
"""
function set_d_background(noiseparams, sigma2, reporters_per_state, probfn, N)
    n = copy(noiseparams)
    n[2] = sqrt(n[2]^2 + sigma2^2)
    probfn(n, reporters_per_state, N)
end

function set_d_background(noiseparams, sigma2::Matrix, reporters_per_state, probfn, N)
    n = copy(noiseparams)
    n[2] = sqrt(n[2]^2 + sigma2[1,2]^2)
    probfn(n, reporters_per_state, N)
end

"""
    set_d(noiseparams, reporters_per_state, probfn, N)

Create emission distributions for HMM states.

# Arguments
- `noiseparams`: Vector of noise parameters
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `probfn::Function`: Function to create probability distributions
- `N::Int`: Number of HMM states

# Returns
- `Vector{Distribution}`: Array of emission distributions, one for each state
"""
function set_d(noiseparams, reporters_per_state::Vector{Int}, probfn::T, N::Int) where {T<:Function}
    probfn(noiseparams, reporters_per_state, N)
end

function set_d(noiseparams::Vector{T}, reporters_per_state::Vector{Vector{Int}}, probfn::Vector, N::Int) where {T<:AbstractVector}
    [probfn[i](noiseparams[i], reporters_per_state[i], N) for i in eachindex(noiseparams)]
end

function set_d_ad(noiseparams::Vector{T}, reporters_per_state::Vector{Vector{Int}}, probfn::Vector, N::Int) where {T<:AbstractVector}
    [probfn[i](noiseparams[i], reporters_per_state[i], N) for i in eachindex(noiseparams)]
end


"""
    set_d(noiseparams, reporter, N)

Create emission distributions using HMMReporter structure.

# Arguments
- `noiseparams`: Vector of noise parameters
- `reporter::HMMReporter`: Reporter structure containing per_state and probfn
- `N::Int`: Number of HMM states

# Returns
- `Vector{Distribution}`: Array of emission distributions, one for each state
"""
function set_d(noiseparams, reporter::HMMReporter, N::Int)
    set_d(noiseparams, reporter.per_state, reporter.probfn, N)
end

function set_d(noiseparams, reporter::Vector{HMMReporter}, N::Int)
    ps = [r.per_state for r in reporter]
    pf = [r.probfn for r in reporter]
    set_d(noiseparams, ps, pf, N)
end



"""
    set_d(noiseparams, reporters_per_state, probfn)

Create emission distributions for HMM states (auto-determine N).

# Arguments
- `noiseparams`: Vector of noise parameters
- `reporters_per_state::Vector{Int}`: Number of reporters per HMM state
- `probfn::Function`: Function to create probability distributions

# Returns
- `Vector{Distribution}`: Array of emission distributions, one for each state
"""
function set_d(noiseparams, reporters_per_state::Vector{Int}, probfn::T) where {T<:Function}
    probfn(noiseparams, reporters_per_state)
end

function set_d(noiseparams::Vector{T1}, reporters_per_state::Vector{Vector{Int}}, probfn::Vector{T2}) where {T1<:AbstractVector, T2<:Function}
    map(eachindex(noiseparams)) do i
        if isempty(noiseparams[i])
            # Hidden/unobserved units can carry zero emission/noise parameters.
            # Use near-deterministic emissions as a safe fallback so coupled-full
            # prediction paths don't fail on empty parameter vectors.
            [Normal(Float64(r), 1e-9) for r in reporters_per_state[i]]
        else
            probfn[i](noiseparams[i], reporters_per_state[i])
        end
    end
end

function set_d_ad(noiseparams::Vector{T1}, reporters_per_state::Vector{Vector{Int}}, probfn::Vector{T2}) where {T1<:AbstractVector, T2<:Function}
    map(eachindex(noiseparams)) do i
        if isempty(noiseparams[i])
            [Normal(Float64(r), 1e-9) for r in reporters_per_state[i]]
        else
            probfn[i](noiseparams[i], reporters_per_state[i])
        end
    end
end

"""
    set_d(noiseparams, reporter)

Create emission distributions using HMMReporter structure (auto-determine N).

# Arguments
- `noiseparams`: Vector of noise parameters
- `reporter::HMMReporter`: Reporter structure containing per_state and probfn

# Returns
- `Vector{Distribution}`: Array of emission distributions, one for each state
"""
function set_d(noiseparams, reporter::HMMReporter)
    set_d(noiseparams, reporter.per_state, reporter.probfn)
end

function set_d(noiseparams, reporter::Vector{HMMReporter})
    ps = [r.per_state for r in reporter]
    pf = [r.probfn for r in reporter]
    set_d(noiseparams, ps, pf)
end


"""
    set_b(trace, d)

Create emission probability matrix from observations and distributions.

# Arguments
- `trace::Vector`: Vector of observations
- `d::Vector{Distribution}`: Array of emission distributions, one for each state

# Returns
- `Matrix{Float64}`: Emission probability matrix b[j,t] = P(observation_t | state_j)
"""
function set_b(trace::Vector, d::Vector{T}) where {T<:Distribution}
    N = length(d)
    b = Matrix{Float64}(undef, N, length(trace))
    @inbounds for (t, obs) in enumerate(trace)
        for j in 1:N
            b[j, t] = pdf(d[j], obs)
        end
    end
    return b
end

function set_b(trace::Matrix, d::Tuple)
    [trace[:,1], set_b(trace[:,2], d[2])]
end

function set_b_ad(trace::Matrix, d::Tuple)
    [trace[:,1], set_b_ad(trace[:,2], d[2])]
end

function set_b_ad(trace::Vector, d::Vector{T}) where {T<:Distribution}
    N = length(d)
    Tlen = length(trace)
    [pdf(d[j], trace[t]) for j in 1:N, t in 1:Tlen]
end

function set_b(trace, d::Vector{T}) where {T<:Vector}
    N = length(d[1])
    b = ones(N, size(trace, 1))
    t = 1
    @inbounds for obs in eachrow(trace)
        for i in eachindex(d)
            for j in 1:N
                b[j, t] *= pdf(d[i][j], obs[i])
            end
        end
        t += 1
    end
    return b
end

function set_b_ad(trace, d::Vector{T}) where {T<:Vector}
    N = length(d[1])
    Tlen = size(trace, 1)
    [prod(pdf(d[i][j], trace[t, i]) for i in eachindex(d)) for j in 1:N, t in 1:Tlen]
end

function set_b(trace, d::Array{T,3}) where {T<:Distribution}
    Nstate, Ngrid, _ = size(d)
    b = ones(Nstate, Ngrid, size(trace, 2))
    t = 1
    @inbounds for obs in eachcol(trace)
        for l in 1:Ngrid
            for k in 1:Ngrid
                for j in 1:Nstate
                    b[j, k, t] *= pdf(d[j, k, l], obs[l])
                end
            end
        end
        t += 1
    end
    return b
end

function set_b_ad(trace, d::Array{T,3}) where {T<:Distribution}
    Nstate, Ngrid, _ = size(d)
    Tlen = size(trace, 2)
    [prod(pdf(d[j, k, l], trace[l, t]) for l in 1:Ngrid) for j in 1:Nstate, k in 1:Ngrid, t in 1:Tlen]
end

"""
    _set_b_emission(trace, d, hmm_stack)

Emission matrix `b` for HMM forward: [`set_b`](@ref) on [`HMM_STACK_MH`](@ref), non-mutating [`set_b_ad`](@ref) on [`HMM_STACK_AD`](@ref) (Zygote).
"""
function _set_b_emission(trace, d, hmm_stack::Symbol)
    if hmm_stack === HMM_STACK_MH || hmm_stack === :batched
        return set_b(trace, d)
    elseif hmm_stack === HMM_STACK_AD
        return _set_b_emission_ad(trace, d)
    else
        throw(ArgumentError("hmm_stack must be HMM_STACK_MH or HMM_STACK_AD, got $(repr(hmm_stack))"))
    end
end

function _set_b_emission_ad(trace::Vector, d::Vector{<:Distribution})
    set_b_ad(trace, d)
end
function _set_b_emission_ad(trace, d::Vector{T}) where {T<:Vector}
    set_b_ad(trace, d)
end
function _set_b_emission_ad(trace::Matrix, d::Tuple)
    set_b_ad(trace, d)
end
function _set_b_emission_ad(trace, d::Array{<:Distribution,3})
    set_b_ad(trace, d)
end
function _set_b_emission_ad(trace, d)
    error("AD stack: unsupported emission `(trace, d)` type; extend `_set_b_emission_ad` or use `HMM_STACK_MH`.")
end

"""
    set_b(trace, d, N)

"""
function set_b(trace::Vector, d::Vector, N)
    b = Matrix{Float64}(undef, N, length(trace))
    @inbounds for (t, obs) in enumerate(trace)
        for j in 1:N
            b[j, t] = pdf(d[j], obs)
        end
    end
    return b
end

function set_b(trace, d::Vector{T}, N) where {T<:Vector}
    b = ones(N, size(trace, 1))
    t = 1
    @inbounds for obs in eachrow(trace)
        for j in 1:N
            for i in eachindex(d)
                b[j, t] *= pdf(d[i][j], obs[i])
            end
        end
        t += 1
    end
    return b
end

function set_b(trace, d, Nstate, Ngrid)
    b = ones(Nstate, Ngrid, size(trace, 2))
    t = 1
    @inbounds for obs in eachcol(trace)
        for l in 1:Ngrid
            for k in 1:Ngrid
                for j in 1:Nstate
                    b[j, k, t] *= pdf(d[j, k, l], obs[l])
                end
            end
        end
        t += 1
    end
    return b
end

function set_b(trace, d, N::Tuple)
    Nstate, Ngrid = N
    set_b(trace, d, Nstate, Ngrid)
end

"""
    set_b(trace, params, reporters_per_state, probfn, N)

TBW
"""

function set_b(trace, params, reporters_per_state, probfn, N)
    d = set_d(params, reporters_per_state, probfn, N)
    set_b(trace, d, N)
end

function set_b(trace, params, reporters_per_state::Vector{Int}, probfn::T, N::Int) where {T<:Function}
    d = probfn(params, reporters_per_state, N)
    b = Matrix{Float64}(undef, N, length(trace))
    t = 1
    @inbounds for obs in trace
        for j in 1:N
            b[j, t] = pdf(d[j], obs)
        end
        t += 1
    end
    return b
end

function set_b(trace, params, reporters_per_state, probfn, N::Tuple)
    Nstate, Ngrid = N
    d = probfn(params, reporters_per_state, Nstate, Ngrid)
    set_b(trace, d, Nstate, Ngrid)
end


"""
    set_logb(trace, params, reporters_per_state, probfn=prob_Gaussian)

    returns log of matrix b
"""
function set_logb(trace, params, reporters_per_state, probfn::Function, N)
    # N = length(reporters_per_state)
    d = probfn(params, reporters_per_state, N)
    logb = Matrix{Float64}(undef, N, length(trace))
    t = 1
    @inbounds for obs in trace
        for j in 1:N
            logb[j, t] = logpdf(d[j], obs)
        end
        t += 1
    end
    return logb
end

function set_logb_coupled_inplace(trace, params, reporter, N)
    d = Vector[]
    for i in eachindex(params)
        rep = reporter[i]
        push!(d, rep.probfn(params[i], rep.per_state, N))
    end
    logb = zeros(N, size(trace, 1))
    t = 1
    @inbounds for obs in eachrow(trace)
        for j in 1:N
            for i in eachindex(d)
                logb[j, t] += logpdf(d[i][j], obs[i])
            end
        end
        t += 1
    end
    return logb
end

"""
    set_logb_coupled(trace, params, reporter, N)

    returns log of matrix b
"""
function set_logb_coupled(trace, params, reporter, N)
    # Build d as a vector of matrices, one for each param/reporter
    d = [reporter[i].probfn(params[i], reporter[i].per_state, N) for i in eachindex(params)]
    # Compute logb as a matrix using comprehensions
    logb = [sum(logpdf(d[i][j, 1], obs[i]) for i in eachindex(d)) for j in 1:N, obs in eachrow(trace)]
    return logb
end

function set_b_background_inplace(obs, d::Vector{<:Distribution})
    b = Array{Float64}(undef, size(d))
    for j in CartesianIndices(d)
        b[j] = pdf(d[j], obs)
    end
    return reshape(b, :, 1)
end

function set_b_background_inplace(obs, d::Vector{<:Vector}, k::Int, N)
    b = ones(N)
    for j in 1:N
        b[j] *= pdf(d[k][j], obs)
    end
    return reshape(b, :, 1)
end

function set_b_background(obs, d::Vector{<:Distribution})
    b = [pdf(dj, obs) for dj in d]
    return reshape(b, :, 1)
end

function set_b_background(obs, d::Vector{<:Vector}, k::Int, N)
    b = [pdf(d[k][j], obs) for j in 1:N]
    return reshape(b, :, 1)
end

"""
    forward_inner_operation!(α, a, b::Vector, i, j, t)

Update forward variable α[j,t] using the forward algorithm recursion.

# Arguments
- `α`: Forward variable matrix
- `a::Matrix`: Transition probability matrix
- `b::Vector`: Emission probabilities for current observation
- `i, j`: State indices
- `t`: Time index

# Details
Performs the update: α[j,t] += α[i,t-1] * a[i,j] * b[j]
This is the core operation in the forward algorithm recursion.
"""
function forward_inner_operation!(α, a::Matrix, b::Vector, i, j, t)
    @inbounds α[j, t] += α[i, t-1] * a[i, j] * b[j]
end

function forward_inner_operation_ad(α, a, b::Vector, i, j, t)
    α_new = similar(α)
    α_new[j, t] += α[i, t-1] * a[i, j] * b[j]
    return α_new
end

function forward_inner_operation!(α, a::Matrix, b::Matrix, i, j, t)
    @inbounds α[j, t] += α[i, t-1] * a[i, j] * b[j, t]
end

function forward_inner_operation_ad(α, a::Matrix, b::Matrix, i, j, t)
    α_new = similar(α)
    α_new[j, t] += α[i, t-1] * a[i, j] * b[j, t]
    return α_new
end

function forward_inner_operation!(α, a::Vector{T1}, b::Vector{T2}, i, j, t) where {T1 <: AbstractArray, T2 <: AbstractArray}
    if ~b[1][j]
        forward_inner_operation!(α, a[1], b[2], i, j, t)
    else
        forward_inner_operation!(α, a[2], b[2], i, j, t)
    end
end


"""
forward(a, b, p0, N, T)

returns forward variable α, and scaling parameter array C using scaled forward algorithm
α[i,t] = P(O1,...,OT,qT=Si,λ)
Ct = Prod_t 1/∑_i α[i,t]

# """
function forward(a, b, p0, N, T)
    # if CUDA.functional() && (N * N * T > 1000)
    #     return forward_gpu(a, b, p0, N, T)
    # else
    α = zeros(N, T)
    C = Vector{Float64}(undef, T)
    @views α[:, 1] .= p0 .* b[:, 1]
    C[1] = 1 / max(sum(@view α[:, 1]), eps(Float64))
    @views α[:, 1] .*= C[1]
    @inbounds for t in 2:T
        for j in 1:N
            for i in 1:N
                forward_inner_operation!(α, a, b, i, j, t)
            end
        end
        C[t] = 1 / max(sum(@view α[:, t]), eps(Float64))
        @views α[:, t] .*= C[t]
    end
    return α, C
    # end
end

function forward(a::Vector{T1}, b::Vector{T2}, p0, N, T) where {T1 <: AbstractArray, T2 <: AbstractArray}
    # if CUDA.functional() && (N * N * T > 1000)
    #     return forward_gpu(a, b, p0, N, T)
    # else
    α = zeros(N, T)
    C = Vector{Float64}(undef, T)
    if ~b[1][1]
        @views α[:, 1] .= p0[1] .* b[2][:, 1]
    else
        @views α[:, 1] .= p0[2] .* b[2][:, 1]
    end
    C[1] = 1 / max(sum(@view α[:, 1]), eps(Float64))
    @views α[:, 1] .*= C[1]
    @inbounds for t in 2:T
        for j in 1:N
            for i in 1:N
                forward_inner_operation!(α, a, b, i, j, t)
            end
        end
        C[t] = 1 / max(sum(@view α[:, t]), eps(Float64))
        @views α[:, t] .*= C[t]
    end
    return α, C
    # end
end

function forward(a::Vector{T1}, b::Vector{T2}, p0) where {T1 <: AbstractArray, T2 <: AbstractArray}
    N, T = size(b[2])
    forward(a, b, p0, N, T)
end

function forward_ad_step(α_prev::AbstractVector, a::AbstractMatrix, b, N::Int, ϵ, t::Int)
    bt = @view b[:, t]
    α_new = (transpose(a) * α_prev) .* bt
    st = sum(α_new)
    if iszero(st)
        α_new = fill(one(st) / N, N)
        st = one(st)
    end
    c = inv(max(st, ϵ))
    α_new = α_new .* c
    return α_new, c
end

function _forward_ad_segment(α_prev, a, b, N, ϵ, rng::UnitRange{Int})
    # No push!/append! — Zygote cannot differentiate in-place accumulation here.
    t = first(rng)
    α, c = forward_ad_step(α_prev, a, b, N, ϵ, t)
    if first(rng) == last(rng)
        return ([α], [c]), α
    end
    rng_rest = (t + 1):last(rng)
    (αs_rest, cs_rest), α_last = _forward_ad_segment(α, a, b, N, ϵ, rng_rest)
    return (vcat([α], αs_rest), vcat([c], cs_rest)), α_last
end

function forward_ad_checkpointed(a::Matrix, b, p0, N, T, chunk::Int)
    Tϵ = promote_type(eltype(a), eltype(b), eltype(p0))
    ϵ = eps(Tϵ)
    b = max.(b, ϵ)
    α1 = p0 .* b[:, 1]
    s1 = sum(α1)
    if iszero(s1)
        α1 = fill(one(s1) / N, N)
        s1 = one(s1)
    end
    c1 = inv(s1)
    α1 = α1 .* c1
    α_acc = [α1]
    c_acc = typeof(c1)[c1]
    α_prev = α1
    t = 2
    while t <= T
        t_end = min(T, t + chunk - 1)
        rng = t:t_end
        (α_part, c_part), α_prev = checkpointed(_forward_ad_segment, α_prev, a, b, N, ϵ, rng)
        # vcat (not append!) so Zygote can reverse through checkpointed chunks
        α_acc = vcat(α_acc, α_part)
        c_acc = vcat(c_acc, c_part)
        t = t_end + 1
    end
    α = hcat(α_acc...)
    return α, c_acc
end

function forward_ad(a::Matrix, b, p0, N, T)
    # Type-generic floors/scales so ForwardDiff (Dual) and other reals work through the HMM forward pass.
    Tϵ = promote_type(eltype(a), eltype(b), eltype(p0))
    ϵ = eps(Tϵ)
    b = max.(b, ϵ)
    function step(α_prev, t)
        forward_ad_step(α_prev, a, b, N, ϵ, t)
    end
    # Initial step
    α1 = p0 .* b[:, 1]
    s1 = sum(α1)
    if iszero(s1)
        α1 = fill(one(s1) / N, N)
        s1 = one(s1)
    end
    c1 = inv(s1)
    α1 = α1 .* c1

    # Recurrence using foldl to avoid mutation
    function recur((αs, cs, α_prev), t)
        α_new, c = step(α_prev, t)
        (vcat(αs, [α_new]), vcat(cs, [c]), α_new)
    end
    αs, cs, _ = foldl(recur, 2:T; init=([α1], [c1], α1))
    α = hcat(αs...)
    return α, cs
end

function _forward_ad_loglik_segment(α_prev, a, b, N, ϵ, rng::UnitRange{Int})
    t = first(rng)
    α, c = forward_ad_step(α_prev, a, b, N, ϵ, t)
    ℓ = -log(c)
    if first(rng) == last(rng)
        return ℓ, α
    end
    ℓ_rest, α_last = _forward_ad_loglik_segment(α, a, b, N, ϵ, (t + 1):last(rng))
    return ℓ + ℓ_rest, α_last
end

function _forward_ad_loglik(a::Matrix, b, p0, N, T)
    Tϵ = promote_type(eltype(a), eltype(b), eltype(p0))
    ϵ = eps(Tϵ)
    b = max.(b, ϵ)
    α1 = p0 .* b[:, 1]
    s1 = sum(α1)
    if iszero(s1)
        α1 = fill(one(s1) / N, N)
        s1 = one(s1)
    end
    c1 = inv(max(s1, ϵ))
    α_prev = α1 .* c1
    ℓ = -log(c1)
    ck = hmm_zygote_checkpoint_steps()
    if _use_hmm_checkpoint(ck, T)
        t = 2
        while t <= T
            t_end = min(T, t + ck - 1)
            ℓ_part, α_prev = checkpointed(_forward_ad_loglik_segment, α_prev, a, b, N, ϵ, t:t_end)
            ℓ += ℓ_part
            t = t_end + 1
        end
    else
        for t in 2:T
            α_prev, c = forward_ad_step(α_prev, a, b, N, ϵ, t)
            ℓ += -log(c)
        end
    end
    return ℓ
end

"""
    forward(a, b, p0)

Compute forward variables using scaled forward algorithm (auto-determine dimensions).

# Arguments
- `a::Matrix`: Transition probability matrix
- `b::Matrix`: Emission probability matrix
- `p0`: Initial state distribution

# Returns
- `Tuple{Matrix{Float64}, Vector{Float64}}`: (α, C) where α is the forward variable matrix and C is the scaling parameter array
"""
function forward(a::Matrix, b::Matrix, p0)
    N, T = size(b)
    forward(a, b, p0, N, T)
end

function forward(atuple::Tuple, b::Array, p0)
    a, a_grid = atuple
    forward_grid(a, a_grid, b, p0)
end

"""
    forward_gpu(a::Matrix{Float64}, b::Matrix{Float64}, p0::Vector{Float64}, N::Int64, T::Int64)

GPU-accelerated version of the forward algorithm.
Returns the forward variable α and scaling parameter array C.
"""
# function forward_gpu(a::Matrix{Float64}, b::Matrix{Float64}, p0::Vector{Float64}, N::Int64, T::Int64)
#     # Move data to GPU
#     a_gpu = CuArray(a)
#     b_gpu = CuArray(b)
#     p0_gpu = CuArray(p0)

#     # Allocate GPU arrays for α and C
#     α_gpu = CUDA.zeros(Float64, N, T)
#     C_gpu = CUDA.zeros(Float64, T)

#     # Initialize first time step
#     # Use proper GPU array operations instead of scalar indexing
#     α_gpu[:, 1] .= p0_gpu .* b_gpu[:, 1]

#     # Use CUDA.@allowscalar for operations that require scalar indexing
#     CUDA.@allowscalar C_gpu[1] = 1 / sum(α_gpu[:, 1])
#     CUDA.@allowscalar α_gpu[:, 1] *= C_gpu[1]

#     # Compute forward probabilities using matrix multiplication on GPU
#     for t in 2:T
#         # Use proper GPU array operations
#         α_gpu[:, t] .= (a_gpu * α_gpu[:, t-1]) .* b_gpu[:, t]

#         # Use CUDA.@allowscalar for operations that require scalar indexing
#         CUDA.@allowscalar C_gpu[t] = 1 / sum(α_gpu[:, t])
#         CUDA.@allowscalar α_gpu[:, t] *= C_gpu[t]
#     end

#     # Return results back to CPU
#     return Array(α_gpu), Array(C_gpu)
# end

"""
    forward_grid(a, a_grid, b, p0, Nstate, Ngrid, T)

Compute forward variables for grid-based HMM using scaled forward algorithm.

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix of size (Nstate, Ngrid, T)
- `p0`: Initial state distribution
- `Nstate`: Number of states
- `Ngrid`: Number of grid points
- `T`: Number of time steps

# Returns
- `Tuple{Array{Float64,3}, Vector{Float64}}`: (α, C) where α is the forward variable array of size (Nstate, Ngrid, T) and C is the scaling parameter array
"""
function forward_grid(a, a_grid, b, p0, Nstate, Ngrid, T)
    # if CUDA.functional() && (Nstate * Nstate * Ngrid * Ngrid * T > 1000)
    #     return forward_grid_gpu(a, a_grid, b, p0, Nstate, Ngrid, T)
    # else
    α = zeros(Nstate, Ngrid, T)
    C = Vector{Float64}(undef, T)
    α[:, :, 1] = p0 .* b[:, :, 1]
    C[1] = 1 / sum(α[:, :, 1])
    α[:, :, 1] *= C[1]
    @inbounds for t in 2:T
        for l in 1:Ngrid, k in 1:Nstate
            for j in 1:Ngrid, i in 1:Nstate
                α[i, j, t] += α[k, l, t-1] * a[k, i] * a_grid[l, j] * b[i, j, t]
            end
        end
        C[t] = 1 / sum(α[:, :, t])
        α[:, :, t] *= C[t]
    end
    return α, C
    # end
end

"""
    forward_grid_ad(a, a_grid, b, p0, Nstate, Ngrid, T)

Compute forward variables for grid-based HMM using automatic differentiation-friendly approach.

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix of size (Nstate, Ngrid, T)
- `p0`: Initial state distribution
- `Nstate`: Number of states
- `Ngrid`: Number of grid points
- `T`: Number of time steps

# Returns
- `Tuple{Array{Float64,3}, Vector{Float64}}`: (α, C) where α is the forward variable array and C is the scaling parameter array
"""
function forward_grid_ad_step(α_prev, a, a_grid, b, Nstate::Int, Ngrid::Int, t::Int)
    bt = @view b[:, :, t]
    α_new = (transpose(a) * α_prev * a_grid) .* bt
    st = sum(α_new)
    c = 1 / st
    α_new = α_new .* c
    return α_new, c
end

function _forward_grid_segment(α_prev, a, a_grid, b, Nstate::Int, Ngrid::Int, rng::UnitRange{Int})
    αs = typeof(α_prev)[]
    cs = []
    α = α_prev
    for t in rng
        α, c = forward_grid_ad_step(α, a, a_grid, b, Nstate, Ngrid, t)
        push!(αs, α)
        push!(cs, c)
    end
    return (αs, cs), α
end

function forward_grid_ad_checkpointed(a, a_grid, b, p0, Nstate::Int, Ngrid::Int, T::Int, chunk::Int)
    α1 = p0 .* b[:, :, 1]
    s1 = sum(α1)
    c1 = 1 / s1
    α1 = α1 .* c1
    α_acc = [α1]
    c_acc = typeof(c1)[c1]
    α_prev = α1
    t = 2
    while t <= T
        t_end = min(T, t + chunk - 1)
        rng = t:t_end
        (α_part, c_part), α_prev = checkpointed(_forward_grid_segment, α_prev, a, a_grid, b, Nstate, Ngrid, rng)
        append!(α_acc, α_part)
        append!(c_acc, c_part)
        t = t_end + 1
    end
    α = cat(α_acc...; dims=3)
    return α, c_acc
end

function forward_grid_ad(a, a_grid, b, p0, Nstate, Ngrid, T)
    α1 = p0 .* b[:, :, 1]
    s1 = sum(α1)
    c1 = 1 / s1
    α1 = α1 .* c1

    function step(α_prev, t)
        forward_grid_ad_step(α_prev, a, a_grid, b, Nstate, Ngrid, t)
    end

    function recur((αs, cs, α_prev), t)
        α_new, c = step(α_prev, t)
        (vcat(αs, [α_new]), vcat(cs, [c]), α_new)
    end

    αs, cs, _ = foldl(recur, 2:T; init=([α1], [c1], α1))
    α = cat(αs...; dims=3)
    return α, cs
end

function _forward_grid_loglik_segment(α_prev, a, a_grid, b, Nstate::Int, Ngrid::Int, rng::UnitRange{Int})
    t = first(rng)
    α, c = forward_grid_ad_step(α_prev, a, a_grid, b, Nstate, Ngrid, t)
    ℓ = -log(c)
    if first(rng) == last(rng)
        return ℓ, α
    end
    ℓ_rest, α_last = _forward_grid_loglik_segment(α, a, a_grid, b, Nstate, Ngrid, (t + 1):last(rng))
    return ℓ + ℓ_rest, α_last
end

function _forward_grid_ad_loglik(a, a_grid, b, p0, Nstate::Int, Ngrid::Int, T::Int)
    α1 = p0 .* b[:, :, 1]
    s1 = sum(α1)
    c1 = 1 / s1
    α_prev = α1 .* c1
    ℓ = -log(c1)
    ck = hmm_zygote_checkpoint_steps()
    if _use_hmm_checkpoint(ck, T)
        t = 2
        while t <= T
            t_end = min(T, t + ck - 1)
            ℓ_part, α_prev = checkpointed(_forward_grid_loglik_segment, α_prev, a, a_grid, b, Nstate, Ngrid, t:t_end)
            ℓ += ℓ_part
            t = t_end + 1
        end
    else
        for t in 2:T
            α_prev, c = forward_grid_ad_step(α_prev, a, a_grid, b, Nstate, Ngrid, t)
            ℓ += -log(c)
        end
    end
    return ℓ
end

# --- Parallel tracks: `HMM_STACK_MH` (MCMC) vs `HMM_STACK_AD` (Zygote); see `common.jl`. ---

function _hmm_kolmogorov_fn(hmm_stack::Symbol)
    hmm_stack === :batched && return kolmogorov_forward
    hmm_stack === HMM_STACK_MH && return kolmogorov_forward
    hmm_stack === HMM_STACK_AD && return kolmogorov_forward_ad
    throw(ArgumentError("hmm_stack must be HMM_STACK_MH or HMM_STACK_AD, got $(repr(hmm_stack))"))
end

function _hmm_stack_val(hmm_stack::Symbol)
    hmm_stack === :batched && return Val(HMM_STACK_MH)
    hmm_stack === HMM_STACK_MH && return Val(HMM_STACK_MH)
    hmm_stack === HMM_STACK_AD && return Val(HMM_STACK_AD)
    throw(ArgumentError("hmm_stack must be HMM_STACK_MH or HMM_STACK_AD, got $(repr(hmm_stack))"))
end

function _hmm_forward(a::Matrix, b::Matrix, p0, ::Val{:fast})
    forward(a, b, p0)
end
function _hmm_forward(a::Matrix, b::Matrix, p0, ::Val{:zygote})
    N, T = size(b)
    ck = hmm_zygote_checkpoint_steps()
    if _use_hmm_checkpoint(ck, T)
        forward_ad_checkpointed(a, b, p0, N, T, ck::Int)
    else
        forward_ad(a, b, p0, N, T)
    end
end

function _hmm_forward_loglik(a::Matrix, b::Matrix, p0, ::Val{:fast})
    _, C = forward(a, b, p0)
    return -sum(log.(C))
end
function _hmm_forward_loglik(a::Matrix, b::Matrix, p0, ::Val{:zygote})
    N, T = size(b)
    return _forward_ad_loglik(a, b, p0, N, T)
end

function _hmm_forward_grid(a, a_grid, b, p0, ::Val{:fast})
    forward_grid(a, a_grid, b, p0)
end
function _hmm_forward_grid(a, a_grid, b, p0, ::Val{:zygote})
    Nstate, Ngrid, T = size(b)
    ck = hmm_zygote_checkpoint_steps()
    if _use_hmm_checkpoint(ck, T)
        forward_grid_ad_checkpointed(a, a_grid, b, p0, Nstate, Ngrid, T, ck::Int)
    else
        forward_grid_ad(a, a_grid, b, p0, Nstate, Ngrid, T)
    end
end

function _hmm_forward_grid_loglik(a, a_grid, b, p0, ::Val{:fast})
    _, C = forward_grid(a, a_grid, b, p0)
    return -sum(log.(C))
end
function _hmm_forward_grid_loglik(a, a_grid, b, p0, ::Val{:zygote})
    Nstate, Ngrid, T = size(b)
    return _forward_grid_ad_loglik(a, a_grid, b, p0, Nstate, Ngrid, T)
end

# --- Multi-trace Zygote: checkpoint each trace so reverse-mode does not retain one tape over all traces ---
# Frame-wise checkpointing remains in `forward_ad_checkpointed` / `forward_grid_ad_checkpointed`.

"""Scalar log-likelihood contribution for one discrete trace (shared `a`, `p0`, emission params `d`)."""
function _ll_hmm_single_trace_contrib(a, p0, d, trace, hmm_stack::Symbol)
    V = _hmm_stack_val(hmm_stack)
    b = _set_b_emission(trace, d, hmm_stack)
    _hmm_forward_loglik(a, b, p0, V)
end

function _ll_hmm_noiseparam_trace_contrib(noiseparam_i, a, p0, reporter, trace, hmm_stack::Symbol)
    d = set_d(noiseparam_i, reporter)
    _ll_hmm_single_trace_contrib(a, p0, d, trace, hmm_stack)
end

function _ll_hmm_r_rates_trace_contrib(r_i, noiseparams_i, interval, components, method, reporter, trace_i, kf, hmm_stack::Symbol)
    a, p0 = make_ap(r_i, interval, components, method; kolmogorov_forward_fn=kf)
    d = set_d(noiseparams_i, reporter)
    _ll_hmm_single_trace_contrib(a, p0, d, trace_i, hmm_stack)
end

function _ll_hmm_r_coupling_trace_contrib(r_i, coupling_i, noiseparams_i, interval, components, method, reporter, trace_i, kf, hmm_stack::Symbol)
    a, p0 = make_ap(r_i, coupling_i, interval, components, method; kolmogorov_forward_fn=kf)
    d = set_d(noiseparams_i, reporter)
    _ll_hmm_single_trace_contrib(a, p0, d, trace_i, hmm_stack)
end

function _ll_hmm_grid_single_contrib(a, a_grid, p0, d, trace, hmm_stack::Symbol)
    V = _hmm_stack_val(hmm_stack)
    b = _set_b_emission(trace, d, hmm_stack)
    _hmm_forward_grid_loglik(a, a_grid, b, p0, V)
end

function _ll_hmm_grid_noiseparam_contrib(noiseparams_i, Ngrid, a, a_grid, p0, reporter, trace_i, hmm_stack::Symbol)
    d = set_d(noiseparams_i, reporter, Ngrid)
    _ll_hmm_grid_single_contrib(a, a_grid, p0, d, trace_i, hmm_stack)
end

function _ll_hmm_grid_r_contrib(r_i, noiseparams_i, pgrid, Ngrid, interval, components, reporter, trace_i, method, kf, hmm_stack::Symbol)
    a, p0 = make_ap(r_i, interval, components, method; kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgrid, Ngrid)
    d = set_d(noiseparams_i, reporter, Ngrid)
    _ll_hmm_grid_single_contrib(a, a_grid, p0, d, trace_i, hmm_stack)
end

function _ll_hmm_grid_r_coupling_contrib(r_i, coupling_i, noiseparams_i, pgrid, Ngrid, interval, components, reporter, trace_i, method, kf, hmm_stack::Symbol)
    a, p0 = make_ap(r_i, coupling_i, interval, components, method; kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgrid, Ngrid)
    d = set_d(noiseparams_i, reporter, Ngrid)
    _ll_hmm_grid_single_contrib(a, a_grid, p0, d, trace_i, hmm_stack)
end

function _tracewise_logpredictions(f::Function, traces, hmm_stack::Symbol)
    ntr = length(traces)
    ntr == 0 && return 0.0, Float64[]
    logpredictions = map(traces) do tr
        _maybe_trace_checkpoint(() -> f(tr), hmm_stack)
    end
    return sum(logpredictions), logpredictions
end

_tracewise_logpredictions(traces, hmm_stack::Symbol, f::Function) =
    _tracewise_logpredictions(f, traces, hmm_stack)

function _tracewise_indexed_logpredictions(f::Function, traces, hmm_stack::Symbol)
    ntr = length(traces)
    ntr == 0 && return 0.0, Float64[]
    logpredictions = map(eachindex(traces)) do i
        _maybe_trace_checkpoint(() -> f(i, traces[i]), hmm_stack)
    end
    return sum(logpredictions), logpredictions
end

_tracewise_indexed_logpredictions(traces, hmm_stack::Symbol, f::Function) =
    _tracewise_indexed_logpredictions(f, traces, hmm_stack)

"""
    forward_grid(a, a_grid, b, p0)

Compute forward variables for grid-based HMM (auto-determine dimensions).

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix of size (Nstate, Ngrid, T)
- `p0`: Initial state distribution

# Returns
- `Tuple{Array{Float64,3}, Vector{Float64}}`: (α, C) where α is the forward variable array and C is the scaling parameter array
"""
function forward_grid(a, a_grid, b, p0)
    Nstate, Ngrid, T = size(b)
    forward_grid(a, a_grid, b, p0, Nstate, Ngrid, T)
end

"""
    forward_grid_gpu(a, a_grid, b, p0, Nstate, Ngrid, T)

GPU-accelerated version of the forward_grid algorithm that computes forward probabilities in parallel.
Returns the forward variable α and scaling parameter array C.

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution
- `Nstate`: Number of states
- `Ngrid`: Number of grid points
- `T`: Number of time steps

# Returns
- Tuple of (α, C) where α is the forward variable and C is the scaling parameter array
"""
# function forward_grid_gpu(a, a_grid, b, p0, Nstate, Ngrid, T)
#     # Move data to GPU
#     a_gpu = CuArray(a)
#     a_grid_gpu = CuArray(a_grid)
#     b_gpu = CuArray(b)
#     p0_gpu = CuArray(p0)

#     # Allocate GPU arrays for results
#     α_gpu = CuArray{Float64}(undef, Nstate, Ngrid, T)
#     C_gpu = CuArray{Float64}(undef, T)

#     # Initialize first time step
#     α_gpu[:, :, 1] .= p0_gpu .* b_gpu[:, :, 1]
#     C_gpu[1] = sum(α_gpu[:, :, 1])
#     α_gpu[:, :, 1] ./= C_gpu[1]

#     # Compute forward probabilities using matrix multiplication on GPU
#     for t in 2:T
#         # Reshape for efficient matrix multiplication
#         α_prev = reshape(α_gpu[:, :, t-1], Nstate * Ngrid, 1)
#         a_combined = kron(a_grid_gpu, a_gpu)  # Kronecker product for combined transitions
#         α_temp = reshape(a_combined * α_prev, Nstate, Ngrid)
#         α_gpu[:, :, t] .= α_temp .* b_gpu[:, :, t]

#         C_gpu[t] = sum(α_gpu[:, :, t])
#         α_gpu[:, :, t] ./= C_gpu[t]
#     end

#     # Return results back to CPU
#     return Array(α_gpu), Array(C_gpu)
# end

"""
    forward_grid_gpu(a, a_grid, b, p0)

GPU-accelerated version of forward_grid that automatically determines dimensions.
Returns the forward variable α and scaling parameter array C.

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution

# Returns
- Tuple of (α, C) where α is the forward variable and C is the scaling parameter array
"""
# function forward_grid_gpu(a, a_grid, b, p0)
#     Nstate, Ngrid, T = size(b)
#     forward_grid_gpu(a, a_grid, b, p0, Nstate, Ngrid, T)
# end


"""
    forward_matrixmult_inplace(a, b, p0, N, T)

Compute forward variables using matrix multiplication (in-place version).

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Tuple{Matrix{Float64}, Vector{Float64}}`: (α, C) where α is the forward variable matrix and C is the scaling parameter array
"""
function forward_matrixmult_inplace(a, b, p0, N, T)
    α = zeros(N, T)
    C = Vector{Float64}(undef, T)
    α[:, 1] = p0 .* b[:, 1]
    C[1] = 1 / sum(α[:, 1])
    α[:, 1] *= C[1]
    for t in 2:T
        α[:, t] = α[:, t-1] .* a' * b[:, t]
        C[t] = 1 / sum(α[:, t])
        α[:, t] *= C[t]
    end
    return α, C
end

"""
    forward_matrixmult(a, b, p0, N, T)

Compute forward variables using matrix multiplication (functional version).

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Tuple{Matrix{Float64}, Vector{Float64}}`: (α, C) where α is the forward variable matrix and C is the scaling parameter array
"""
function forward_matrixmult(a, b, p0, N, T)
    αs = Vector{Vector{Float64}}(undef, T)
    C = Vector{Float64}(undef, T)
    αs[1] = p0 .* b[:, 1]
    C[1] = 1 / sum(αs[1])
    αs[1] *= C[1]
    for t in 2:T
        α_new = αs[t-1] .* (a' * b[:, t])
        C[t] = 1 / sum(α_new)
        αs[t] = α_new * C[t]
    end
    α = hcat(αs...)  # Convert vector of vectors to matrix
    return α, C
end

"""
    forward_log(loga, logb, logp0, N, T)

Compute log forward variables using numerically stable log-space algorithm.

# Arguments
- `loga`: Log transition probability matrix
- `logb`: Log emission probability matrix
- `logp0`: Log initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Log forward variable matrix log(α) where α[i,t] = P(O_1,...,O_t, q_t = S_i | λ)
"""
function forward_log(loga, logb, logp0, N, T)
    ψ = zeros(N)
    ϕ = Matrix{Float64}(undef, N, T)
    forward_log!(ϕ, ψ, loga, logb, logp0, N, T)
    return ϕ
end
"""
    forward_log!(ϕ, ψ, loga, logb, logp0, N, T)

Compute log forward variables using numerically stable log-space algorithm (in-place).

# Arguments
- `ϕ`: Output log forward variable matrix (modified in-place)
- `ψ`: Temporary workspace vector
- `loga`: Log transition probability matrix
- `logb`: Log emission probability matrix
- `logp0`: Log initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Details
Computes log(α) where α[i,t] = P(O_1,...,O_t, q_t = S_i | λ) using logsumexp for numerical stability.
"""
function forward_log!(ϕ, ψ, loga, logb, logp0, N, T)
    ϕ[:, 1] = logp0 + logb[:, 1]
    @inbounds for t in 2:T
        for k in 1:N
            for j in 1:N
                ψ[j] = ϕ[j, t-1] + loga[j, k] + logb[k, t]
            end
            ϕ[k, t] = logsumexp(ψ)
        end
    end
end

"""
    forward_log_ad(loga, logb, logp0, N, T)

Compute log forward variables using automatic differentiation-friendly approach.

# Arguments
- `loga`: Log transition probability matrix
- `logb`: Log emission probability matrix
- `logp0`: Log initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Log forward variable matrix log(α) where α[i,t] = P(O_1,...,O_t, q_t = S_i | λ)
"""
function forward_log_ad(loga, logb, logp0, N, T)
    ϕs = Vector{Vector{Float64}}(undef, T)
    ψ = zeros(N)
    ϕs[1] = logp0 + logb[:, 1]
    for t in 2:T
        ϕ_new = zeros(N)
        for k in 1:N
            for j in 1:N
                ψ[j] = ϕs[t-1][j] + loga[j, k] + logb[k, t]
            end
            ϕ_new[k] = logsumexp(ψ)
        end
        ϕs[t] = ϕ_new
    end
    ϕ = hcat(ϕs...)  # Convert vector of vectors to matrix
    return ϕ
end

"""
    backward_scaled(a, b, C, N, T)

Compute backward variable β using scaled backward algorithm.

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `C`: Scaling parameter array from forward algorithm
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Backward variable matrix β where β[i,t] = P(O_{t+1},...,O_T | q_t = S_i, λ)
"""
function backward_scaled(a, b, C, N, T)
    β = ones(N, T)
    β[:, T] /= C[T]
    @inbounds for t in T-1:-1:1
        for i in 1:N
            for j in 1:N
                β[i, t] += a[i, j] * b[j, t+1] * β[j, t+1]
            end
        end
        β[:, t] /= C[t]
    end
    return β
end

"""
    backward_scaled_ad(a, b, C, N, T)

Compute backward variable β using scaled backward algorithm (automatic differentiation-friendly).

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `C`: Scaling parameter array from forward algorithm
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Backward variable matrix β where β[i,t] = P(O_{t+1},...,O_T | q_t = S_i, λ)
"""
function backward_scaled_ad(a, b, C, N, T)
    βs = Vector{Vector{Float64}}(undef, T)
    βs[T] = ones(N) / C[T]
    for t in (T-1):-1:1
        β_new = zeros(N)
        for i in 1:N
            for j in 1:N
                β_new[i] += a[i, j] * b[j, t+1] * βs[t+1][j]
            end
        end
        βs[t] = β_new / C[t]
    end
    β = hcat(βs...)  # Convert vector of vectors to matrix
    return β
end

"""
    backward_log(a, b, N, T)

Compute log backward variable using numerically stable log-space algorithm.

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Log backward variable matrix log(β) where β[i,t] = P(O_{t+1},...,O_T | q_t = S_i, λ)
"""
function backward_log(a, b, N, T)
    loga = log.(a)
    ψ = zeros(N)
    ϕ = Matrix{Float64}(undef, N, T)
    ϕ[:, T] = [0.0, 0.0]
    @inbounds for t in T-1:-1:1
        for i in 1:N
            for j in 1:N
                ψ[j] = ϕ[j, t+1] + loga[i, j] + log.(b[j, t+1])
            end
            ϕ[i, t] = logsumexp(ψ)
        end
    end
    return ϕ
end

"""
    backward_log_ad(a, b, N, T)

Compute log backward variables using automatic differentiation-friendly approach.

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Log backward variable matrix log(β) where β[i,t] = P(O_{t+1},...,O_T | q_t = S_i, λ)
"""
function backward_log_ad(a, b, N, T)
    loga = log.(a)
    ψ = zeros(N)
    ϕs = Vector{Vector{Float64}}(undef, T)
    ϕs[T] = zeros(N)  # or [0.0, 0.0] if N == 2
    for t in (T-1):-1:1
        ϕ_new = zeros(N)
        for i in 1:N
            for j in 1:N
                ψ[j] = ϕs[t+1][j] + loga[i, j] + log(b[j, t+1])
            end
            ϕ_new[i] = logsumexp(ψ)
        end
        ϕs[t] = ϕ_new
    end
    ϕ = hcat(ϕs...)  # Convert vector of vectors to matrix
    return ϕ
end

p_off(a, p0, offstates, nframes) = sum(p0[offstates]' * a[offstates, offstates]^nframes)

"""
    ll_off(a, p0, offstates, poff, nframes)

L ∝ - log P(O | r) - p_inactive/p_active log (P(off | r))
"""
# function ll_off1(a, p0, offstates, poff, nframes)
#     p = sum(p0[offstates]' * a[offstates, offstates]^nframes)
#     -(1 - poff) * log(1 - p) - poff * log(p)
# end

# function ll_off(a, p0, offstates, poff, trace)
#     nframes = length(trace)
#     p = sum(p0[offstates]' * a[offstates, offstates]^nframes)
#    - poff * log(p) * nframes
# end
# """
#     ll_off_coupled(a, p0, offstates, weight::Vector, nframes)

# TBW
# """
# function ll_off_coupled(a, p0, offstates, weight::Vector, nframes)
#     l = 0
#     for i in eachindex(weight)
#         l += ll_off(a, p0, offstates[i], weight[i], nframes)
#     end
#     l
# end

function ll_B(a, p0, offstates, weight::Float64, trace)
    p = 0
    for t in trace[1]
        nframes = length(t)
        p += log(sum(p0[offstates]' * a[offstates, offstates]^nframes)) - nframes * 0.2 * log(2 * π)
    end
    return weight * p  # Convention: return positive (weighted) log-likelihood
end
function ll_B(a, p0, offstates::Vector, weight::Vector, trace)
    l = 0
    for i in eachindex(weight)
        l += ll_B(a, p0, offstates[i], weight[i], trace)
    end
    return l  # Convention: return positive log-likelihood
end

"""
    ll_off(trace, noiseparams, reporter, components, a, p0)

Compute log-likelihood contribution from off-state observations.

# Arguments
- `trace::Tuple`: Trace data containing off-state information
- `noiseparams`: Noise parameters for emission distributions
- `reporter`: Reporter structure
- `components`: Model components
- `a::Matrix`: Transition probability matrix
- `p0`: Initial state distribution

# Returns
- `Float64`: Log-likelihood contribution from off-state observations
"""

# function ll_off(trace::Tuple, d::Vector{Distribution{Univariate,Continuous}}, a::Matrix, p0)
#     if trace[3] > 0.0
#         b = set_b_background(trace[2], d)
#         _, C = forward(a, b, p0)
#         return sum(log.(C)) * trace[4] * trace[3] * length(trace[1])
#     else
#         return 0.0
#     end
# end

function ll_off(trace::Tuple, noiseparams, reporter, components, a::Matrix, p0; hmm_stack::Symbol=HMM_STACK_MH)
    if trace[3] > 0.0
        d = set_d_background(noiseparams, trace[5], reporter.per_state, reporter.probfn, components.nT)
        b = set_b_background(trace[2], d)
        V = _hmm_stack_val(hmm_stack)
        return _hmm_forward_loglik(a, b, p0, V) * trace[3] * trace[4] * length(trace[1])
    else
        return 0.0
    end
end

function ll_off(trace::Tuple, rates, noiseparams, reporter::Vector, interval, components::TCoupledFullComponents, method; observed_units=nothing, hmm_stack::Symbol=HMM_STACK_MH)
    0.0
end

function ll_off(trace::Tuple, rates, noiseparams, reporter::Vector, interval, components, method; observed_units=nothing, hmm_stack::Symbol=HMM_STACK_MH)
    l = 0.0
    kf = _hmm_kolmogorov_fn(hmm_stack)
    V = _hmm_stack_val(hmm_stack)
    components = components.modelcomponents
    dims = [components[i].nT for i in eachindex(components)]
    unit_inds = observed_units !== nothing ? observed_units : eachindex(rates)
    for (idx, i) in enumerate(unit_inds)
        if typeof(trace[3]) <: AbstractVector && length(trace[3]) >= idx && trace[3][idx] > 0.0
            a, p0 = _maybe_trace_checkpoint(hmm_stack) do
                make_ap(rates[i], interval, components[i].elementsT, components[i].nT, method; kolmogorov_forward_fn=kf)
            end
            rps = reduce_reporters_per_state(reporter[i].per_state, dims, i)
            d = set_d_background(noiseparams[i], trace[5][idx], rps, reporter[i].probfn, dims[i])
            b = set_b_background(trace[2][idx], d)
            l += _hmm_forward_loglik(a, b, p0, V) * trace[3][idx] * trace[4]
        end
    end
    l * length(trace[1])
end

### Called by trait likelihoods

"""
    ll_hmm(a::Matrix, p0::Vector, d, traces)

"""
function _ll_hmm(a, p0, d, traces; hmm_stack::Symbol=HMM_STACK_MH)
    _record_regularizer_hmm!(a, p0)
    if hmm_stack === :batched
        return _ll_hmm_batched(a, p0, d, traces)
    end
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_logpredictions(traces, hmm_stack) do tr
            _ll_hmm_single_trace_contrib(a, p0, d, tr, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward(a, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    ll_hmm(noiseparams, a::Matrix, p0::Vector, reporter, traces)

"""
function _ll_hmm(noiseparams::Vector, a, p0::Vector, reporter, traces; hmm_stack::Symbol=HMM_STACK_MH)
    _record_regularizer_hmm!(a, p0)
    if hmm_stack === :batched
        return _ll_hmm_batched(noiseparams, a, p0, reporter, traces)
    end
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_noiseparam_trace_contrib(noiseparams[i], a, p0, reporter, tr, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            d = set_d(noiseparams[i], reporter)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward(a, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

mutable struct BatchedForwardWorkspace
    previous::Matrix{Float64}
    next::Matrix{Float64}
end
BatchedForwardWorkspace() = BatchedForwardWorkspace(zeros(0, 0), zeros(0, 0))

mutable struct BatchedHMMCache
    signature::Any
    state_map::Vector{Int}
    representatives::Vector{Int}
    observations::Vector{Any}
    noise::Vector{Any}
    emissions::Vector{Matrix{Float64}}
    workspace::BatchedForwardWorkspace
    batchsize::Int
end
BatchedHMMCache() = BatchedHMMCache(nothing, Int[], Int[], Any[], Any[],
    Matrix{Float64}[], BatchedForwardWorkspace(), 16)

"""
    with_batched_hmm_cache(f)

Run `f()` with a fresh task-local emission cache and forward workspace. MH uses
one scope per chain; no cache is shared between workers or threaded chains.
The previous scope is restored even on error. Outside this scope the batched
likelihood remains usable, but its workspace/cache lasts only one evaluation.
"""
function with_batched_hmm_cache(f::Function)
    task_local_storage(f, :stochasticgene_batched_hmm_cache, BatchedHMMCache())
end

"""
    _tune_hmm_batchsize!(evaluate, cache, reference; seconds=120.0)

Time unchanged-parameter likelihood evaluations before MH sampling. Warm each
candidate, then use only complete, balanced timing rounds (up to three).
Choose the smallest size within 3% of the best median. No sampler RNG is used.
The deadline is soft: an in-flight likelihood evaluation cannot be interrupted.
On incomplete warmup/comparison keep the requested size; on disagreement throw
and restore it. An unused batched workspace indicates an unsupported path.
"""
function _tune_hmm_batchsize!(evaluate, cache, reference; seconds=120.0,
    candidates=(8, 16, 32, 64), clock=() -> time_ns() / 1e9)
    isfinite(seconds) && seconds > 0 || throw(ArgumentError("tuning seconds must be finite and positive"))
    original = cache.batchsize
    sizes = sort!(unique!(Int[original, candidates...]))
    all(>(0), sizes) || throw(ArgumentError("batch sizes must be positive"))
    start = clock()
    elapsed() = clock() - start
    finish(status, rounds) = (batchsize=cache.batchsize, elapsed=elapsed(), rounds=rounds, status=status)
    isempty(cache.workspace.previous) && return finish(:unsupported, 0)
    times = Dict(size => Float64[] for size in sizes)
    rounds = 0
    function checked_evaluation(size)
        cache.batchsize = size
        t = clock()
        value = evaluate()
        duration = clock() - t
        isapprox(value[1], reference[1]; atol=1e-7, rtol=1e-11) &&
            isapprox(value[2], reference[2]; atol=1e-8, rtol=1e-11) ||
            throw(ArgumentError("batch-size tuning changed the likelihood at batch size $size"))
        duration
    end
    try
        for size in sizes
            if elapsed() >= seconds
                cache.batchsize = original
                return finish(:budget_exhausted, 0)
            end
            checked_evaluation(size)
        end
        for round in 1:3
            trial = Dict{Int,Float64}()
            for size in (isodd(round) ? sizes : reverse(sizes))
                elapsed() >= seconds && break
                trial[size] = checked_evaluation(size)
            end
            length(trial) == length(sizes) || break
            for size in sizes
                push!(times[size], trial[size])
            end
            rounds += 1
        end
        if rounds < 2
            cache.batchsize = original
            return finish(:budget_exhausted, rounds)
        end
        best = minimum(median(times[size]) for size in sizes)
        cache.batchsize = first(size for size in sizes if median(times[size]) <= 1.03 * best)
        return finish(:selected, rounds)
    catch
        cache.batchsize = original
        rethrow()
    end
end

"""
    _forward_batched_loglik(a, p0, emissions; state_map=nothing, workspace=...)

Likelihood-only forward recursion, with reusable two-frame buffers. Optional
`state_map` expands compact reporter-count emissions to joint states on demand.
Traces may differ in length. The epsilon floor matches `forward`.
"""
function _forward_batched_loglik(a::Matrix{Float64}, p0, emissions;
    state_map=nothing, workspace=BatchedForwardWorkspace())
    n = size(a, 1)
    k = length(emissions)
    k == 0 && return Float64[]
    lengths = [size(b, 2) for b in emissions]
    all(>(0), lengths) || throw(ArgumentError("traces must contain at least one frame"))
    states = state_map === nothing ? Base.OneTo(n) : state_map
    length(states) == n || throw(DimensionMismatch("emission state map"))
    all(b -> all(i -> 1 <= i <= size(b, 1), states), emissions) ||
        throw(DimensionMismatch("emission state count"))
    if size(workspace.previous, 1) != n || size(workspace.previous, 2) < k
        workspace.previous = zeros(n, k)
        workspace.next = similar(workspace.previous)
    end
    previous = @view workspace.previous[:, 1:k]
    next = @view workspace.next[:, 1:k]
    ll = zeros(k)
    for j in 1:k
        @inbounds for i in 1:n
            previous[i, j] = p0[i] * emissions[j][states[i], 1]
        end
        c = 1 / max(sum(@view previous[:, j]), eps(Float64))
        @views previous[:, j] .*= c
        ll[j] = -log(c)
    end
    for t in 2:maximum(lengths)
        mul!(next, transpose(a), previous)
        for j in 1:k
            if t > lengths[j]
                @views next[:, j] .= 0.0
                continue
            end
            @inbounds for i in 1:n
                next[i, j] *= emissions[j][states[i], t]
            end
            c = 1 / max(sum(@view next[:, j]), eps(Float64))
            @views next[:, j] .*= c
            ll[j] -= log(c)
        end
        previous, next = next, previous
    end
    return ll
end

"""
    _ll_hmm_batched(a, p0, d, traces; cache, batchsize)

Batched forward evaluation for ordinary, non-hierarchical models whose traces
share emission distributions `d`. Uses the existing task-local workspace and
batch-size setting. Emissions are rebuilt on every call, so changed distributions
and observations cannot leave stale probabilities behind.
"""
function _ll_hmm_batched(a, p0, d, traces;
    cache=get(task_local_storage(), :stochasticgene_batched_hmm_cache, nothing),
    batchsize::Int=cache === nothing ? 16 : cache.batchsize)
    batchsize > 0 || throw(ArgumentError("batchsize must be positive"))
    cache === nothing && (cache = BatchedHMMCache())
    ll = zeros(length(traces))
    for first in 1:batchsize:length(traces)
        indices = first:min(first + batchsize - 1, length(traces))
        emissions = [set_b(traces[i], d) for i in indices]
        ll[indices] = _forward_batched_loglik(a, p0, emissions; workspace=cache.workspace)
    end
    return sum(ll), ll
end

"""
    _ll_hmm_batched(noiseparams, a, p0, reporter, traces; batchsize=16)

Opt-in MH path (`hmm_stack=:batched`) for traces sharing a transition matrix.
For Gaussian coupled reporters, cache compact emission probabilities indexed by
distinct reporter-count combinations. Exact noise/data/reporter comparisons
invalidate stale entries, including in-place changes and rejected proposals.
Other emission functions use the original uncached calculation. Mutable hidden
state inside a user emission function is therefore never cached.
The default `:fast` path remains the reference implementation.
Batch size defaults to the active cache's setting (initially 16); an explicit
`batchsize` overrides it. No automatic tuning is performed by production fits.
"""
function _ll_hmm_batched(noiseparams, a, p0, reporter, traces;
    cache=get(task_local_storage(), :stochasticgene_batched_hmm_cache, nothing),
    batchsize::Int=cache === nothing ? 16 : cache.batchsize)
    batchsize > 0 || throw(ArgumentError("batchsize must be positive"))
    cache === nothing && (cache = BatchedHMMCache())
    compact = reporter isa Vector{HMMReporter} && !isempty(reporter) &&
        all(r -> r.probfn === prob_Gaussian || r.probfn === prob_ExGaussian, reporter)
    if compact
        _prepare_compact_emissions!(cache, noiseparams, reporter, traces, size(a, 1))
    else
        # Do not retain an old data set when switching to an unsupported reporter.
        cache.signature = nothing
        empty!(cache.observations); empty!(cache.noise); empty!(cache.emissions)
    end
    ll = zeros(length(traces))
    for first in 1:batchsize:length(traces)
        indices = first:min(first + batchsize - 1, length(traces))
        emissions = compact ? view(cache.emissions, indices) :
            [set_b(traces[i], set_d(noiseparams[i], reporter)) for i in indices]
        ll[indices] = _forward_batched_loglik(a, p0, emissions;
            state_map=compact ? cache.state_map : nothing, workspace=cache.workspace)
    end
    return sum(ll), ll
end

function _prepare_compact_emissions!(cache, noiseparams, reporter, traces, n)
    length(noiseparams) == length(traces) || throw(DimensionMismatch("noise/trace count"))
    signature = [(r.probfn, r.per_state) for r in reporter]
    if !isequal(signature, cache.signature)
        all(r -> length(r.per_state) == n, reporter) || throw(DimensionMismatch("reporter states"))
        # Assign each joint state to its unique observed reporter-count tuple.
        groups = Dict{Tuple,Int}()
        representatives = Int[]
        state_map = Int[]
        for i in 1:n
            counts = Tuple(r.per_state[i] for r in reporter)
            group = get!(groups, counts) do
                push!(representatives, i)
                length(representatives)
            end
            push!(state_map, group)
        end
        cache.signature = [(r.probfn, copy(r.per_state)) for r in reporter]
        cache.representatives = representatives
        cache.state_map = state_map
        empty!(cache.observations); empty!(cache.noise); empty!(cache.emissions)
    end
    length(cache.state_map) == n || throw(DimensionMismatch("cached reporter states"))
    if length(cache.emissions) != length(traces)
        cache.observations = Any[nothing for _ in traces]
        cache.noise = Any[nothing for _ in traces]
        cache.emissions = [zeros(0, 0) for _ in traces]
    end
    counts = nothing
    functions = [r.probfn for r in reporter]
    for i in eachindex(traces)
        if !isequal(noiseparams[i], cache.noise[i]) || !isequal(traces[i], cache.observations[i])
            counts === nothing && (counts = [r.per_state[cache.representatives] for r in reporter])
            d = set_d(noiseparams[i], counts, functions)
            # Commit the snapshots only after emission construction succeeds.
            cache.emissions[i] = set_b(traces[i], d)
            cache.noise[i] = deepcopy(noiseparams[i])
            cache.observations[i] = copy(traces[i])
        end
    end
    nothing
end

function _ll_hmm_forced(noiseparams::Vector, a, p0::Vector, reporter, traces; hmm_stack::Symbol=HMM_STACK_MH)
    V = _hmm_stack_val(hmm_stack)
    logpredictions = Array{Float64}(undef, length(traces))
    for i in eachindex(traces)
        d = (1, set_d(noiseparams[i], reporter))
        b = _set_b_emission(traces[i], d, hmm_stack)
        _, C = forward(a, b, p0)
        @inbounds logpredictions[i] = -sum(log.(C))
    end
    sum(logpredictions), logpredictions
end

"""
    _ll_hmm(r::Vector, noiseparams, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _ll_hmm(r::Vector, noiseparams::Vector, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto; hmm_stack::Symbol=HMM_STACK_MH)
    kf = _hmm_kolmogorov_fn(hmm_stack)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_r_rates_trace_contrib(r[i], noiseparams[i], interval, components, method, reporter, tr, kf, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            a, p0 = make_ap(r[i], interval, components, method; kolmogorov_forward_fn=kf)
            d = set_d(noiseparams[i], reporter)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward(a, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    _ll_hmm(r, couplingStrength, noiseparams, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _ll_hmm(r::Vector, couplingStrength::Vector, noiseparams::Vector, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto; hmm_stack::Symbol=HMM_STACK_MH)
    kf = _hmm_kolmogorov_fn(hmm_stack)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_r_coupling_trace_contrib(r[i], couplingStrength[i], noiseparams[i], interval, components, method, reporter, tr, kf, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            a, p0 = make_ap(r[i], couplingStrength[i], interval, components, method; kolmogorov_forward_fn=kf)
            d = set_d(noiseparams[i], reporter)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward(a, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

### grid trait likelihoods

"""
    ll_hmm(a, a_grid, p0::Vector, d, traces)

"""
function _ll_hmm_grid(a::Matrix, a_grid::Matrix, p0::Vector, d, traces; hmm_stack::Symbol=HMM_STACK_MH)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_logpredictions(traces, hmm_stack) do tr
            _ll_hmm_grid_single_contrib(a, a_grid, p0, d, tr, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward_grid(a, a_grid, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    ll_hmm(noiseparams, a, a_grid, p0::Vector, reporter, traces)

"""
function _ll_hmm_grid(noiseparams::Vector, Ngrid::Int, a::Matrix, a_grid::Matrix, p0::Vector, reporter, traces; hmm_stack::Symbol=HMM_STACK_MH)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_grid_noiseparam_contrib(noiseparams[i], Ngrid, a, a_grid, p0, reporter, tr, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            d = set_d(noiseparams[i], reporter, Ngrid)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward_grid(a, a_grid, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    ll_hmm(r::Vector, noiseparams, pgrid, Ngrid, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _ll_hmm_grid(r::Vector, noiseparams::Vector, pgrid::Vector, Ngrid::Int, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto; hmm_stack::Symbol=HMM_STACK_MH)
    kf = _hmm_kolmogorov_fn(hmm_stack)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_grid_r_contrib(r[i], noiseparams[i], pgrid, Ngrid, interval, components, reporter, tr, method, kf, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            a, p0 = make_ap(r[i], interval, components, method; kolmogorov_forward_fn=kf)
            a_grid = make_a_grid(pgrid, Ngrid)
            d = set_d(noiseparams[i], reporter, Ngrid)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward_grid(a, a_grid, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    ll_hmm(r, couplingStrength, noiseparams, pgrid, Ngrid, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _ll_hmm_grid(r::Vector, couplingStrength::Vector, noiseparams::Vector, pgrid::Vector, Ngrid::Int, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto; hmm_stack::Symbol=HMM_STACK_MH)
    kf = _hmm_kolmogorov_fn(hmm_stack)
    V = _hmm_stack_val(hmm_stack)
    ntr = length(traces)
    if hmm_stack === HMM_STACK_AD
        return _tracewise_indexed_logpredictions(traces, hmm_stack) do i, tr
            _ll_hmm_grid_r_coupling_contrib(r[i], couplingStrength[i], noiseparams[i], pgrid, Ngrid, interval, components, reporter, tr, method, kf, hmm_stack)
        end
    else
        logpredictions = Array{Float64}(undef, ntr)
        for i in eachindex(traces)
            a, p0 = make_ap(r[i], couplingStrength[i], interval, components, method; kolmogorov_forward_fn=kf)
            a_grid = make_a_grid(pgrid, Ngrid)
            d = set_d(noiseparams[i], reporter, Ngrid)
            b = _set_b_emission(traces[i], d, hmm_stack)
            _, C = _hmm_forward_grid(a, a_grid, b, p0, V)
            @inbounds logpredictions[i] = -sum(log.(C))
        end
    end
    sum(logpredictions), logpredictions
end

"""
    _hierarchical_hmm_result(ll, lb, lhp, logpredictions)

Combine HMM, background, and hierarchy contributions while preserving data-only
pointwise predictions. Retained as a regression helper for WAIC bookkeeping;
production hierarchy assembly occurs in `ll_hmm_trace`.
"""
function _hierarchical_hmm_result(ll, lb, lhp, logpredictions)
    return ll + lb + sum(lhp), logpredictions
end


###  likelihoods
"""
    ll_hmm(r, components, reporter, interval, trace, method)

"""
# no traits
function ll_hmm(r::Tuple{T1,T2}, components::TComponents, reporter::HMMReporter, interval, trace, method=:auto; steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2}
    rates, noiseparams = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    if hmm_stack === HMM_STACK_AD
        d = set_d(noiseparams, reporter)
        ll, logpredictions = _tracewise_logpredictions(trace[1], hmm_stack) do tr
            a, p0 = make_ap(rates, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
            _ll_hmm_single_trace_contrib(a, p0, d, tr, hmm_stack)
        end
        a_off, p0_off = _maybe_trace_checkpoint(() -> make_ap(rates, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf), hmm_stack)
        lb = ll_off(trace, noiseparams, reporter, components, a_off, p0_off; hmm_stack=hmm_stack)
        return ll + lb, logpredictions
    end
    a, p0 = make_ap(rates, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    ll, logpredictions = _ll_hmm(a, p0, set_d(noiseparams, reporter), trace[1]; hmm_stack=hmm_stack)
    lb = ll_off(trace, noiseparams, reporter, components, a, p0; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# coupled (observed_units: when set, only these units have trace columns; full model still has all units)
function ll_hmm(r::Tuple{T1,T2,T3}, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto; observed_units=nothing, steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    if observed_units !== nothing
        noiseparams_obs = [noiseparams[i] for i in observed_units]
        reporter_obs = reporter[observed_units]
        d = set_d(noiseparams_obs, reporter_obs)
    else
        d = set_d(noiseparams, reporter)
    end
    if hmm_stack === HMM_STACK_AD
        ll, logpredictions = _tracewise_logpredictions(trace[1], hmm_stack) do tr
            a, p0 = make_ap(rates, couplingStrength, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
            _ll_hmm_single_trace_contrib(a, p0, d, tr, hmm_stack)
        end
        lb = ll_off(trace, rates, noiseparams, reporter, interval, components, method; observed_units=observed_units, hmm_stack=hmm_stack)
        return ll + lb, logpredictions
    end
    a, p0 = make_ap(rates, couplingStrength, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    ll, logpredictions = _ll_hmm(a, p0, d, trace[1]; hmm_stack=hmm_stack)
    lb = ll_off(trace, rates, noiseparams, reporter, interval, components, method; observed_units=observed_units, hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# full coupled matrix
function ll_hmm(r::Tuple{T1,T2,T3}, components::TCoupledFullComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto; observed_units=nothing, steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    coupling_rates = [couplingStrength[k] * rates[components.targets[k][1]][components.targets[k][2]]
                      for k in eachindex(components.targets)]
    kf = _hmm_kolmogorov_fn(hmm_stack)
    if observed_units !== nothing
        noiseparams_obs = [noiseparams[i] for i in observed_units]
        reporter_obs = reporter[observed_units]
        d = set_d(noiseparams_obs, reporter_obs)
    else
        d = set_d(noiseparams, reporter)
    end
    if hmm_stack === HMM_STACK_AD
        ll, logpredictions = _tracewise_logpredictions(trace[1], hmm_stack) do tr
            a, p0 = make_ap(rates, coupling_rates, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
            _ll_hmm_single_trace_contrib(a, p0, d, tr, hmm_stack)
        end
        lb = ll_off(trace, rates, noiseparams, reporter, interval, components, method; observed_units=observed_units, hmm_stack=hmm_stack)
        return ll + lb, logpredictions
    end
    a, p0 = make_ap(rates, coupling_rates, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    ll, logpredictions = _ll_hmm(a, p0, d, trace[1]; hmm_stack=hmm_stack)
    lb = ll_off(trace, rates, noiseparams, reporter, interval, components, method; observed_units=observed_units, hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# forced
function ll_hmm(r::Tuple{T1,T2,T3}, components::TForcedComponents, reporter::HMMReporter, interval, trace, method=:auto; steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rates, couplingStrength, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    d = (1, set_d(noiseparams, reporter))
    ll, logpredictions = _ll_hmm(a, p0, d, trace[1]; hmm_stack=hmm_stack)
    lb = ll_off(trace, noiseparams, reporter, components, a[1], p0[1]; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# hierarchical
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6}, components::TComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method::Tuple=(:auto, true); steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    if method[2]
        ll, logpredictions = _ll_hmm(noiseindividual, a, p0, reporter, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm(rindividual, noiseindividual, interval, components, reporter, trace[1], method[1]; hmm_stack=hmm_stack)
    end
    lb = ll_off(trace, noiseshared[1], reporter, components, a, p0; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# Helper: filter reporter and per-individual noiseparams to observed units only.
# When observed_units is nothing, falls back to filtering by reporter.n > 0.
function _filter_observed(reporter::Vector{HMMReporter}, noiseindividual, observed_units)
    units = observed_units !== nothing ? observed_units : findall(r -> r.n > 0, reporter)
    reporter_eff = reporter[units]
    noise_eff = [[ni[u] for u in units] for ni in noiseindividual]
    return reporter_eff, noise_eff
end

# coupled, hierarchical
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method::Tuple=(:auto, true); observed_units=nothing, steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, couplingshared, couplingindividual = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    if method[2]
        reporter_eff, noise_eff = _filter_observed(reporter, noiseindividual, observed_units)
        ll, logpredictions = _ll_hmm(noise_eff, a, p0, reporter_eff, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm(rindividual, couplingindividual, noiseindividual, interval, components, reporter, trace[1], method[1]; hmm_stack=hmm_stack)
    end
    lb = ll_off(trace, rshared[1], noiseshared[1], reporter, interval, components, method[1]; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# full coupled matrix, hierarchical
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TCoupledFullComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method::Tuple=(:auto, true); observed_units=nothing, steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, couplingshared, couplingindividual = r
    coupling_rates = [couplingshared[1][k] * rshared[1][components.targets[k][1]][components.targets[k][2]]
                      for k in eachindex(components.targets)]
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], coupling_rates, interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    if method[2]
        reporter_eff, noise_eff = _filter_observed(reporter, noiseindividual, observed_units)
        ll, logpredictions = _ll_hmm(noise_eff, a, p0, reporter_eff, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm(rindividual, couplingindividual, noiseindividual, interval, components, reporter, trace[1], method[1]; hmm_stack=hmm_stack)
    end
    lb = ll_off(trace, rshared[1], noiseshared[1], reporter, interval, components, method[1]; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

# forced, hierarchical
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TForcedComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method::Tuple=(:auto, true); steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, couplingshared, couplingindividual = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    if method[2]
        ll, logpredictions = _ll_hmm_forced(noiseindividual, a, p0, reporter, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm(rindividual, couplingindividual, noiseindividual, interval, components, reporter, trace[1], method[1]; hmm_stack=hmm_stack)
    end
    lb = ll_off(trace, noiseshared[1], reporter, components, a[1], p0[1]; hmm_stack=hmm_stack)
    ll + lb, logpredictions
end

### grid trait likelihoods
"""
    ll_hmm(r, pgrid, Ngrid, components, reporter, interval, trace, method)
    
"""
# grid
function ll_hmm(r::Tuple{T1,T2,T3}, Ngrid::Int, components::TComponents, reporter::HMMReporter, interval, trace, method=:auto; steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3}
    r, noiseparams, pgrid = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(r, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgrid[1], Ngrid)
    d = set_d(noiseparams, reporter, Ngrid)
    _ll_hmm_grid(a, a_grid, p0, d, trace[1]; hmm_stack=hmm_stack)
end

# coupled, grid
function ll_hmm(r::Tuple{T1,T2,T3,T4}, Ngrid::Int, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto; steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4}
    r, noiseparams, couplingStrength, pgrid = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(r, couplingStrength, interval, components, method; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgrid[1][1], Ngrid)
    d = set_d(noiseparams, reporter, Ngrid)
    _ll_hmm_grid(a, a_grid, p0, d, trace[1]; hmm_stack=hmm_stack)
end

# hierarchical, grid
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, Ngrid::Int, components::TComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method=(:auto, true); steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, pgridshared, pgridindividual = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgridshared[1][1], Ngrid)
    d = set_d(noiseshared[1], reporter)
    if method[2]
        ll, logpredictions = _ll_hmm_grid(noiseindividual, Ngrid, a, a_grid, p0, d, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm_grid(rindividual, noiseindividual, pgridindividual, Ngrid, interval, components, reporter, trace[1]; hmm_stack=hmm_stack)
    end
    ll, logpredictions
end

# coupled, hierarchical, grid
function ll_hmm(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8,T9,T10}, Ngrid::Int, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method=(:auto, true); steady_state_solver::Symbol=:default, hmm_stack::Symbol=HMM_STACK_MH) where {T1,T2,T3,T4,T5,T6,T7,T8,T9,T10}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, couplingshared, couplingindividual, pgridshared, pgridindividual = r
    kf = _hmm_kolmogorov_fn(hmm_stack)
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1]; steady_state_solver=steady_state_solver, kolmogorov_forward_fn=kf)
    a_grid = make_a_grid(pgridshared[1][1], Ngrid)
    d = set_d(noiseshared[1], reporter)
    if method[2]
        ll, logpredictions = _ll_hmm_grid(noiseindividual, Ngrid, a, a_grid, p0, d, trace[1]; hmm_stack=hmm_stack)
    else
        ll, logpredictions = _ll_hmm_grid(rindividual, couplingindividual, noiseindividual, pgridindividual, Ngrid, interval, components, reporter, trace[1]; hmm_stack=hmm_stack)
    end
    ll, logpredictions
end


########################
# Predict trace functions
########################
#### Return states and d (not observation_dist)

"""
    _predict_trace(a, p0, d, traces)

Predict most likely state sequences for multiple traces using Viterbi algorithm.

# Arguments
- `a`: Transition probability matrix
- `p0`: Initial state distribution
- `d`: Emission distributions
- `traces`: Vector of observation traces

# Returns
- `Tuple{Vector{Vector{Int}}, Any}`: (states, d) where states contains the most likely state sequence for each trace
"""
function _predict_trace(a, p0, d, traces)
    states = Vector{Int}[]
    for i in eachindex(traces)
        b = set_b(traces[i], d)
        push!(states, viterbi(a, b, p0))
    end
    if d isa Tuple
        return states, d[2]
    else
        return states, d
    end
end

# function _predict_trace_forced(noiseparams::Vector, a, p0::Vector, reporter, traces)
#     states = Vector{Int}[]
#     for i in eachindex(traces)
#         d = (1, set_d(noiseparams[i], reporter))
#         b = set_b(traces[i], d)
#         push!(states, viterbi(a, b, p0))
#     end
#     states, d
# end
"""
    _predict_trace_forced(noiseparams, a, p0, reporter, traces)

Predict most likely state sequences for forced model with multiple traces.

# Arguments
- `noiseparams::Vector`: Vector of noise parameters for each trace
- `a`: Transition probability matrix
- `p0::Vector`: Initial state distribution
- `reporter`: Reporter structure
- `traces`: Vector of observation traces

# Returns
- `Tuple{Vector{Vector{Int}}, Vector}`: (states, d) where states contains the most likely state sequence for each trace and d contains emission distributions
"""
function _predict_trace_forced(noiseparams::Vector, a, p0::Vector, reporter, traces)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        di = (1, set_d(noiseparams[i], reporter))
        b = set_b(traces[i], di)
        push!(states, viterbi(a, b, p0))
        push!(d, di[2])
    end
    states, d
end


"""
    _predict_trace(noiseparams, a, p0, reporter, traces)

Predict most likely state sequences using noise parameters and reporter.

# Arguments
- `noiseparams::Vector`: Vector of noise parameters for each trace
- `a::Matrix`: Transition probability matrix
- `p0::Vector`: Initial state distribution
- `reporter`: Reporter structure
- `traces`: Vector of observation traces

# Returns
- `Tuple{Vector{Vector{Int}}, Vector}`: (states, d) where states contains the most likely state sequence for each trace and d contains emission distributions
"""
function _predict_trace(noiseparams::Vector, a::Matrix, p0::Vector, reporter, traces)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        di = set_d(noiseparams[i], reporter)
        b = set_b(traces[i], di)
        push!(states, viterbi(a, b, p0))
        push!(d, di)
    end
    states, d
end

"""
    _predict_trace(r::Vector, noiseparams, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _predict_trace(r::Vector, noiseparams::Vector, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        a, p0 = make_ap(r[i], interval, components, method)
        di = set_d(noiseparams[i], reporter)
        b = set_b(traces[i], di)
        push!(states, viterbi(a, b, p0))
        push!(d, di)
    end
    states, d
end

"""
    _predict_trace(r, couplingStrength, noiseparams, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _predict_trace(r::Vector, couplingStrength::Vector, noiseparams::Vector, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        a, p0 = make_ap(r[i], couplingStrength[i], interval, components, method)
        di = set_d(noiseparams[i], reporter)
        b = set_b(traces[i], di)
        push!(states, viterbi(a, b, p0))
        push!(d, di)
    end
    states, d
end

### grid trait likelihoods

"""
    _predict_trace(a, a_grid, p0, d, traces)

Predict most likely state sequences for grid-based HMM.

# Arguments
- `a::Matrix`: State transition probability matrix
- `a_grid::Matrix`: Grid transition probability matrix
- `p0::Vector`: Initial state distribution
- `d`: Emission distributions
- `traces`: Vector of observation traces

# Returns
- `Tuple{Vector{Vector{Int}}, Any}`: (states, d) where states contains the most likely state sequence for each trace
"""
function _predict_trace(a::Matrix, a_grid::Matrix, p0::Vector, d, traces)
    states = Vector{Int}[]
    for i in eachindex(traces)
        b = set_b(traces[i], d)
        push!(states, viterbi_grid(a, a_grid, b, p0))
    end
    states, d
end

"""
    _predict_trace(noiseparams, a, a_grid, p0::Vector, reporter, traces)

"""
function _predict_trace(noiseparams::Vector, Ngrid::Int, a::Matrix, a_grid::Matrix, p0::Vector, reporter, traces)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        d = set_d(noiseparams[i], reporter, Ngrid)
        b = set_b(traces[i], d)
        push!(states, viterbi_grid(a, a_grid, b, p0))
        push!(d, d)
    end
    states, d
end

"""
    _predict_trace(r::Vector, noiseparams, pgrid, Ngrid, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _predict_trace(r::Vector, noiseparams::Vector, pgrid::Vector, Ngrid::Int, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        a, p0 = make_ap(r[i], interval, components, method)
        a_grid = make_a_grid(pgrid, Ngrid)
        di = set_d(noiseparams[i], reporter, Ngrid)
        b = set_b(traces[i], di)
        push!(states, viterbi_grid(a, a_grid, b, p0))
        push!(d, di)
    end
    states, d
end

"""
    _predict_trace(r, couplingStrength, noiseparams, pgrid, Ngrid, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)

"""
function _predict_trace(r::Vector, couplingStrength::Vector, noiseparams::Vector, pgrid::Vector, Ngrid::Int, interval::Float64, components::AbstractComponents, reporter, traces, method=:auto)
    states = Vector{Int}[]
    d = Vector[]
    for i in eachindex(traces)
        a, p0 = make_ap(r[i], couplingStrength[i], interval, components, method)
        a_grid = make_a_grid(pgrid, Ngrid)
        d = set_d(noiseparams[i], reporter, Ngrid)
        b = set_b(traces[i], d)
        push!(states, viterbi_grid(a, a_grid, b, p0))
    end
    states, d
end



"""
    predict_trace(r, components, reporter, interval, trace, method)

"""
# no traits
function predict_trace(r::Tuple{T1,T2}, components::TComponents, reporter::HMMReporter, interval, trace, method=:auto) where {T1,T2}
    r, noiseparams = r
    a, p0 = make_ap(r, interval, components, method)
    d = set_d(noiseparams, reporter)
    _predict_trace(a, p0, d, trace[1])
end

# coupled
function predict_trace(r::Tuple{T1,T2,T3}, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    a, p0 = make_ap(rates, couplingStrength, interval, components, method)
    observed_units = findall(rp -> rp.n > 0, reporter)
    isempty(observed_units) && throw(ArgumentError("predict_trace: no observed units in coupled reporter"))
    noiseparams_obs = [noiseparams[i] for i in observed_units]
    reporter_obs = reporter[observed_units]
    d = set_d(noiseparams_obs, reporter_obs)
    _predict_trace(a, p0, d, trace[1])
end

function predict_trace(r::Tuple{T1,T2,T3}, components::TCoupledFullComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    coupling_rates = [couplingStrength[k] * rates[components.targets[k][1]][components.targets[k][2]]
                      for k in eachindex(components.targets)]
    a, p0 = make_ap(rates, coupling_rates, interval, components, method)
    observed_units = findall(rp -> rp.n > 0, reporter)
    isempty(observed_units) && throw(ArgumentError("predict_trace: no observed units in coupled reporter"))
    noiseparams_obs = [noiseparams[i] for i in observed_units]
    reporter_obs = reporter[observed_units]
    d = set_d(noiseparams_obs, reporter_obs)
    _predict_trace(a, p0, d, trace[1])
end

# hierarchical
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6}, components::TComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method::Tuple=(:auto, true)) where {T1,T2,T3,T4,T5,T6}
    rshared, rindividual, noiseshared, noiseindividual, _, _ = r
    a, p0 = make_ap(rshared[1], interval, components, method[1])
    d = set_d(noiseshared[1], reporter)
    if method[2]
        states, observation_dist = _predict_trace(noiseindividual, a, p0, reporter, trace[1])
    else
        states, observation_dist = _predict_trace(rindividual, noiseindividual, interval, components, reporter, trace[1], method[1])
    end
    states, observation_dist
end

# coupled, hierarchical
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method::Tuple=(:auto, true)) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, _, _, couplingshared, couplingindividual = r
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1])
    observed_units = findall(rp -> rp.n > 0, reporter)
    isempty(observed_units) && throw(ArgumentError("predict_trace: no observed units in coupled reporter"))
    reporter_obs = reporter[observed_units]
    noiseshared_obs = [noiseshared[1][i] for i in observed_units]
    noiseindividual_obs = [[ni[i] for i in observed_units] for ni in noiseindividual]
    d = set_d(noiseshared_obs, reporter_obs)
    if method[2]
        states, observation_dist = _predict_trace(noiseindividual_obs, a, p0, reporter_obs, trace[1])
    else
        states, observation_dist = _predict_trace(rindividual, couplingindividual, noiseindividual_obs, interval, components, reporter_obs, trace[1])
    end
    states, observation_dist
end

# coupled full, hierarchical
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TCoupledFullComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method::Tuple=(:auto, true)) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, _, _, couplingshared, couplingindividual = r
    coupling_rates_shared = [couplingshared[1][k] * rshared[1][components.targets[k][1]][components.targets[k][2]]
                             for k in eachindex(components.targets)]
    a, p0 = make_ap(rshared[1], coupling_rates_shared, interval, components, method[1])
    observed_units = findall(rp -> rp.n > 0, reporter)
    isempty(observed_units) && throw(ArgumentError("predict_trace: no observed units in coupled reporter"))
    reporter_obs = reporter[observed_units]
    noiseshared_obs = [noiseshared[1][i] for i in observed_units]
    noiseindividual_obs = [[ni[i] for i in observed_units] for ni in noiseindividual]
    d = set_d(noiseshared_obs, reporter_obs)
    if method[2]
        states, observation_dist = _predict_trace(noiseindividual_obs, a, p0, reporter_obs, trace[1])
    else
        states, observation_dist = _predict_trace(rindividual, couplingindividual, noiseindividual_obs, interval, components, reporter_obs, trace[1])
    end
    states, observation_dist
end

# forced
function predict_trace(r::Tuple{T1,T2,T3}, components::TForcedComponents, reporter::HMMReporter, interval, trace, method=:auto) where {T1,T2,T3}
    rates, noiseparams, couplingStrength = r
    a, p0 = make_ap(rates, couplingStrength, interval, components, method)
    d = (1, set_d(noiseparams, reporter))
    _predict_trace(a, p0, d, trace[1])
end

# forced, hierarchical
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, components::TForcedComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method::Tuple=(:auto, true)) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, _, _, couplingshared, couplingindividual = r
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1])
    d = (1, set_d(noiseshared[1], reporter))
    if method[2]
        states, observation_dist = _predict_trace_forced(noiseindividual, a, p0, reporter, trace[1])
    else
        states, observation_dist = _predict_trace(rindividual, couplingindividual, noiseindividual, interval, components, reporter, trace[1])
    end
    states, observation_dist
end

### grid trait likelihoods
"""
    predict_trace(r, pgrid, Ngrid, components, reporter, interval, trace, method)
    
"""
# grid
function predict_trace(r::Tuple{T1,T2,T3}, Ngrid::Int, components::TComponents, reporter::HMMReporter, interval, trace, method=:auto) where {T1,T2,T3}
    r, noiseparams, pgrid = r
    a, p0 = make_ap(r, interval, components, method)
    a_grid = make_a_grid(pgrid[1], Ngrid)
    d = set_d(noiseparams, reporter, Ngrid)
    _predict_trace(a, a_grid, p0, d, trace[1])
end

# coupled, grid
function predict_trace(r::Tuple{T1,T2,T3,T4}, Ngrid::Int, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval, trace, method=:auto) where {T1,T2,T3,T4}
    r, noiseparams, couplingStrength, pgrid = r
    a, p0 = make_ap(r, couplingStrength, interval, components, method)
    a_grid = make_a_grid(pgrid[1][1], Ngrid)
    d = set_d(noiseparams, reporter, Ngrid)
    _predict_trace(a, a_grid, p0, d, trace[1])
end

# hierarchical, grid
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8}, Ngrid::Int, components::TComponents, reporter::HMMReporter, interval::Float64, trace::Tuple, method=(:auto, true)) where {T1,T2,T3,T4,T5,T6,T7,T8}
    rshared, rindividual, noiseshared, noiseindividual, pindividual, rhyper, pgridshared, pgridindividual = r
    a, p0 = make_ap(rshared[1], interval, components, method[1])
    a_grid = make_a_grid(pgridshared[1][1], Ngrid)
    d = set_d(noiseshared[1], reporter)
    if method[2]
        _predict_trace(noiseindividual, a, a_grid, p0, d, trace[1])
    else
        _predict_trace(rindividual, noiseindividual, pgridindividual, Ngrid, interval, components, reporter, trace[1])
    end
end

# coupled, hierarchical, grid
function predict_trace(r::Tuple{T1,T2,T3,T4,T5,T6,T7,T8,T9,T10}, Ngrid::Int, components::TCoupledComponents, reporter::Vector{HMMReporter}, interval::Float64, trace::Tuple, method=(:auto, true)) where {T1,T2,T3,T4,T5,T6,T7,T8,T9,T10}
    rshared, rindividual, _, noiseindividual, _, _, couplingshared, couplingindividual, pgridshared, pgridindividual = r
    a, p0 = make_ap(rshared[1], couplingshared[1], interval, components, method[1])
    a_grid = make_a_grid(pgridshared[1][1], Ngrid)
    d = set_d(noiseshared[1], reporter)
    if method[2]
        _predict_trace(noiseindividual, a, a_grid, p0, d, trace[1])
    else
        _predict_trace(rindividual, couplingindividual, noiseindividual, pgridindividual, Ngrid, interval, components, reporter, trace[1])
    end
end


function predict_trace(param, data, model::AbstractGRSMmodel)
    r = prepare_rates(param, model)
    if hastrait(model, :grid)
        predict_trace(r, model.trait.grid.ngrid, model.components, model.reporter, data.interval, data.trace, model.method)
    else
        predict_trace(r, model.components, model.reporter, data.interval, data.trace, model.method)
    end
end


"""
expected_transitions(α, a, b, β, N, T)

returns ξ and γ 
ξ[i,j,t] = P(q[t] = S[i], q[t+1] = S[j] | O, λ)
γ[i,t] = ∑_j ξ[i,j,t]
"""
function expected_transitions(α, a, b, β, N, T)
    ξ = Array{Float64}(undef, N, N, T - 1)
    γ = Array{Float64}(undef, N, T - 1)
    @inbounds for t in 1:T-1
        for j = 1:N
            for i = 1:N
                ξ[i, j, t] = α[i, t] * a[i, j] * b[j, t+1] * β[j, t+1]
            end
        end
        S = sum(ξ[:, :, t])
        ξ[:, :, t] = S == 0.0 ? zeros(N, N) : ξ[:, :, t] / S
        γ[:, t] = sum(ξ[:, :, t], dims=2)
    end
    return ξ, γ
end

"""
    expected_transitions_log(logα, a, b, logβ, N, T)

Compute expected transition counts using log-space forward and backward variables.

# Arguments
- `logα`: Log forward variable matrix
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `logβ`: Log backward variable matrix
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Tuple{Array{Float64,3}, Array{Float64,2}}`: (ξ, γ) where ξ[i,j,t] = P(q_t = S_i, q_{t+1} = S_j | O, λ) and γ[i,t] = ∑_j ξ[i,j,t]
"""
function expected_transitions_log(logα, a, b, logβ, N, T)
    ξ = Array{Float64}(undef, N, N, T - 1)
    γ = Array{Float64}(undef, N, T - 1)
    @inbounds for t in 1:T-1
        for j = 1:N
            for i = 1:N
                ξ[i, j, t] = logα[i, t] + log(a[i, j]) + log(b[j, t+1]) + logβ[j, t+1]
            end
        end
        S = logsumexp(ξ[:, :, t])
        ξ[:, :, t] .-= S
        for i in 1:N
            γ[i, t] = logsumexp(ξ[i, :, t])
        end
    end
    return ξ, γ
end
"""
    expected_a(a, b, p0, N, T)

Compute expected transition probability matrix from observations.

# Arguments
- `a`: Current transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Matrix{Float64}`: Expected transition probability matrix computed from forward-backward algorithm
"""
function expected_a(a, b, p0, N, T)
    α, C = forward(a, b, p0, N, T)
    β = backward(a, b, C, N, T)
    ξ, γ = expected_transitions(α, a, b, β, N, T)
    expected_a(ξ, γ, N)
end
"""
    expected_a(ξ, γ, N)

Compute expected transition probability matrix from expected transition counts.

# Arguments
- `ξ`: Expected transition counts array of size (N, N, T-1)
- `γ`: Expected state counts array of size (N, T-1)
- `N::Int`: Number of states

# Returns
- `Matrix{Float64}`: Expected transition probability matrix where a[i,j] = ∑_t ξ[i,j,t] / ∑_t γ[i,t]
"""
function expected_a(ξ, γ, N::Int)
    a = zeros(N, N)
    ξS = sum(ξ, dims=3)
    γS = sum(γ, dims=2)
    @inbounds for i in 1:N, j in 1:N
        a[i, j] = ξS[i, j] / γS[i]
    end
    return a
end
function expected_a_log(a, b, p0, N, T)
    α = forward_log(a, b, p0, N, T)
    β = backward_log(a, b, N, T)
    ξ, γ = expected_transitions_log(α, a, b, β, N, T)
    expected_a_log(ξ, γ, N)
end

function expected_a_log(ξ, γ, N::Int)
    a = zeros(N, N)
    ξS = zeros(N, N)
    γS = zeros(N)
    for i in 1:N
        for j in 1:N
            ξS[i, j] = logsumexp(ξ[i, j, :])
        end
        γS[i] = logsumexp(γ[i, :])
    end
    for i in 1:N, j in 1:N
        a[i, j] = ξS[i, j] - γS[i]
    end
    return a
end

function expected_a_loop(a, b, p0, N, T)
    α = forward_loop(a, b, p0, N, T)
    β = backward_loop(a, b, N, T)
    ξ, γ = expected_transitions(α, a, b, β, N, T)
    expected_rate(ξ, γ, N)
end

"""
    viterbi_log(loga, logb, logp0, N, T)

returns maximum likelihood state path using Viterbi algorithm
"""
function viterbi_log(loga, logb, logp0, N, T)
    ϕ = similar(logb)
    ψ = similar(ϕ)
    q = Vector{Int}(undef, T)
    ϕ[:, 1] = logp0 + logb[:, 1]
    ψ[:, 1] .= 0
    @inbounds for t in 2:T
        for j in 1:N
            # m, ψ[j, t] = findmax(ϕ[:, t-1] + loga[:, j])  # allocates N-vector each iteration
            # ϕ[j, t] = m + logb[j, t]
            best = -Inf
            bestk = 1
            for k in 1:N
                v = ϕ[k, t-1] + loga[k, j]
                if v > best
                    best = v
                    bestk = k
                end
            end
            ψ[j, t] = bestk
            ϕ[j, t] = best + logb[j, t]
        end
    end
    q[T] = argmax(ϕ[:, T])
    @inbounds for t in T-1:-1:1
        q[t] = ψ[q[t+1], t+1]
    end
    return q
end

function viterbi(a::Vector{T1}, b::Vector{T2}, p0, N, T) where {T1<:AbstractArray,T2<:AbstractArray}
    logb = log.(max.(b[2], 0.0))
    ϕ = similar(logb)
    ψ = similar(ϕ)
    q = Vector{Int}(undef, T)
    if ~b[1][1]
        ϕ[:, 1] = log.(max.(p0[1], 0.0)) .+ logb[:, 1]
    else
        ϕ[:, 1] = log.(max.(p0[2], 0.0)) .+ logb[:, 1]
    end
    ψ[:, 1] .= 0
    @inbounds for t in 2:T
        for j in 1:N
            # if !b[1][1]                                                              # allocates N-vector each iteration
            #     m, ψ[j, t] = findmax(ϕ[:, t-1] + log.(max.(a[1][:, j], 0.0)))
            # else
            #     m, ψ[j, t] = findmax(ϕ[:, t-1] + log.(max.(a[2][:, j], 0.0)))
            # end
            # ϕ[j, t] = m + logb[j, t]
            acol = b[1][1] ? a[2][:, j] : a[1][:, j]
            best = -Inf
            bestk = 1
            for k in 1:N
                v = ϕ[k, t-1] + log(max(acol[k], 0.0))
                if v > best
                    best = v
                    bestk = k
                end
            end
            ψ[j, t] = bestk
            ϕ[j, t] = best + logb[j, t]
        end
    end
    q[T] = argmax(ϕ[:, T])
    @inbounds for t in T-1:-1:1
        q[t] = ψ[q[t+1], t+1]
    end
    return q



    # α = zeros(N, T)
    # C = Vector{Float64}(undef, T)
    # if ~b[1][1]
    #     α[:, 1] = p0[1] .* b[2][:, 1]
    # else
    #     α[:, 1] = p0[2] .* b[2][:, 1]
    # end
    # C[1] = 1 / max(sum(α[:, 1]), eps(Float64))
    # α[:, 1] *= C[1]
    # for t in 2:T
    #     for j in 1:N
    #         for i in 1:N
    #             forward_inner_operation!(α, a, b, i, j, t)
    #         end
    #     end
    #     C[t] = 1 / max(sum(α[:, t]), eps(Float64))
    #     α[:, t] *= C[t]
    # end
    # return α, C
    # end
end
"""
    viterbi(a, b, p0, N, T)

Find maximum likelihood state sequence using Viterbi algorithm.

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution
- `N`: Number of states
- `T`: Number of time steps

# Returns
- `Vector{Int}`: Most likely state sequence q* = argmax P(q | O, λ)
"""
function viterbi(a, b, p0, N, T)
    loga = log.(max.(a, 0.0))
    logb = log.(max.(b, 0.0))
    logp0 = log.(max.(p0, 0.0))
    viterbi_log(loga, logb, logp0, N, T)
end

"""
    viterbi(a, b, p0)

Find maximum likelihood state sequence using Viterbi algorithm (auto-determine dimensions).

# Arguments
- `a`: Transition probability matrix
- `b`: Emission probability matrix
- `p0`: Initial state distribution

# Returns
- `Vector{Int}`: Most likely state sequence q* = argmax P(q | O, λ)
"""
function viterbi(a, b, p0)
    N, T = size(b)
    viterbi(a, b, p0, N, T)
end

function viterbi(a::Vector{T1}, b::Vector{T2}, p0) where {T1<:AbstractArray,T2<:AbstractArray}
    N, T = size(b[2])
    viterbi(a, b, p0, N, T)
end

"""
    viterbi_grid_log(loga, loga_grid, logb, logp0, Nstate, Ngrid, T)

Find maximum likelihood state sequence for grid-based HMM using Viterbi algorithm in log-space.

# Arguments
- `loga`: Log state transition probability matrix
- `loga_grid`: Log grid transition probability matrix
- `logb`: Log emission probability matrix
- `logp0`: Log initial state distribution
- `Nstate`: Number of states
- `Ngrid`: Number of grid points
- `T`: Number of time steps

# Returns
- `Vector{Int}`: Most likely state sequence q* = argmax P(q | O, λ)
"""
function viterbi_grid_log(loga, loga_grid, logb, logp0, Nstate, Ngrid, T)
    ϕ = similar(logb)
    ψ = similar(ϕ)
    q = Vector{Int}(undef, T)
    ϕ[:, :, 1] = logp0 .+ logb[:, :, 1]
    ψ[:, :, 1] .= 0
    @inbounds for t in 2:T
        for j in 1:Ngrid, i in 1:Nstate
            # m, ψ[i, j, t] = findmax(ϕ[:, :, t-1] .+ loga[:, i] .+ loga_grid[:, j])  # allocates Nstate×Ngrid array each iteration
            # ϕ[i, j, t] = m + logb[i, j, t]
            best = -Inf
            besti, bestj = 1, 1
            for jj in 1:Ngrid, ii in 1:Nstate
                v = ϕ[ii, jj, t-1] + loga[ii, i] + loga_grid[jj, j]
                if v > best
                    best = v
                    besti, bestj = ii, jj
                end
            end
            ψ[i, j, t] = LinearIndices((Nstate, Ngrid))[besti, bestj]
            ϕ[i, j, t] = best + logb[i, j, t]
        end
    end
    q[T] = argmax(ϕ[:, :, T])
    @inbounds for t in T-1:-1:1
        q[t] = ψ[q[t+1], t+1]
    end
    return q
end
"""
    viterbi_grid(a, a_grid, b, p0, Nstate, Ngrid, T)

Find maximum likelihood state sequence for grid-based HMM using Viterbi algorithm.

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix of size (Nstate, Ngrid, T)
- `p0`: Initial state distribution
- `Nstate`: Number of states
- `Ngrid`: Number of grid points
- `T`: Number of time steps

# Returns
- `Vector{Int}`: Most likely state sequence q* = argmax P(q | O, λ)
"""
function viterbi_grid(a, a_grid, b, p0, Nstate, Ngrid, T)
    loga = log.(max.(a, 0.0))
    loga_grid = log.(max.(a_grid, 0.0))
    logb = log.(max.(b, 0.0))
    logp0 = log.(max.(p0, 0.0))
    viterbi_grid_log(loga, loga_grid, logb, logp0, Nstate, Ngrid, T)
end

"""
    viterbi_grid(a, a_grid, b, p0)

Find maximum likelihood state sequence for grid-based HMM using Viterbi algorithm (auto-determine dimensions).

# Arguments
- `a`: State transition probability matrix
- `a_grid`: Grid transition probability matrix
- `b`: Emission probability matrix of size (Nstate, Ngrid, T)
- `p0`: Initial state distribution

# Returns
- `Vector{Int}`: Most likely state sequence q* = argmax P(q | O, λ)
"""
function viterbi_grid(a, a_grid, b, p0)
    Nstate, Ngrid, T = size(b)
    viterbi_grid(a, a_grid, b, p0, Nstate, Ngrid, T)
end

"""
    correlation_functions(rin, transitions, G::Tuple, R, S, insertstep, probfn, coupling, lags::Vector; offset=0.0)

Compute theoretical correlation functions for coupled HMM model.

Computes uncentered cross-correlations and autocorrelations for intensity (with noise), ON states (binary),
and reporter counts (deterministic per state). All correlations are uncentered (E[xy]).

The lag interval is automatically inferred from the `lags` vector as the minimum spacing between consecutive lags.
The transition matrix is constructed to represent transitions over this lag interval, allowing non-integer lags
to be handled via eigendecomposition.

# Arguments
- `rin`: Input rate parameters
- `transitions::Tuple`: Transition definitions for each unit
- `G::Tuple`: Number of gene states for each unit
- `R`: Number of RNA states for each unit (Tuple for coupled models)
- `S`: Number of splice sites for each unit (Tuple for coupled models)
- `insertstep`: Reporter insertion step definitions (Tuple for coupled models)
- `probfn`: Probability function for observation model (e.g., `prob_Gaussian`)
- `coupling::Tuple`: Coupling structure `(unit_model, connections::Vector{ConnectionSpec})`; see `make_coupling` in io.jl.
- `lags::Vector{<:Real}`: Time lags for covariance calculation (positive lags only, monotonic increasing from 0)
  - **Lags must be uniform or multiples of a minimal value** (e.g., [0, 5/3, 10/3, 15/3, ...])
  - The lag interval is inferred as the first spacing: `lags[2] - lags[1]`
  - Lags are converted to step indices (number of intervals): `step_indices = [0, 1, 2, ...]`
  - The transition matrix `a` is constructed for one lag interval, then `a^step_indices[i]` is used
- `offset::Float64=0.0`: Offset added to ON states and reporter counts (default: 0.0)
  - Applied as: ON = float(num_per_state .> 0.0) .+ offset
  - Added for compatibility with experimental data processing conventions

# Returns
- `Tuple` containing (in order, total of 22 values):
  1. `tau`: Time lags (SYMMETRIZED: includes negative lags, format: [-max_lag, ..., -1, 0, 1, ..., max_lag])
  2. `cc`: Cross-correlation function for intensity (SYMMETRIZED: includes negative lags, uncentered E[xy])
  3. `ac1`: Autocorrelation function for intensity unit 1 (positive lags only, NOT symmetrized, uncentered E[xx])
  4. `ac2`: Autocorrelation function for intensity unit 2 (positive lags only, NOT symmetrized, uncentered E[xx])
  5. `m1`: Mean intensity for unit 1
  6. `m2`: Mean intensity for unit 2
  7. `v1`: Variance of intensity for unit 1 (E[O²] - E[O]², includes noise variance)
  8. `v2`: Variance of intensity for unit 2 (E[O²] - E[O]², includes noise variance)
  9. `ccON`: Cross-correlation function for ON states (SYMMETRIZED: includes negative lags, uncentered E[xy])
  10. `ac1ON`: Autocorrelation function for ON states unit 1 (positive lags only, NOT symmetrized, uncentered E[xx])
  11. `ac2ON`: Autocorrelation function for ON states unit 2 (positive lags only, NOT symmetrized, uncentered E[xx])
  12. `m1ON`: Mean ON state probability for unit 1 (with offset applied)
  13. `m2ON`: Mean ON state probability for unit 2 (with offset applied)
  14. `v1`: Variance of intensity for unit 1 (duplicate of #7)
  15. `v2`: Variance of intensity for unit 2 (duplicate of #8)
  16. `ccReporters`: Cross-correlation function for reporter counts (SYMMETRIZED: includes negative lags, uncentered E[xy])
  17. `ac1Reporters`: Autocorrelation function for reporter counts unit 1 (positive lags only, NOT symmetrized, uncentered E[xx])
  18. `ac2Reporters`: Autocorrelation function for reporter counts unit 2 (positive lags only, NOT symmetrized, uncentered E[xx])
  19. `m1Reporters`: Mean reporter count for unit 1 (with offset applied)
  20. `m2Reporters`: Mean reporter count for unit 2 (with offset applied)
  21. `v1Reporters`: Variance of reporter counts for unit 1
  22. `v2Reporters`: Variance of reporter counts for unit 2

# Notes
- **Input lags**: Must be positive lags only (monotonic increasing from 0, e.g., `collect(0:1:60)`)
- **Output lags (tau)**: Symmetric lags including negative values: `[-max_lag, ..., -1, 0, 1, ..., max_lag]`
- **Symmetrized vs. Non-symmetrized**:
  - **Symmetrized** (include negative lags): `cc`, `ccON`, `ccReporters`, `tau`
  - **NOT symmetrized** (positive lags only): `ac1`, `ac2`, `ac1ON`, `ac2ON`, `ac1Reporters`, `ac2Reporters`
  - Autocovariances are symmetric functions (ac(τ) = ac(-τ)), so they can be symmetrized by the caller if needed
- **Intensity covariances**: Use `autocorfn_hmm` to account for noise variance at lag 0 (uses second moment)
- **ON state covariances**: Use `crosscorfn_hmm` (binary: ON² = ON, so no separate second moment needed)
- **Reporter covariances**: Use `crosscorfn_hmm` (deterministic per state, variance only from state transitions)
- **Offset**: Applied to ON states and reporter counts to match experimental data processing
  - ON states: `float(num_per_state .> 0.0) .+ offset` (binary with offset)
  - Reporters: `Float64.(num_per_state) .+ offset` (counts with offset)
- All correlations are **uncentered** (E[xy], NOT E[xy] - E[x]E[y])
- To get covariances, subtract the product of means: C_XY(τ) = R_XY(τ) - E[X]E[Y]
- **Lag convention**: Positive τ in input `lags` means first unit leads second unit
- **Cross-covariance symmetry**: `cc` is computed as `cc12` (unit 1 leads) for positive lags and `cc21` (unit 2 leads) for negative lags, then symmetrized
"""
function _correlation_functions_reference(
    rin,
    transitions,
    G::Tuple,
    R,
    S,
    insertstep,
    probfn,
    coupling,
    lags::Vector;
    offset::Float64=0.0,
    splicetype::String="",
    coupled_stack::Symbol=:full,
    observed_units=nothing,
    noise_per_unit=nothing,
)
    # CoupledFull is the only supported stack for coupled correlation functions.
    coupled_stack === :full || throw(ArgumentError("Only coupled_stack=:full is supported (got $(coupled_stack))"))
    # `splicetype` is a splicing-model element parameter (e.g. "offeject").
    sp_norm = splicetype
    components = TCoupledFullComponents(coupling, transitions, G, R, S, insertstep, sp_norm)
    # Default observed_units to [1, 2] for backward compatibility.
    # Normalize noise_per_unit to match unit count so hidden/latent layouts don't throw bounds errors.
    if isnothing(observed_units)
        observed_units = [1, 2]
    end
    if isnothing(noise_per_unit)
        n_units = length(R)
        # Default trace noise params only for observed units; hidden/unobserved units get none.
        noise_per_unit = fill(0, n_units)
        for i in observed_units
            if 1 <= i <= n_units && R[i] > 0
                noise_per_unit[i] = _emission_noise_count(probfn isa Union{Tuple,AbstractVector} ? probfn[i] : probfn)
            end
        end
    else
        n_units = length(R)
        nv = Int.(collect(noise_per_unit))
        if length(nv) < n_units
            append!(nv, fill(0, n_units - length(nv)))
        elseif length(nv) > n_units
            nv = nv[1:n_units]
        end
        # Enforce hidden/unobserved units as having no emission/noise parameters.
        observed_set = Set(observed_units)
        for i in 1:n_units
            if !(i in observed_set) || R[i] == 0
                nv[i] = 0
            end
        end
        noise_per_unit = nv
    end
    r, couplingStrength, noiseparams = prepare_rates_coupled(rin, coupling, transitions, R, S, insertstep, noise_per_unit)
    
    # For hidden units (R[i]=0), create placeholder reporter vectors
    # For observed units, compute normally but account for coupling
    num_per_state_all = Vector{Int}[]
    for i in eachindex(G)
        if R[i] == 0
            # Hidden units have no reporters
            base = S[i] > 0 ? 3 : 2
            num_states = G[i] * (base^R[i])
            push!(num_per_state_all, zeros(Int, num_states))
        else
            # Observable units - compute normally
            rep = num_reporters_per_state(G[i], R[i], S[i], insertstep[i], Int[], sum)
            push!(num_per_state_all, rep)
        end
    end
    
    # Now expand to account for coupling - only for observed units
    unit_model = coupling[1]
    nT = T_dimension.(G, R, S)
    num_per_state = Vector{Int}[]
    for m in unit_model
        if m in observed_units
            # Use the computed reporter vector for observed units
            rep = num_per_state_all[m]
            # Expand to full coupled state space
            for j in 1:m-1
                rep = repeat(rep, outer=(nT[unit_model[j]],))
            end
            for j in m+1:length(unit_model)
                rep = repeat(rep, inner=(nT[unit_model[j]],))
            end
            push!(num_per_state, rep)
        end
    end
    
    mean_intensity = Vector[]
    second_moment_intensity = Vector[]  # E[O^2|state] for each state
    ON = Vector[]
    reporters = Vector[]
    # Only compute statistics for observed units
    for (idx, i) in enumerate(observed_units)
        if probfn isa Union{Tuple,AbstractVector}
            dists = probfn[i](noiseparams[i], num_per_state[idx], components.N)
        else
            dists = probfn(noiseparams[i], num_per_state[idx], components.N)
        end
        mi = mean.(dists)  # E[O|state]
        vi = var.(dists)   # Var(O|state)
        second_moment = vi .+ mi.^2
        push!(mean_intensity, mi)
        push!(second_moment_intensity, second_moment)

        push!(ON, float(num_per_state[idx] .> 0.0) .+ offset)
        push!(reporters, Float64.(num_per_state[idx]) .+ offset)
    end

    # Infer lag interval from lags vector
    # Lags must be uniform or multiples of a minimal value
    if length(lags) < 2
        lag_interval = lags[1] > 0 ? lags[1] : 1.0
    else
        # Use first spacing as the lag interval (assuming uniform or multiples)
        lag_interval = lags[2] - lags[1]
        if lag_interval <= 0
            error("Lags must be strictly increasing and positive")
        end
        # Verify that all lags are multiples of the interval (within tolerance)
        step_indices = lags ./ lag_interval
        if !all(step -> isapprox(step, round(step), rtol=1e-10), step_indices)
            error("Lags must be uniform or multiples of the lag interval. First spacing: $lag_interval, but found non-multiple lag")
        end
    end

    # Convert lags to step indices (number of intervals)
    # e.g., if lags = [0, 5/3, 10/3, ...] and lag_interval = 5/3, then step_indices = [0, 1, 2, ...]
    step_indices = round.(Int, lags ./ lag_interval)

    # transition matrix a and steady state probabilities p0
    if coupled_stack === :full
        coupling_rates = [couplingStrength[k] * r[components.targets[k][1]][components.targets[k][2]]
                          for k in eachindex(components.targets)]
        a, p0 = make_ap(r, coupling_rates, lag_interval, components)
    else
        a, p0 = make_ap(r, couplingStrength, lag_interval, components)
    end

    # Cross-correlations
    cc12 = crosscorfn_hmm(a, p0, mean_intensity[1], mean_intensity[2], step_indices) 
    cc21 = crosscorfn_hmm(a, p0, mean_intensity[2], mean_intensity[1], step_indices)
    cc = vcat(reverse(cc21), cc12[2:end])

    # Need to account for intensity variance at lag 0 for autocovariance functions
    ac1 = autocorfn_hmm(a, p0, mean_intensity[1], second_moment_intensity[1], step_indices) 
    ac2 = autocorfn_hmm(a, p0, mean_intensity[2], second_moment_intensity[2], step_indices)
    
    # ON state cross-correlation
    # For signals from two different units, cross-correlation is not generally symmetric:
    # C_xy(-tau) = C_yx(tau).
    # Match the empirical convention (x=unit1, y=unit2, with negative lags computing y(t)*x(t+|tau|))
    # by computing both lead/lag directions and then assembling the full symmetric lag grid.
    ccON12 = crosscorfn_hmm(a, p0, ON[1], ON[2], step_indices)
    ccON21 = crosscorfn_hmm(a, p0, ON[2], ON[1], step_indices)
    ccON = vcat(reverse(ccON21), ccON12[2:end])
    ac1ON = crosscorfn_hmm(a, p0, ON[1], ON[1], step_indices)
    ac2ON = crosscorfn_hmm(a, p0, ON[2], ON[2], step_indices)

    # Reporter cross-correlation (same lead/lag convention as ON)
    ccReporters12 = crosscorfn_hmm(a, p0, reporters[1], reporters[2], step_indices)
    ccReporters21 = crosscorfn_hmm(a, p0, reporters[2], reporters[1], step_indices)
    ccReporters = vcat(reverse(ccReporters21), ccReporters12[2:end])
    ac1Reporters = crosscorfn_hmm(a, p0, reporters[1], reporters[1], step_indices)
    ac2Reporters = crosscorfn_hmm(a, p0, reporters[2], reporters[2], step_indices)

    # Means
    m1 = mean_hmm(p0, mean_intensity[1])
    m2 = mean_hmm(p0, mean_intensity[2])
    m1ON = mean_hmm(p0, ON[1])
    m2ON = mean_hmm(p0, ON[2])
    m1Reporters = mean_hmm(p0, reporters[1])
    m2Reporters = mean_hmm(p0, reporters[2])

    # Variances (at step index 0, which corresponds to lag 0)
    zero_step_idx = findfirst(==(0), step_indices)
    v1 = (ac1[zero_step_idx] - m1^2)
    v2 = (ac2[zero_step_idx] - m2^2)
    v1ON = (ac1ON[zero_step_idx] - m1ON^2)
    v2ON = (ac2ON[zero_step_idx] - m2ON^2)
    v1Reporters = (ac1Reporters[zero_step_idx] - m1Reporters^2)
    v2Reporters = (ac2Reporters[zero_step_idx] - m2Reporters^2)
    
    return vcat(-reverse(lags), lags[2:end]), cc, ac1, ac2, m1, m2, v1, v2, ccON, ac1ON, ac2ON, m1ON, m2ON, v1ON, v2ON, ccReporters, ac1Reporters, ac2Reporters, m1Reporters, m2Reporters, v1Reporters, v2Reporters
end

# Preserve four-parameter custom emission defaults; explicit counts/metadata
# take precedence. The mixture named `_6` also carries a seventh mixing weight.
function _emission_noise_count(probfn)
    probfn === prob_ExGaussian && return 5
    probfn === prob_GaussianMixture && return 5
    probfn === prob_GaussianMixture_6 && return 7
    return 4
end

struct HMMCorrelationContext
    components
    rates
    coupling_rates
    noiseparams
    a
    p0
    lags::Vector{Float64}
    tau::Vector{Float64}
    step_indices::Vector{Int}
    propagated_observables::Dict{Vector{Float64},Matrix{Float64}}
    cross_moments::Dict{Tuple{Vector{Float64},Vector{Float64}},Vector{Float64}}
    cache_lock::ReentrantLock
    observed_units::Vector{Int}
    unit_model::Vector{Int}
    unit_reporters::Dict{Int,Vector{Float64}}
    unit_gene_states::Dict{Int,Vector{Float64}}
    mean_intensity::Dict{Int,Vector{Float64}}
    second_moment_intensity::Dict{Int,Vector{Float64}}
    offset::Float64
end

function _correlation_lag_steps(lags::Vector)
    lf = Float64.(lags)
    isempty(lf) && throw(ArgumentError("lags cannot be empty"))
    all(isfinite, lf) || throw(ArgumentError("lags must be finite"))
    iszero(first(lf)) || throw(ArgumentError("lags must begin at zero"))
    all(diff(lf) .> 0) || throw(ArgumentError("lags must be strictly increasing"))
    if length(lf) < 2
        lag_interval = lf[1] > 0 ? lf[1] : 1.0
    else
        lag_interval = lf[2] - lf[1]
        lag_interval > 0 || error("Lags must be strictly increasing and positive")
        raw_steps = lf ./ lag_interval
        all(step -> isapprox(step, round(step), rtol=1e-10), raw_steps) ||
            error("Lags must be uniform or multiples of the lag interval. First spacing: $lag_interval")
    end
    return lf, lag_interval, round.(Int, lf ./ lag_interval)
end

function _expand_unit_vector_to_coupled(local_values, unit::Int, unit_model, nT)
    pos = findfirst(==(unit), collect(unit_model))
    pos === nothing && error("unit $unit is not present in coupling unit_model=$(unit_model)")
    out = collect(local_values)
    for j in 1:pos-1
        out = repeat(out, outer=(nT[j],))
    end
    for j in pos+1:length(unit_model)
        out = repeat(out, inner=(nT[j],))
    end
    return out
end

function _local_gene_state_vector(G::Int, R::Int, S::Int, insertstep::Int)
    n = T_dimension(G, R, S)
    Float64[inverse_state(i, G, R, S, insertstep)[1] for i in 1:n]
end

"""
    build_correlation_context(rates, transitions, G, R, S, insertstep,
                              probfn, coupling, lags; kwargs...)

Prepare one coupled HMM transition matrix, stationary distribution, reporter
observables, and emission moments. Propagated observable vectors and cross-moment
series are cached lazily; dense matrix powers are not stored for every lag.
Reuse the context for many pairs at the same rates. Cache access is synchronized
when pairs are evaluated concurrently.
`noise_per_unit` overrides the inferred built-in emission sizes (Gaussian 4,
exGaussian 5, mixtures 5 or 7); hidden units have zero noise parameters.
"""
function build_correlation_context(
    rin,
    transitions,
    G::Tuple,
    R,
    S,
    insertstep,
    probfn,
    coupling,
    lags::Vector;
    offset::Float64=0.0,
    splicetype::String="",
    coupled_stack::Symbol=:full,
    observed_units=nothing,
    noise_per_unit=nothing,
)
    coupled_stack === :full || throw(ArgumentError("Only coupled_stack=:full is supported (got $(coupled_stack))"))
    components = TCoupledFullComponents(coupling, transitions, G, R, S, insertstep, splicetype)
    unit_model = collect(coupling[1])
    if isnothing(observed_units)
        observed_units = [u for u in unit_model if R[u] > 0]
    else
        observed_units = Int.(collect(observed_units))
    end
    all(u -> u in unit_model && R[u] > 0, observed_units) ||
        throw(ArgumentError("observed_units must identify units with reporters in coupling[1]"))
    allunique(observed_units) || throw(ArgumentError("observed_units must be distinct"))

    if isnothing(noise_per_unit)
        n_units = length(R)
        noise_per_unit = fill(0, n_units)
        for i in observed_units
            if 1 <= i <= n_units && R[i] > 0
                noise_per_unit[i] = _emission_noise_count(probfn isa Union{Tuple,AbstractVector} ? probfn[i] : probfn)
            end
        end
    else
        n_units = length(R)
        nv = Int.(collect(noise_per_unit))
        if length(nv) < n_units
            append!(nv, fill(0, n_units - length(nv)))
        elseif length(nv) > n_units
            nv = nv[1:n_units]
        end
        observed_set = Set(observed_units)
        for i in 1:n_units
            if !(i in observed_set) || R[i] == 0
                nv[i] = 0
            end
        end
        noise_per_unit = nv
    end

    r, couplingStrength, noiseparams = prepare_rates_coupled(rin, coupling, transitions, R, S, insertstep, noise_per_unit)
    nT = collect(T_dimension(G, R, S, Tuple(unit_model)))

    unit_reporters = Dict{Int,Vector{Float64}}()
    unit_gene_states = Dict{Int,Vector{Float64}}()
    for unit in unit_model
        if R[unit] == 0
            local_reporters = zeros(Float64, T_dimension(G[unit], R[unit], S[unit]))
        else
            local_reporters = Float64.(num_reporters_per_state(G[unit], R[unit], S[unit], insertstep[unit], Int[], sum))
        end
        unit_reporters[unit] = Float64.(_expand_unit_vector_to_coupled(local_reporters, unit, unit_model, nT)) .+ offset
        unit_gene_states[unit] = Float64.(_expand_unit_vector_to_coupled(_local_gene_state_vector(G[unit], R[unit], S[unit], insertstep[unit]), unit, unit_model, nT))
    end

    mean_intensity = Dict{Int,Vector{Float64}}()
    second_moment_intensity = Dict{Int,Vector{Float64}}()
    for unit in observed_units
        haskey(unit_reporters, unit) || continue
        dists = if probfn isa Union{Tuple,AbstractVector}
            probfn[unit](noiseparams[unit], Int.(round.(unit_reporters[unit] .- offset)), components.N)
        else
            probfn(noiseparams[unit], Int.(round.(unit_reporters[unit] .- offset)), components.N)
        end
        mi = mean.(dists)
        vi = var.(dists)
        mean_intensity[unit] = mi
        second_moment_intensity[unit] = vi .+ mi.^2
    end

    lf, lag_interval, step_indices = _correlation_lag_steps(lags)
    coupling_rates = [couplingStrength[k] * r[components.targets[k][1]][components.targets[k][2]]
                      for k in eachindex(components.targets)]
    a, p0 = make_ap(r, coupling_rates, lag_interval, components)
    tau = vcat(-reverse(lf), lf[2:end])

    HMMCorrelationContext(
        components,
        r,
        coupling_rates,
        noiseparams,
        a,
        p0,
        lf,
        tau,
        step_indices,
        Dict{Vector{Float64},Matrix{Float64}}(),
        Dict{Tuple{Vector{Float64},Vector{Float64}},Vector{Float64}}(),
        ReentrantLock(),
        observed_units,
        unit_model,
        unit_reporters,
        unit_gene_states,
        mean_intensity,
        second_moment_intensity,
        Float64(offset),
    )
end

function _correlation_spec_parts(spec)
    if spec isa NamedTuple
        kind = haskey(spec, :kind) ? spec.kind : error("observable NamedTuple requires :kind")
        unit = haskey(spec, :unit) ? Int(spec.unit) : nothing
        value = haskey(spec, :value) ? spec.value : nothing
        label = haskey(spec, :label) ? String(spec.label) : nothing
        values = haskey(spec, :values) ? spec.values : nothing
        return kind, unit, value, label, values
    elseif spec isa Tuple
        kind = spec[1]
        unit = length(spec) >= 2 && spec[2] !== nothing ? Int(spec[2]) : nothing
        value = length(spec) >= 3 ? spec[3] : nothing
        return kind, unit, value, nothing, nothing
    elseif spec isa AbstractVector
        return :custom, nothing, nothing, nothing, spec
    else
        throw(ArgumentError("unsupported correlation observable spec $(repr(spec)); use e.g. (:ON, 1), (:reporters, 2), (:gene_state, 1, 3), or a NamedTuple"))
    end
end

"""
    correlation_observable_label(spec)
    correlation_observable(context, spec)

Name and construct a state-space observable for correlation analysis. Specs
support ON state, reporter number, intensity, gene state, reporter count,
full-state masks, and custom state vectors.
"""
function correlation_observable_label(spec)
    kind, unit, value, label, _ = _correlation_spec_parts(spec)
    label !== nothing && return label
    if kind === :custom
        return "custom"
    elseif value === nothing
        return string(kind, "_unit", unit)
    else
        return string(kind, "_unit", unit, "_", value)
    end
end

function correlation_observable(ctx::HMMCorrelationContext, spec)
    kind, unit, value, label, values = _correlation_spec_parts(spec)
    outlabel = label === nothing ? correlation_observable_label(spec) : label
    if kind === :custom
        values === nothing && throw(ArgumentError("custom observable requires :values or a vector spec"))
        length(values) == ctx.components.N || throw(ArgumentError("custom observable $(outlabel) has length $(length(values)); expected $(ctx.components.N)"))
        v = Float64.(values)
        return (label=outlabel, values=v, second_moment=v.^2)
    elseif kind === :state_mask
        value === nothing && throw(ArgumentError("state_mask observable requires a collection of full-state indices"))
        mask = Set(Int.(collect(value)))
        v = [i in mask ? 1.0 : 0.0 for i in 1:ctx.components.N]
        return (label=outlabel, values=v, second_moment=v)
    elseif kind === :state_value
        value === nothing && throw(ArgumentError("state_value observable requires values over full coupled states"))
        length(value) == ctx.components.N || throw(ArgumentError("state_value observable has length $(length(value)); expected $(ctx.components.N)"))
        v = Float64.(value)
        return (label=outlabel, values=v, second_moment=v.^2)
    end
    unit === nothing && throw(ArgumentError("observable $(repr(spec)) requires a unit"))
    if kind === :ON || kind === :on
        v = Float64.(ctx.unit_reporters[unit] .> ctx.offset) .+ ctx.offset
        return (label=outlabel, values=v, second_moment=v.^2)
    elseif kind === :reporters || kind === :reporter
        v = ctx.unit_reporters[unit]
        return (label=outlabel, values=v, second_moment=v.^2)
    elseif kind === :intensity
        haskey(ctx.mean_intensity, unit) || throw(ArgumentError("unit $unit has no intensity observable in this context"))
        return (label=outlabel, values=ctx.mean_intensity[unit], second_moment=ctx.second_moment_intensity[unit])
    elseif kind === :gene_state || kind === :G
        value === nothing && throw(ArgumentError("gene_state observable requires a state value"))
        v = Float64.(ctx.unit_gene_states[unit] .== Float64(value))
        return (label=outlabel, values=v, second_moment=v)
    elseif kind === :reporter_count
        value === nothing && throw(ArgumentError("reporter_count observable requires a reporter count"))
        v = Float64.(ctx.unit_reporters[unit] .== Float64(value) + ctx.offset)
        return (label=outlabel, values=v, second_moment=v)
    else
        throw(ArgumentError("unsupported correlation observable kind $(repr(kind))"))
    end
end

function _propagated_correlation_observable(ctx::HMMCorrelationContext, values::Vector{Float64})
    get!(ctx.propagated_observables, values) do
        propagated = Matrix{Float64}(undef, length(values), length(ctx.step_indices))
        current = copy(values)
        next = similar(current)
        step = 0
        for (i, requested_step) in enumerate(ctx.step_indices)
            while step < requested_step
                mul!(next, ctx.a, current)
                current, next = next, current
                step += 1
            end
            propagated[:, i] = current
        end
        propagated
    end
end

function crosscorfn_hmm_cached(ctx::HMMCorrelationContext, x::AbstractVector, y::AbstractVector)
    # Content-based, privately owned keys also distinguish custom observables
    # that happen to share a display label.
    key = (Float64.(x), Float64.(y))
    lock(ctx.cache_lock) do
        moments = get!(ctx.cross_moments, key) do
            propagated = _propagated_correlation_observable(ctx, key[2])
            vec(transpose(key[1] .* ctx.p0) * propagated)
        end
        copy(moments)
    end
end

function autocorfn_hmm_cached(ctx::HMMCorrelationContext, x::AbstractVector, second_moment::AbstractVector)
    ac = crosscorfn_hmm_cached(ctx, x, x)
    zero_idx = findfirst(==(0), ctx.step_indices)
    if zero_idx !== nothing
        ac[zero_idx] = sum(ctx.p0 .* second_moment)
    else
        ac[1] = sum(ctx.p0 .* second_moment)
    end
    return ac
end

_symmetrize_positive_lag(ac) = vcat(reverse(ac), ac[2:end])

"""
    correlate_observables(context, xspec, yspec; trace_center=false, window_lengths=nothing)
    correlate_observables(context, pairs; threaded=false, max_concurrent_jobs=Threads.nthreads(), kwargs...)

Compute cross-correlation, both autocorrelations, means, and variances for two
observables using a cached [`HMMCorrelationContext`](@ref). Positive lag means
`x(t)` against `y(t+lag)`. Raw moments remain unchanged; `trace_center=true`
replaces only the `*_centered` covariances with expected finite-record
mean-subtracted covariances. The context must cover the complete longest window
on a uniform lag grid. Lengths are in frames. The pair-list method can evaluate
pairs concurrently, retaining their input order.
"""
function correlate_observables(ctx::HMMCorrelationContext, xspec, yspec;
    trace_center::Bool=false, window_lengths=nothing)
    x = correlation_observable(ctx, xspec)
    y = correlation_observable(ctx, yspec)
    cc12 = crosscorfn_hmm_cached(ctx, x.values, y.values)
    cc21 = crosscorfn_hmm_cached(ctx, y.values, x.values)
    acx = autocorfn_hmm_cached(ctx, x.values, x.second_moment)
    acy = autocorfn_hmm_cached(ctx, y.values, y.second_moment)
    mx = mean_hmm(ctx.p0, x.values)
    my = mean_hmm(ctx.p0, y.values)
    zero_idx = findfirst(==(0), ctx.step_indices)
    zero_idx === nothing && (zero_idx = 1)
    cc = vcat(reverse(cc21), cc12[2:end])
    ac_x = _symmetrize_positive_lag(acx)
    ac_y = _symmetrize_positive_lag(acy)
    result = (
        x=x.label,
        y=y.label,
        tau=ctx.tau,
        cc=cc,
        ac_x=ac_x,
        ac_y=ac_y,
        cc_centered=cc .- mx * my,
        ac_x_centered=ac_x .- mx^2,
        ac_y_centered=ac_y .- my^2,
        mean_x=mx,
        mean_y=my,
        var_x=acx[zero_idx] - mx^2,
        var_y=acy[zero_idx] - my^2,
    )
    return trace_center ? _center_correlation_result(result, window_lengths) : result
end

function correlate_observables(ctx::HMMCorrelationContext, pairs;
    threaded::Bool=false, max_concurrent_jobs::Integer=Threads.nthreads(), kwargs...)
    _run_correlation_jobs(collect(pairs); threaded=threaded, max_concurrent_jobs=max_concurrent_jobs) do pair
        correlate_observables(ctx, pair[1], pair[2]; kwargs...)
    end
end

function _correlation_legacy_tuple(ctx::HMMCorrelationContext)
    length(ctx.observed_units) >= 2 || throw(ArgumentError("legacy correlations require two observed units"))
    u, v = ctx.observed_units[1:2]
    intensity = correlate_observables(ctx, (:intensity, u), (:intensity, v))
    on = correlate_observables(ctx, (:ON, u), (:ON, v))
    reporters = correlate_observables(ctx, (:reporters, u), (:reporters, v))
    center = (length(ctx.tau) + 1) ÷ 2
    pos(a) = a[center:end]
    return (ctx.tau, intensity.cc, pos(intensity.ac_x), pos(intensity.ac_y),
        intensity.mean_x, intensity.mean_y, intensity.var_x, intensity.var_y,
        on.cc, pos(on.ac_x), pos(on.ac_y), on.mean_x, on.mean_y, on.var_x, on.var_y,
        reporters.cc, pos(reporters.ac_x), pos(reporters.ac_y),
        reporters.mean_x, reporters.mean_y, reporters.var_x, reporters.var_y)
end

"""
    correlation_functions(rates, transitions, G::Tuple, R, S, insertstep, probfn, coupling, lags; kwargs...)

Compute stationary intensity, ON and reporter moments through the shared
observable engine. Returns the historical 22-element tuple, including raw
moments and stationary means. Use `correlate_observables` for arbitrary pairs
and finite-trace centering, or `correlation_functions_centered` for the historical
global mean-centered tuple. Lag values are in minutes and must begin at zero.
"""
function correlation_functions(rin, transitions, G::Tuple, R, S, insertstep,
    probfn, coupling, lags::Vector; kwargs...)
    ctx = build_correlation_context(rin, transitions, G, R, S, insertstep,
        probfn, coupling, lags; kwargs...)
    _correlation_legacy_tuple(ctx)
end

"""
    crosscorfn_hmm(a, p0, meanintensity1, meanintensity2, step_indices)

Compute uncentered cross-correlation function E[X(t)Y(t+τ)] between two signals.

The transition matrix `a` represents transitions over one lag interval. The `step_indices` vector
contains the number of intervals for each lag (e.g., [0, 1, 2, ...] for uniform spacing).
We compute `a^step_indices[i]` for each step index using integer matrix powers.
"""
function crosscorfn_hmm(a, p0, meanintensity1, meanintensity2, step_indices::Vector{Int})
    cc = zeros(length(step_indices))
    m1 = meanintensity1 .* p0
    al = a^step_indices[1]
    if length(step_indices) > 1
        as = a^(step_indices[2] - step_indices[1])
    else
        as = I  # Identity if only one step
    end
    @inbounds for l in eachindex(step_indices)
        for i in eachindex(meanintensity1)
            for j in eachindex(meanintensity2)
                cc[l] += m1[i] * al[i, j] * meanintensity2[j]
            end
        end
        if l < length(step_indices)
            # Compute step difference and multiply al by as raised to that power
            delta = step_indices[l+1] - step_indices[l]
            al *= as^delta
        end
    end
    cc
end
"""
    autocorfn_hmm(a, p0, meanintensity, second_moment_intensity, step_indices)

Compute uncentered autocorrelation function E[X(t)X(t+τ)] for HMM model.
Uses second moment at lag 0 to account for noise variance.
"""
function autocorfn_hmm(a, p0, meanintensity, second_moment_intensity, step_indices::Vector{Int})
    ac = crosscorfn_hmm(a, p0, meanintensity, meanintensity, step_indices)
    # Find step index 0 (should be first)
    zero_idx = findfirst(==(0), step_indices)
    if zero_idx !== nothing
        ac[zero_idx] = sum(p0 .* second_moment_intensity)
    else
        ac[1] = sum(p0 .* second_moment_intensity)
    end
    ac
end


"""
    correlation_functions_centered(rin, transitions, G::Tuple, R, S, insertstep, probfn, coupling, lags::Vector; offset=0.0)

Compute theoretical centered correlation functions for coupled HMM model.

Returns centered correlation functions (E[xy] - E[x]E[y]) by calling `correlation_functions` and subtracting means.
See `correlation_functions` for detailed argument descriptions and return value structure.
"""
function correlation_functions_centered(
    rin,
    transitions,
    G::Tuple,
    R,
    S,
    insertstep,
    probfn,
    coupling,
    lags::Vector;
    offset::Float64=0.0,
    splicetype::String="",
    coupled_stack::Symbol=:full,
    observed_units=nothing,
    noise_per_unit=nothing,
)
    tau, cc, ac1, ac2, m1, m2, v1, v2,
    ccON, ac1ON, ac2ON, m1ON, m2ON, v1ON, v2ON,
    ccReporters, ac1Reporters, ac2Reporters,
    m1Reporters, m2Reporters, v1Reporters, v2Reporters = correlation_functions(
        rin, transitions, G, R, S, insertstep, probfn, coupling, lags;
        offset=offset, splicetype=splicetype, coupled_stack=coupled_stack,
        observed_units=observed_units, noise_per_unit=noise_per_unit
    )
    return tau,
        cc .- m1 * m2,
        ac1 .- m1^2,
        ac2 .- m2^2,
        m1, m2, v1, v2,
        ccON .- m1ON * m2ON,
        ac1ON .- m1ON^2,
        ac2ON .- m2ON^2,
        m1ON, m2ON, v1ON, v2ON,
        ccReporters .- m1Reporters * m2Reporters,
        ac1Reporters .- m1Reporters^2,
        ac2Reporters .- m2Reporters^2,
        m1Reporters, m2Reporters, v1Reporters, v2Reporters
end

"""
    crosscov_hmm(a, p0, meanintensity1, meanintensity2, step_indices, m1, m2)

Compute cross-covariance function E[X(t)Y(t+τ)] - E[X]E[Y] between two signals.
"""
function crosscov_hmm(a, p0, meanintensity1, meanintensity2, step_indices::Vector{Int}, m1, m2)
    crosscorfn_hmm(a, p0, meanintensity1, meanintensity2, step_indices) .- m1 .* m2
end

"""
    crosscov_hmm(a, p0, meanintensity1, meanintensity2, step_indices)

Compute cross-covariance function (auto-computes means from p0).
"""
function crosscov_hmm(a, p0, meanintensity1, meanintensity2, step_indices::Vector{Int})
    crosscov_hmm(a, p0, meanintensity1, meanintensity2, step_indices, mean_hmm(p0, meanintensity1), mean_hmm(p0, meanintensity2))
end

"""
    autocov_hmm(a, p0, meanintensity, second_moment_intensity, lags)

Compute autocovariance function E[X(t)X(t+τ)] - E[X]² for HMM model.
Uses second moment at lag 0 to account for noise variance.
"""
function autocov_hmm(a, p0, meanintensity, second_moment_intensity, step_indices::Vector{Int})
    ac = autocorfn_hmm(a, p0, meanintensity, second_moment_intensity, step_indices)
    ac .- mean_hmm(p0, meanintensity) .^ 2
end

"""
    autocov_hmm(r, transitions, G, R, S, insertstep, probfn, lags::Vector)

Compute autocovariance function from rate parameters and model structure.

The lag interval is automatically inferred from the `lags` vector as the minimum spacing between consecutive lags.
"""
function autocov_hmm(r, transitions, G, R, S, insertstep, probfn, lags::Vector)
    components = TComponents(transitions, G, R, S, insertstep, "")
    dists = probfn(r[end-3:end], num_reporters_per_state(G, R, S, insertstep), components.nT)
    mean_intensity = mean.(dists)
    vi = var.(dists)
    # Second moment: E[O^2|state] = Var(O|state) + E[O|state]^2
    second_moment_intensity = vi .+ mean_intensity.^2
    
    # Infer lag interval from lags vector
    # Lags must be uniform or multiples of a minimal value
    if length(lags) < 2
        lag_interval = lags[1] > 0 ? lags[1] : 1.0
    else
        # Use first spacing as the lag interval (assuming uniform or multiples)
        lag_interval = lags[2] - lags[1]
        if lag_interval <= 0
            error("Lags must be strictly increasing and positive")
        end
        # Verify that all lags are multiples of the interval (within tolerance)
        step_indices = lags ./ lag_interval
        if !all(step -> isapprox(step, round(step), rtol=1e-10), step_indices)
            error("Lags must be uniform or multiples of the lag interval. First spacing: $lag_interval, but found non-multiple lag")
        end
    end
    
    # Convert lags to step indices (number of intervals)
    step_indices = round.(Int, lags ./ lag_interval)
    
    a, p0 = make_ap(r, lag_interval, components)
    autocov_hmm(a, p0, mean_intensity, second_moment_intensity, step_indices)
end

"""
    mean_hmm(p0, meanintensity)

Compute mean of signal: E[X] = Σ p0[i] * meanintensity[i]
"""
function mean_hmm(p0, meanintensity)
    sum(p0 .* meanintensity)
end



# function covariance_functions_scaled(rin, transitions, G::Tuple, R, S, insertstep, interval, probfn, coupling, lags::Vector)
#     components = TCoupledComponents(coupling, transitions, G, R, S, insertstep, "")
#     # components = TRGCoupledComponents(coupling, transitions, G, R, S, insertstep, "")
#     sourceStates = [c.sourceState for c in components.modelcomponents]
#     r, couplingStrength, noiseparams = prepare_rates_coupled(rin, sourceStates, transitions, R, S, insertstep, [4, 4])
#     num_per_state = num_reporters_per_state(G, R, S, insertstep, coupling[1])
#     mean_intensity = Vector[]
#     second_moment_intensity = Vector[]  # E[O^2|state] for each state
#     max_intensity = Float64[]
#     ON = Vector[]
#     for i in eachindex(noiseparams)
#         dists = probfn(noiseparams[i], num_per_state[i], components.N)
#         mi = mean.(dists)  # E[O|state]
#         vi = var.(dists)   # Var(O|state)
#         # Second moment: E[O^2|state] = Var(O|state) + E[O|state]^2
#         second_moment = vi .+ mi.^2
#         mmax = max(maximum(mi), 1.0)
#         push!(max_intensity, mmax)
#         push!(mean_intensity, mi / mmax)
#         # Normalize second moment by mmax^2 to match normalized mean_intensity
#         push!(second_moment_intensity, second_moment / (mmax^2))
#         push!(ON, float(num_per_state[i] .> 0.0))
#     end
#     a, p0 = make_ap(r, couplingStrength, interval, components)
#     m1 = mean_hmm(p0, mean_intensity[1])
#     m2 = mean_hmm(p0, mean_intensity[2])
#     mON1 = mean_hmm(p0, ON[1])
#     mON2 = mean_hmm(p0, ON[2])

#     cc12 = crosscov_hmm(a, p0, mean_intensity[1], mean_intensity[2], lags, m1, m2) * max_intensity[1] * max_intensity[2]
#     cc21 = crosscov_hmm(a, p0, mean_intensity[2], mean_intensity[1], lags, m1, m2) * max_intensity[1] * max_intensity[2]
#     # For enhancer-leads convention (positive tau means enhancer leads):
#     # Use ON[2], ON[1] to compute <gene(t)enhancer(t+tau)>, which for positive tau means enhancer leads
#     ccON = crosscov_hmm(a, p0, ON[2], ON[1], lags, mON2, mON1)
#     ac1 = crosscov_hmm(a, p0, mean_intensity[1], mean_intensity[1], lags, m1, m1) * max_intensity[1]^2
#     ac2 = crosscov_hmm(a, p0, mean_intensity[2], mean_intensity[2], lags, m2, m2) * max_intensity[2]^2
#     ac1 = autocov_hmm(a, p0, mean_intensity[1], second_moment_intensity[1], lags) * max_intensity[1]^2
#     ac2 = autocov_hmm(a, p0, mean_intensity[2], second_moment_intensity[2], lags) * max_intensity[2]^2
#     # Variance: E[O^2] - E[O]^2, using second moment for E[O^2]
#     v1 = (sum(p0 .* second_moment_intensity[1]) - m1^2) * max_intensity[1]^2
#     v2 = (sum(p0 .* second_moment_intensity[2]) - m2^2) * max_intensity[2]^2
#     # Scale means back to original scale (m1 and m2 are computed on normalized scale)
#     m1_scaled = m1 * max_intensity[1]
#     m2_scaled = m2 * max_intensity[2]
#     # ac1 = vcat(reverse(ac1), ac1[2:end])
#     # ac2 = vcat(reverse(ac2), ac2[2:end])
#     cc = vcat(reverse(cc21), cc12[2:end])
#     ccON = vcat(reverse(ccON), ccON[2:end])
#     ac1, ac2, cc, ccON, vcat(-reverse(lags), lags[2:end]), m1_scaled, m2_scaled, v1, v2
# end

########################
# Old functions
########################
"""
    predicted_statepath(r::Vector, N::Int, elementsT, noiseparams, reporters_per_state, probfn, T::Int, interval)
    predicted_statepath(r, tcomponents, reporter, T, interval)

return predicted state path using Viterbi algorithm
"""
# function predicted_statepath(trace, interval, r::Vector, N::Int, elementsT, noiseparams, reporters_per_state, probfn)
#     loga, logp0 = make_logap(r, interval, elementsT, N)
#     logb = set_logb(trace, r[end-noiseparams+1:end], reporters_per_state, probfn)
#     viterbi_log(loga, logb, logp0, N, length(trace))
# end

# function predicted_statepath(trace, interval, r, tcomponents, reporter)
#     predicted_statepath(trace, interval, r, tcomponents.nT, tcomponents.elementsT, reporter.n, reporter.per_state, reporter.probfn)
# end

# function predicted_statepath(trace, interval, model::AbstractGeneTransitionModel)
#     tcomponents = tcomponent(model)
#     predicted_statepath(trace, interval, model.rates, tcomponents.nT, tcomponents.elementsT, model.reporter.n, model.reporter.per_state, model.reporter.probfn)
# end

function predicted_state(r, N, components, reporter, interval, trace)
    a, p0 = make_ap(r, interval, components)
    b = set_logb(trace, r[end-reporter.n+1:end], reporter.per_state, reporter.probfn, N)
    viterbi(a, b, p0, N, length(trace))
end

function predicted_states(r::Vector, nT, components::TComponents, n_noiseparams::Int, reporters_per_state, probfn, interval, traces)
    states = Vector{Int}[]
    observation_dist = Vector[]
    a, p0 = make_ap(r, interval, components)
    d = probfn(r[end-n_noiseparams+1:end], reporters_per_state, nT)
    for t in traces
        T = length(t)
        b = set_b(t, r[end-n_noiseparams+1:end], reporters_per_state, probfn, nT)
        spath = viterbi(a, b, p0, nT, T)
        push!(states, spath)
        # push!(observation_dist, [mean(d[s]) for s in spath])
        push!(observation_dist, [d[s] for s in spath])
    end
    states, observation_dist
end

function predicted_states(r::Matrix, nT, components::TComponents, n_noiseparams::Int, reporters_per_state, probfn, interval, traces)
    states = Vector{Int}[]
    observation_dist = Vector[]
    a, p0 = make_ap(r[:, end], interval, components)
    for (i, t) in enumerate(traces)
        T = length(t)
        b = set_b(t, r[end-n_noiseparams+1:end, i], reporters_per_state, probfn, nT)
        spath = viterbi(a, b, p0, nT, T)
        push!(states, spath)
        d = probfn(r[end-n_noiseparams+1:end, i], reporters_per_state, nT)
        push!(observation_dist, [d[s] for s in spath])
    end
    states, observation_dist
end

"""
    posterior_state_probabilities(a, b, p0)

Return normalized posterior state probabilities at every observation time from
the scaled forward-backward HMM recursion.
"""
function posterior_state_probabilities(a, b, p0)
    N, T = size(b)
    α, C = forward(a, b, p0, N, T)
    β = backward_scaled(a, b, C, N, T)
    γ = α .* β
    @inbounds for t in 1:T
        s = sum(@view γ[:, t])
        if s > 0 && isfinite(s)
            @views γ[:, t] ./= s
        else
            @views γ[:, t] .= inv(N)
        end
    end
    return γ
end

"""
    posterior_burst_probability(trace, rates, components, n_noiseparams,
                                reporters_per_state, probfn, interval; kwargs...)
    posterior_burst_probability(trace, rates, transitions, G, R, S,
                                insertstep, interval; kwargs...)

Compute the posterior probability that reporter number is greater than zero at
each time point in a trace.
"""
function posterior_burst_probability(
    trace,
    r::AbstractVector,
    components::TComponents,
    n_noiseparams::Int,
    reporters_per_state,
    probfn,
    interval;
    method=:auto,
)
    rr = collect(r)
    a, p0 = make_ap(rr, interval, components, method)
    noiseparams = rr[end-n_noiseparams+1:end]
    b = set_b(trace, noiseparams, reporters_per_state, probfn, components.nT)
    γ = posterior_state_probabilities(a, b, p0)
    burst_states = findall(>(0), reporters_per_state)
    return vec(sum(@view γ[burst_states, :]; dims=1))
end

function posterior_burst_probability(
    trace,
    r::AbstractVector,
    transitions::Tuple,
    G::Int,
    R::Int,
    S::Int,
    insertstep::Int,
    interval;
    n_noiseparams::Int=4,
    onstates=Int[],
    probfn=prob_Gaussian,
    splicetype::String="",
    method=:auto,
)
    components = TComponents(transitions, G, R, S, insertstep, splicetype)
    reporters_per_state = num_reporters_per_state(G, R, S, insertstep, onstates, sum)
    posterior_burst_probability(trace, r, components, n_noiseparams, reporters_per_state, probfn, interval; method=method)
end

"""
    auc_binary_score(scores, truth)

Compute ROC AUC from continuous scores and Boolean labels using average ranks
for ties. Returns `NaN` if either class is absent.
"""
function auc_binary_score(scores, truth)
    s = Float64.(vec(scores))
    y = Bool.(vec(truth))
    length(s) == length(y) || throw(ArgumentError("scores and truth must have the same length"))
    npos = count(y)
    nneg = length(y) - npos
    (npos == 0 || nneg == 0) && return NaN

    order = sortperm(s)
    ranks = zeros(Float64, length(s))
    i = 1
    while i <= length(s)
        j = i
        while j < length(s) && s[order[j+1]] == s[order[i]]
            j += 1
        end
        ranks[order[i:j]] .= (i + j) / 2
        i = j + 1
    end
    return (sum(ranks[y]) - npos * (npos + 1) / 2) / (npos * nneg)
end

"""
    burst_prediction_auc(traces, rates, transitions, G, R, S, insertstep,
                         interval; kwargs...)

Evaluate burst-state recovery on simulated traces. Posterior burst
probabilities are scored against the simulated reporter-number ground truth,
returning pooled and per-trace ROC AUC summaries.
"""
function burst_prediction_auc(
    traces,
    r::AbstractVector,
    transitions::Tuple,
    G::Int,
    R::Int,
    S::Int,
    insertstep::Int,
    interval;
    n_noiseparams::Int=4,
    onstates=Int[],
    probfn=prob_Gaussian,
    splicetype::String="",
    method=:auto,
    intensity_col::Int=1,
    reporter_col::Int=2,
)
    components = TComponents(transitions, G, R, S, insertstep, splicetype)
    reporters_per_state = num_reporters_per_state(G, R, S, insertstep, onstates, sum)
    scores = Float64[]
    truth = Bool[]
    per_trace_auc = Float64[]
    per_trace_n = Int[]
    for tr in traces
        tr isa AbstractMatrix || error("burst_prediction_auc needs simulated trace matrices with intensity and reporter truth")
        intensity = tr[:, intensity_col]
        reporter = tr[:, reporter_col]
        pburst = posterior_burst_probability(intensity, r, components, n_noiseparams, reporters_per_state, probfn, interval; method=method)
        y = reporter .> 0
        append!(scores, pburst)
        append!(truth, y)
        push!(per_trace_auc, auc_binary_score(pburst, y))
        push!(per_trace_n, length(y))
    end
    return (
        auc=auc_binary_score(scores, truth),
        npoints=length(scores),
        npositive=count(truth),
        nnegative=length(truth) - count(truth),
        true_burst_fraction=mean(Float64.(truth)),
        mean_score_positive=any(truth) ? mean(scores[truth]) : NaN,
        mean_score_negative=any(.!truth) ? mean(scores[.!truth]) : NaN,
        per_trace_auc=per_trace_auc,
        per_trace_n=per_trace_n,
        scores=scores,
        truth=truth,
    )
end


function predicted_states(rates::Vector, coupling, transitions, G::Tuple, R, S, insertstep, components, n_noise, reporters_per_state, probfn, interval, traces)
    r, couplingStrength, noiseparams = prepare_rates_coupled(rates, coupling, transitions, R, S, insertstep, n_noise)
    nT = components.N
    a, p0 = make_ap(r, couplingStrength, interval, components)
    states = Array[]
    d = []
    for i in eachindex(noiseparams)
        push!(d, probfn[i](noiseparams[i], reporters_per_state[i], nT))
    end
    for t in traces
        T = size(t, 1)
        b = set_b(t, noiseparams, reporters_per_state, probfn, nT)
        push!(states, viterbi(a, b, p0, nT, T))
    end
    units = Vector[]
    observation_dist = Vector[]
    for s in states
        push!(units, [unit_state(i, G, R, S, coupling[1]) for i in s])
        push!(observation_dist, [[d[i] for d in d] for i in s])
    end
    units, observation_dist
end

function predicted_states(rates::Tuple, coupling, transitions, G::Tuple, R, S, insertstep, components, n_noise, reporters_per_state, probfn, interval, traces)
    nT = components.N
    rshared, noiseparams, couplingStrength = rates
    a, p0 = make_ap(rshared[1], couplingStrength, interval, components)
    states = Array[]
    units = Vector[]
    observation_dist = Vector[]
    for i in eachindex(traces)
        T = size(traces[i], 1)
        b = set_b(traces[i], noiseparams[i], reporters_per_state, probfn, nT)
        spath = viterbi(a, b, p0, nT, T)
        push!(states, spath)
        d = set_d(noiseparams[i], reporters_per_state, probfn, nT)
        push!(units, [unit_state(i, G, R, S, coupling[1]) for i in spath])
        push!(observation_dist, [[d[i] for d in d] for i in spath])
    end
    units, observation_dist
end

function predicted_states_grid(r::Vector, Nstates, Ngrid, components::TComponents, n_noiseparams::Int, reporters_per_state, probfn, interval, traces)
    states = Vector{Int}[]
    observation_dist = Vector[]
    a, p0 = make_ap(r, interval, components)
    a_grid = make_a_grid(r[end], Ngrid)
    d = probfn(r[end-n_noiseparams:end-1], reporters_per_state, Nstates, Ngrid)
    for t in traces
        T = length(t)
        b = set_b_grid(t, d, Nstates, Ngrid)
        spath = viterbi_grid(a, a_grid, b, p0, Nstates, Ngrid, T)
        push!(states, spath)
        # push!(observation_dist, [mean(d[s]) for s in spath])
        push!(observation_dist, [d[s] for s in spath])
    end
    states, observation_dist
end
