using Test, Random, LinearAlgebra, StochasticGene

@testset "Optional joint residence regularization" begin
    SG = StochasticGene
    covariance = (Matrix{Float64}(I, 4, 4) .- 0.25) .* 0.001
    target = [0.1, 0.2, 0.3, 0.4]
    term = JointResidenceRegularizer(target; covariance=covariance)
    @test_throws ArgumentError JointResidenceRegularizer([1, 1, 0, 0]; covariance=covariance)
    @test_throws ArgumentError JointResidenceRegularizer(target; covariance=-covariance)
    @test_throws ArgumentError JointResidenceRegularizer(target; covariance=zeros(4, 4))
    @test_throws ArgumentError JointResidenceRegularizer(target; covariance=covariance, units=(1, 1))
    @test_throws ArgumentError JointResidenceRegularizer(target; covariance=covariance, strength=-1)
    @test_throws ArgumentError SG.MHOptions(2, 0, 10., 1.; regularizers=("bad",))
    @test_throws ArgumentError SG.load_options(Dict(:inference_method=>:nuts, :regularizers=>(term,)))
    @test eval(Meta.parse(repr(term))).target == term.target

    rng = MersenneTwister(47)
    transitions = (([1, 2], [2, 1]), ([1, 2], [2, 1]))
    coupling = ((1, 2), [(2, 2, 1, 1)], [:free])
    rates = vcat([.1, .2, .3, .4, 1., 0., .2, 1., .3],
        [.15, .25, .4, .5, 1., 0., .2, 1., .3], [.5])
    traces = [rand(rng, 8, 2), rand(rng, 10, 2)]
    data = SG.TraceData("regularizer-test", "test", 1., (traces, Float64[], [0., 0.], [1., 1.], [0., 0.]))
    _, model = SG.make_trace_datamodel(data, rates, transitions, (2, 2), (1, 1), (0, 0), (1, 1),
        (SG.prob_Gaussian, SG.prob_Gaussian), 4, "", true, false, coupling)
    param = SG.get_param(model)
    raw = SG.loglikelihood(param, data, model)
    report = regularization_report(param, data, model; regularizers=(term,))
    @test report.loglikelihood == raw[1]
    @test report.pointwise == raw[2]
    @test report.logprior == SG.logprior(param, model)
    @test sum(only(report.fractions)) ≈ 1
    delta = only(report.fractions) .- target
    @test report.penalty ≈ dot(delta, pinv(covariance) * delta) / 2
    @test report.objective ≈ raw[1] + report.logprior - report.penalty
    batched = regularization_report(param, data, model; regularizers=(term,), likelihood_executor=:batched)
    @test batched.loglikelihood ≈ report.loglikelihood
    @test batched.pointwise ≈ report.pointwise
    @test batched.penalty ≈ report.penalty
    doubled = regularization_report(param, data, model; regularizers=(term, term))
    @test doubled.penalty ≈ 2report.penalty
    SG._with_regularizers((term,), data, model) do
        proposed = param .+ 0.02
        current_prior = SG._mh_sampling_prior(param, data, model, SG.MHOptions(2, 0, 10., 1.; regularizers=(term,)))
        @test current_prior ≈ report.logprior - report.penalty
        proposed_report = regularization_report(proposed, data, model; regularizers=term)
        _, _, proposed_penalty = SG._mh_evaluate(proposed, data, model,
            SG.MHOptions(2, 0, 10., 1.; regularizers=(term,)))
        @test proposed_penalty ≈ proposed_report.penalty
        @test current_prior == SG._mh_sampling_prior(param, data, model,
            SG.MHOptions(2, 0, 10., 1.; regularizers=(term,)))
    end
    matching = JointResidenceRegularizer(only(report.fractions); covariance=covariance)
    @test regularization_report(param, data, model; regularizers=matching).penalty < 1e-20
    reverse_term = JointResidenceRegularizer(target; covariance=covariance, units=(2, 1))
    reversed = regularization_report(param, data, model; regularizers=reverse_term)
    @test only(reversed.fractions) ≈ only(report.fractions)[[1, 3, 2, 4]]
    @test !haskey(task_local_storage(), :stochasticgene_regularizers)
    tasks = [Threads.@spawn regularization_report(param, data, model; regularizers=(term,)) for _ in 1:2]
    @test fetch(tasks[1]).penalty == fetch(tasks[2]).penalty
    @test fetch(tasks[1]).fractions[1] !== fetch(tasks[2]).fractions[1]
    @test_throws ErrorException SG._with_regularizers((term,), data, model) do
        error("cleanup")
    end
    @test !haskey(task_local_storage(), :stochasticgene_regularizers)
    zero = JointResidenceRegularizer(target; covariance=covariance, strength=0)
    empty_options = SG.MHOptions(20, 5, 60., 1.)
    zero_options = SG.MHOptions(20, 5, 60., 1.; regularizers=(zero,))
    @test isempty(zero_options.regularizers)
    Random.seed!(92)
    unregularized, _ = SG.metropolis_hastings(data, model, empty_options)
    Random.seed!(92)
    disabled, _ = SG.metropolis_hastings(data, model, zero_options)
    @test unregularized.param == disabled.param
    @test unregularized.ll == disabled.ll
    @test unregularized.accept == disabled.accept
    options = SG.MHOptions(20, 5, 60., 1.; regularizers=(term,))
    Random.seed!(92)
    fit, _ = SG.metropolis_hastings(data, model, options)
    @test fit.total == 20
    @test fit.prior == SG.logprior(fit.param[:, end], model)
    @test fit.llml == SG.loglikelihood(fit.parml, data, model)[1]
    for i in axes(fit.param, 2)
        @test fit.ll[i] == SG.loglikelihood(fit.param[:, i], data, model)[1]
    end
    mktempdir() do folder
        spec = SG.fit_default_spec()
        spec[:regularizers] = (term,)
        file = SG.write_fitfile_full(joinpath(folder, "fit.jl"), spec)
        script = read(file, String)
        @test occursin("regularizers=", script)
        @test occursin("JointResidenceRegularizer", script)
        @test Meta.parseall(script) isa Expr
        SG.write_run_spec_jld2(joinpath(folder, "info_test.toml"), spec)
        loaded = SG.read_run_spec(joinpath(folder, "info_test.jld2"))
        @test only(loaded[:regularizers]).target == term.target
        @test only(loaded[:regularizers]).covariance == term.covariance
        SG._write_regularization_report(folder, data, model, fit,
            (medparam=SG.inverse_transform_params(fit.param[:, end], model),), options)
        @test length(filter(f -> startswith(f, "regularization_") && endswith(f, ".csv"), readdir(folder))) == 1
    end
end

@testset "Optional cross-correlation regularization" begin
    SG = StochasticGene
    lags = Float64[-4, -2, 0, 2, 4]
    target = [-0.002, 0.001, 0.005, 0.002, -0.003]
    cov_mat = Matrix{Float64}(I, 5, 5) .* 1e-4
    term = CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=2.5, units=(1, 2), observable=:reporters)

    @test_throws ArgumentError CrossCorrelationRegularizer(Float64[], Float64[]; covariance=zeros(0, 0))
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target[1:4]; covariance=cov_mat)
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=-cov_mat)
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=zeros(5, 5))
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=[1.0, -1.0, 1.0, 1.0, 1.0])
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=-0.1)
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=cov_mat, observable=:intensity)
    @test_throws ArgumentError CrossCorrelationRegularizer(lags, target; covariance=cov_mat, window_lengths=[1])
    @test CrossCorrelationRegularizer(lags, target; covariance=fill(1e-4, 5)).covariance == cov_mat
    parsed = eval(Meta.parse(repr(term)))
    @test parsed.lags == term.lags
    @test parsed.target == term.target
    @test parsed.covariance == term.covariance
    @test parsed.strength == term.strength
    @test parsed.units == term.units
    @test parsed.observable == term.observable
    @test parsed.trace_center == term.trace_center

    rng = MersenneTwister(123)
    # 3-unit coupled model with an autonomous 2-state hidden driver (unit 3, R=0)
    transitions = (([1, 2], [2, 1]), ([1, 2], [2, 1]), ([1, 2], [2, 1]))
    coupling = ((1, 2, 3), [(3, 2, 1, 1), (3, 2, 2, 1), (1, 2, 2, 1)], [:free, :free, :free])
    r1 = [0.10, 0.20, 0.30, 0.40, 1.0, 0.0, 0.2, 1.0, 0.3]
    r2 = [0.15, 0.25, 0.40, 0.50, 1.0, 0.0, 0.2, 1.0, 0.3]
    r3 = [0.08, 0.12, 1.0, 1.0]
    rates = vcat(r1, r2, r3, [2.0, 2.0, -0.5])
    traces = [rand(rng, 10, 2), rand(rng, 12, 2), rand(rng, 10, 2)]
    win_lengths = [10, 12, 10]
    interval = 1.0
    data = SG.TraceData("cc-reg-test", "test", interval, (traces, Float64[], [0., 0.], [1., 1.], [0., 0.]))
    noisepriors = [[0.0, 0.2, 1.0, 0.3], [0.0, 0.2, 1.0, 0.3], Float64[]]
    _, model = SG.make_trace_datamodel(data, rates, transitions, (2, 2, 2), (1, 1, 0), (0, 0, 0), (1, 1, 0),
        (SG.prob_Gaussian, SG.prob_Gaussian), noisepriors, "", true, false, coupling)
    param = SG.get_param(model)

    # Verify exact match against build_correlation_context + correlate_observables
    ctx = SG.build_correlation_context(rates, transitions, (2, 2, 2), (1, 1, 0), (0, 0, 0), (1, 1, 0),
        (SG.prob_Gaussian, SG.prob_Gaussian), coupling, collect(0.0:interval:11.0); noise_per_unit=(4, 4, 0))
    lag_idx = [findfirst(t -> isapprox(t, l; atol=1e-8), ctx.tau) for l in lags]

    for obs in (:reporters, :ON), tc in (true, false)
        expected_res = SG.correlate_observables(ctx, (obs, 1), (obs, 2);
            trace_center=tc, window_lengths=(tc ? win_lengths : nothing))
        expected_curve = expected_res.cc_centered[lag_idx]
        reg = CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=2.5,
            units=(1, 2), observable=obs, trace_center=tc)
        rep = regularization_report(param, data, model; regularizers=(reg,))
        @test only(rep.predictions) ≈ expected_curve atol=1e-12 rtol=1e-10
        delta = expected_curve .- target
        @test rep.penalty ≈ 2.5 / 2 * dot(delta, pinv(cov_mat) * delta) atol=1e-12 rtol=1e-10
        # Zero penalty when target equals theoretical prediction
        exact_reg = CrossCorrelationRegularizer(lags, expected_curve; covariance=cov_mat, strength=2.5,
            units=(1, 2), observable=obs, trace_center=tc)
        @test regularization_report(param, data, model; regularizers=(exact_reg,)).penalty < 1e-24
    end

    # Verify reversed units (2, 1) flips lag sign and same-unit (1, 1) matches autocovariance
    rep12 = regularization_report(param, data, model; regularizers=(term,))
    rev_term = CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=2.5, units=(2, 1), observable=:reporters)
    rep21 = regularization_report(param, data, model; regularizers=(rev_term,))
    @test only(rep21.predictions) ≈ reverse(only(rep12.predictions)) atol=1e-12

    ac_res = SG.correlate_observables(ctx, (:reporters, 1), (:reporters, 1); trace_center=true, window_lengths=win_lengths)
    ac_term = CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=1.0, units=(1, 1), observable=:reporters)
    rep11 = regularization_report(param, data, model; regularizers=(ac_term,))
    @test only(rep11.predictions) ≈ ac_res.ac_x_centered[lag_idx] atol=1e-12

    # Batched executor, disabled strength=0, MH consistency, and script/JLD2 roundtrip
    batched = regularization_report(param, data, model; regularizers=(term,), likelihood_executor=:batched)
    @test batched.penalty ≈ rep12.penalty atol=1e-12
    @test batched.loglikelihood ≈ rep12.loglikelihood atol=1e-10

    zero_term = CrossCorrelationRegularizer(lags, target; covariance=cov_mat, strength=0.0)
    @test isempty(SG.MHOptions(10, 2, 60., 1.; regularizers=(zero_term,)).regularizers)

    options = SG.MHOptions(15, 3, 60., 1.; regularizers=(term,))
    Random.seed!(77)
    fit, _ = SG.metropolis_hastings(data, model, options)
    @test fit.total == 15
    @test fit.llml == SG.loglikelihood(fit.parml, data, model)[1]
    for i in axes(fit.param, 2)
        @test fit.ll[i] == SG.loglikelihood(fit.param[:, i], data, model)[1]
    end
    mktempdir() do folder
        spec = SG.fit_default_spec()
        spec[:regularizers] = (term,)
        file = SG.write_fitfile_full(joinpath(folder, "fit_cc.jl"), spec)
        script = read(file, String)
        @test occursin("CrossCorrelationRegularizer", script)
        @test Meta.parseall(script) isa Expr
        SG.write_run_spec_jld2(joinpath(folder, "info_cc.toml"), spec)
        loaded = SG.read_run_spec(joinpath(folder, "info_cc.jld2"))
        @test only(loaded[:regularizers]).lags == term.lags
        @test only(loaded[:regularizers]).target == term.target
        SG._write_regularization_report(folder, data, model, fit,
            (medparam=SG.inverse_transform_params(fit.param[:, end], model),), options)
        @test length(filter(f -> startswith(f, "regularization_") && endswith(f, ".csv"), readdir(folder))) == 1
    end
end
