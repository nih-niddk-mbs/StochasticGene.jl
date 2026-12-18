# This file is part of StochasticGene.jl
#
# runtests.jl
#
# Role: **orchestrate** `Pkg.test()` and **assert** outcomes. Reusable scenarios and
# computations called from this file live in `src/test.jl` as exported `test_*` helpers,
# so each check can also be rerun interactively (e.g. `using StochasticGene; test_fit_simrna()`).
#
# Most standalone files under `test/` are developer-focused. The lightweight
# batched forward regression checks are also run by this suite.
#
# Default `Pkg.test()` runs AD checks and other fast tests only. Long MCMC / fit
# integration tests are gated: set environment variable
#   STOCHASTICGENE_FULL_TESTS=1
# when validating the full stack (e.g. after end-to-end AD is confirmed).

using Random
using DelimitedFiles
using Statistics
using CSV
using DataFrames
using StochasticGene
using Test

include("batched_forward_tests.jl")
include("kolmogorov_forward_tests.jl")
include("regularizer_tests.jl")
include("exgaussian_tests.jl")
include("correlation_stack_tests.jl")
include("numerical_master_tests.jl")
include("first_passage_tests.jl")
include("quickstart_tests.jl")

const FULL_TESTS = get(ENV, "STOCHASTICGENE_FULL_TESTS", "0") == "1"

@testset "StochasticGene" begin
    @testset "public API exports" begin
        @test isempty(filter(name -> !isdefined(StochasticGene, name), names(StochasticGene)))
    end


    @testset "maxtime_seconds" begin
        @test StochasticGene.maxtime_seconds(3600) == 3600.0
        @test StochasticGene.maxtime_seconds(3600.0) == 3600.0
        @test StochasticGene.maxtime_seconds("2h") == 7200.0
        @test StochasticGene.maxtime_seconds("90m") == 5400.0
        @test StochasticGene.maxtime_seconds("120") == 120.0
        @test StochasticGene.maxtime_seconds(" 1.5h ") == 5400.0
    end

    @testset "centered coupled HMM correlations" begin
        params = StochasticGene.get_3unit_model_params()
        lags = collect(0.0:10.0:2000.0)
        raw = StochasticGene.correlation_functions(
            params.r, params.transitions, params.G, params.R, params.S,
            params.insertstep, StochasticGene.prob_Gaussian, params.coupling, lags;
            observed_units=params.observed_units,
            noise_per_unit=params.noiseparams,
        )
        centered = StochasticGene.correlation_functions_centered(
            params.r, params.transitions, params.G, params.R, params.S,
            params.insertstep, StochasticGene.prob_Gaussian, params.coupling, lags;
            observed_units=params.observed_units,
            noise_per_unit=params.noiseparams,
        )

        @test length(raw) == 22
        @test length(centered) == length(raw)
        @test centered[1] == raw[1]
        @test centered[2] ≈ raw[2] .- raw[5] * raw[6]
        @test centered[3] ≈ raw[3] .- raw[5]^2
        @test centered[4] ≈ raw[4] .- raw[6]^2
        @test centered[9] ≈ raw[9] .- raw[12] * raw[13]
        @test centered[10] ≈ raw[10] .- raw[12]^2
        @test centered[11] ≈ raw[11] .- raw[13]^2
        @test centered[16] ≈ raw[16] .- raw[19] * raw[20]
        @test centered[17] ≈ raw[17] .- raw[19]^2
        @test centered[18] ≈ raw[18] .- raw[20]^2
        @test abs(centered[9][1]) < 1e-8
        @test abs(centered[9][end]) < 1e-8

        ctx = StochasticGene.build_correlation_context(
            params.r, params.transitions, params.G, params.R, params.S,
            params.insertstep, StochasticGene.prob_Gaussian, params.coupling, lags;
            observed_units=params.observed_units,
            noise_per_unit=params.noiseparams,
        )
        on = StochasticGene.correlate_observables(ctx, (:ON, 1), (:ON, 2))
        reporters = StochasticGene.correlate_observables(ctx, (:reporters, 1), (:reporters, 2))
        intensity = StochasticGene.correlate_observables(ctx, (:intensity, 1), (:intensity, 2))
        @test on.cc ≈ raw[9]
        @test reporters.cc ≈ raw[16]
        @test intensity.cc ≈ raw[2]
        @test on.cc_centered ≈ centered[9]
        @test reporters.cc_centered ≈ centered[16]
        @test intensity.cc_centered ≈ centered[2]

        state_results = [
            StochasticGene.correlate_observables(ctx, (:gene_state, 1, i), (:gene_state, 2, j))
            for i in 1:params.G[1], j in 1:params.G[2]
        ]
        @test sum(result.mean_x for result in state_results[:, 1]) ≈ 1.0
        @test sum(result.mean_y for result in state_results[1, :]) ≈ 1.0
        @test all(sum(result.cc[k] for result in state_results) ≈ 1.0 for k in eachindex(ctx.tau))
        @test all(abs(sum(result.cc_centered[k] for result in state_results)) < 1e-10 for k in eachindex(ctx.tau))
        @test all(abs(result.cc_centered[1]) < 1e-8 for result in state_results)
        @test all(abs(result.cc_centered[end]) < 1e-8 for result in state_results)
        @test_throws ArgumentError StochasticGene.correlate_observables(ctx, (:intensity, 1), (:intensity, 3))

    end

    @testset "finite-trace theoretical centering" begin
        n = 4
        moment = [0.2, 0.3, 0.5, 1.2, 0.7, 0.4, 0.25]
        K = [moment[n + j - i] for i in 1:n, j in 1:n]
        H = [i == j ? 1 - 1 / n : -1 / n for i in 1:n, j in 1:n]
        centered = H * K * H
        expected = [
            mean(centered[i, i + lag] for i in 1:(n - lag))
            for lag in 0:(n - 1)
        ]
        expected_negative = [
            mean(centered[i - lag, i] for i in 1:(n + lag))
            for lag in -(n - 1):-1
        ]
        calculated = finite_trace_center_correlation(moment, n)
        @test calculated ≈ vcat(expected_negative, expected)
        @test finite_trace_center_correlation(moment, [n, n]) ≈ calculated
        @test finite_trace_center_correlation(fill(3.0, 2n - 1), n) ≈ zeros(2n - 1) atol=1e-12
        @test_throws ArgumentError finite_trace_center_correlation(moment, n + 1)
        @test_throws ArgumentError finite_trace_center_correlation(moment, 1)

        mktempdir() do dir
            tau = collect(-3.0:3.0)
            legacy = DataFrame(
                tau=tau,
                cc_ON=moment,
                ac1_ON=moment,
                ac2_ON=moment,
                m_ON1=fill(0.2, 7),
                m_ON2=fill(0.3, 7),
                cc_Reporters=moment,
                ac1_Reporters=moment,
                ac2_Reporters=moment,
                m_Reporters1=fill(0.4, 7),
                mReporters2=fill(0.5, 7),
            )
            infile = joinpath(dir, "crosscorrelation_test.csv")
            CSV.write(infile, legacy)

            trace_centered_file = write_correlation_functions_centered(
                infile; window_lengths=n,
                window_interval=1.0, maxlag=2,
            )
            trace_centered_df = CSV.read(trace_centered_file, DataFrame)
            @test basename(trace_centered_file) == "crosscorrelation-trace-centered_test.csv"
            @test propertynames(trace_centered_df) == vcat(propertynames(legacy),
                [:cc_ON_centered, :ac1_ON_centered, :ac2_ON_centered, :cc_Reporters_centered, :ac1_Reporters_centered, :ac2_Reporters_centered])
            @test trace_centered_df.tau == collect(-2.0:2.0)
            @test trace_centered_df.cc_ON ≈ moment[2:6]
            @test trace_centered_df.cc_ON_centered ≈ calculated[2:6]
            @test_logs (:warn, r"Trace centering was not performed") begin
                @test_throws ArgumentError write_correlation_functions_centered(
                    infile; window_lengths=n + 1, window_interval=1.0,
                )
            end

            global_infile = joinpath(dir, "crosscorrelation-global_equivalent.csv")
            CSV.write(global_infile, legacy)
            from_global_file = write_correlation_functions_centered(
                global_infile; window_lengths=n, window_interval=1.0, maxlag=2,
            )
            from_global_df = CSV.read(from_global_file, DataFrame)
            @test basename(from_global_file) == "crosscorrelation-global-trace-centered_equivalent.csv"
            @test propertynames(from_global_df) == propertynames(trace_centered_df)
            @test from_global_df.cc_ON ≈ moment[2:6]
            @test from_global_df.cc_ON_centered ≈ calculated[2:6]

            second_input = joinpath(dir, "crosscorrelation_second.csv")
            CSV.write(second_input, legacy)
            outputs = write_correlation_functions_centered_folder(
                dir; threaded=true, window_lengths=n, window_interval=1.0,
            )
            @test basename.(outputs) == [
                "crosscorrelation-global-trace-centered_equivalent.csv",
                "crosscorrelation-trace-centered_second.csv",
                "crosscorrelation-trace-centered_test.csv",
            ]
            @test all(isfile, outputs)
            @test_throws ArgumentError write_correlation_functions_centered_folder(joinpath(dir, "missing"))

            general = DataFrame(
                pair=fill("ON_unit1__ON_unit2", 7),
                x=fill("ON_unit1", 7),
                y=fill("ON_unit2", 7),
                tau=tau,
                cc=moment,
                ac_x=moment,
                ac_y=moment,
                cc_centered=moment,
                ac_x_centered=moment,
                ac_y_centered=moment,
                mean_x=fill(0.2, 7),
                mean_y=fill(0.3, 7),
                var_x=fill(1.0, 7),
                var_y=fill(1.0, 7),
            )
            general_input = joinpath(dir, "crosscorrelation-general_test.csv")
            CSV.write(general_input, general)
            general_output = write_correlation_functions_centered(
                general_input; window_lengths=n, window_interval=1.0,
            )
            general_df = CSV.read(general_output, DataFrame)
            @test propertynames(general_df) == propertynames(general)
            @test general_df.cc ≈ moment
            @test general_df.cc_centered ≈ calculated
        end
    end

    @testset "hierarchical split proposal CV expands to sampled parameters" begin
        fittedparam, _, _ = StochasticGene.make_fitted_hierarchical([1, 2, 3, 4, 5], 2, [10, 12], 13, 145)
        reporter = StochasticGene.HMMReporter(4, Int[], StochasticGene.prob_Gaussian, 0, Int[], collect(10:13))
        cv = StochasticGene._assemble_proposalcv(
            fill(0.7, 5),
            fittedparam,
            9,
            reporter,
            nothing;
            proposal_cv_rates=0.05,
            proposal_cv_noise=0.001,
        )
        @test length(fittedparam) == 299
        @test length(cv) == length(fittedparam)
        @test cv[1:5] == fill(0.05, 5)
        @test all(==(0.001), cv[6:end])

        opts = StochasticGene.MHOptions(
            10, 0, 1.0, 1.0;
            proposal_cv_rates=0.05,
            proposal_cv_noise=0.001,
        )
        level_aware = [0.005, 0.05, 0.001]
        @test StochasticGene.effective_initial_proposalcv(level_aware, nothing, opts) === level_aware
    end

    @testset "hierarchical densities use physical parameters" begin
        @test StochasticGene.ll_hierarchy(
            [Float64[] for _ in 1:137], [Float64[], Float64[]], Function[],
        ) == zeros(137)
        mean_positive = 2.0
        cv_positive = 0.5
        mean_signed = -0.2
        cv_signed = 0.1
        individual = [3.0, -0.15]
        contributions = StochasticGene.ll_hierarchy(
            [individual],
            [[mean_positive, mean_signed], [cv_positive, cv_signed]],
            [log, identity],
        )
        expected =
            StochasticGene.logpdf(StochasticGene.LogNormal_meancv(mean_positive, cv_positive), individual[1]) +
            StochasticGene.logpdf(
                StochasticGene.Normal(mean_signed, StochasticGene.sigmanormal(mean_signed, cv_signed)),
                individual[2],
            )
        @test only(contributions) ≈ expected

        # A physical LogNormal density plus the inverse-transform Jacobian is
        # exactly its Normal density in z = log(theta) sampling coordinates.
        z = log(individual[1])
        physical_with_jacobian =
            StochasticGene.logpdf(StochasticGene.LogNormal_meancv(mean_positive, cv_positive), exp(z)) + z
        transformed = StochasticGene.logpdf(
            StochasticGene.Normal(
                StochasticGene.mulognormal(mean_positive, cv_positive),
                StochasticGene.sigmalognormal(cv_positive),
            ),
            z,
        )
        @test physical_with_jacobian ≈ transformed

        hierarchy = StochasticGene.HierarchicalTrait(2, 2, 1, 2, 5, 3, [[1], [3]], Int[], [1, 3])
        rates = [2.0, 10.0, 0.5, 10.0, 3.0, 10.0, 4.0, 10.0]
        _, physical_individuals = StochasticGene.prepare_rates(rates, hierarchy)
        extracted_individuals, hyperparameters =
            StochasticGene.prepare_hyper(rates, physical_individuals, hierarchy)
        @test extracted_individuals == [[3.0], [4.0]]
        @test hyperparameters == [[2.0], [0.5]]

        traces = [zeros(2), zeros(2)]
        data = StochasticGene.TraceData("trace", "gene", 1.0, (traces, Vector[], 0.0, 2, 1.0))
        transitions = ([1, 2], [2, 1], [2, 3], [3, 2])
        noisepriors = [0.0, 0.2, 1.0, 0.2]
        base_mean = [fill(0.01, 4); 0.2; fill(0.6, 3); 1.0; noisepriors]
        prior_mean = [base_mean; fill(0.5, length(base_mean))]
        prior_cv = [fill(0.5, length(base_mean)); fill(2.0, length(base_mean))]
        hierarchy_spec = (2, [10, 11], ())
        initial_rates = StochasticGene.set_rinit(
            Float64[], prior_mean, transitions, 3, 0, 1, noisepriors, 2;
            nhypersets=2,
        )
        model = StochasticGene.load_model(
            data, initial_rates, prior_mean, collect(1:11), (), transitions,
            3, 3, 0, 1, "", 1, prior_cv, Int[], 1.0, 0.01,
            StochasticGene.prob_Gaussian, noisepriors, (StochasticGene.Tsit5(), true),
            hierarchy_spec, (), nothing, true,
        )
        sampled = StochasticGene.get_param(model)
        h = model.trait.hierarchical
        individual_sampled = reshape(sampled[h.paramstart:end], h.nindividualparams, h.nindividuals)
        expected_jacobian = sum(individual_sampled[2, :])
        @test StochasticGene.hierarchy_logabsdetjacobian(sampled, model) ≈ expected_jacobian
        prepared = StochasticGene.prepare_rates(sampled, model)
        @test prepared[5] == [base_mean[[10, 11]], base_mean[[10, 11]]]
        @test prepared[6] == [base_mean[[10, 11]], fill(0.5, 2)]

        components = StochasticGene.get_components(model, data)
        reporter = StochasticGene.get_reporter(model, data)
        hmm_ll, hmm_pointwise = StochasticGene.ll_hmm(
            prepared, components, reporter, data.interval, data.trace, model.method,
        )
        full_ll, full_pointwise = StochasticGene.loglikelihood(sampled, data, model)
        @test full_ll ≈ hmm_ll + StochasticGene.hierarchy_logdensity(prepared, model)
        @test full_pointwise == hmm_pointwise

        ad_ll, ad_pointwise = StochasticGene.loglikelihood_ad(sampled, data, model)
        @test ad_ll ≈ full_ll
        @test ad_pointwise ≈ full_pointwise
        posterior_gradient = StochasticGene.ForwardDiff.gradient(sampled) do p
            first(StochasticGene.loglikelihood_ad(p, data, model)) + StochasticGene.logprior(p, model)
        end
        @test all(isfinite, posterior_gradient)
    end

    @testset "hierarchical CV blocks are positive" begin
        traces = [zeros(2), zeros(2)]
        data = StochasticGene.TraceData("trace", "gene", 1.0, (traces, Vector[], 0.0, 2, 1.0))
        reporter = StochasticGene.HMMReporter(
            4, Int[], StochasticGene.prob_Gaussian, 0, Int[], collect(10:13),
        )
        transforms = StochasticGene.make_ratetransforms(
            data,
            9,
            ([1, 2], [2, 1], [2, 3], [3, 2]),
            3,
            3,
            0,
            1,
            reporter,
            (),
            nothing,
            (2, [10, 12], ()),
            true,
        )
        nbase = 13
        @test all(f === log for f in transforms.f[nbase+1:2nbase])
        @test transforms.f[10] === identity
        @test transforms.f[2nbase+10] === identity
    end

    @testset "shared parameter vocabulary is passive and composable" begin
        spec3 = DatasetSpec(
            :ThreePrime,
            :trace,
            "data/3Prime",
            "3Prime";
            metadata=(sample=:ThreePrime, replicate=:rep1),
            trace_specs=[(unit=1, interval=1.0, start=1.0, t_end=-1.0, zeromedian=true)],
        )
        @test spec3.name == :ThreePrime
        @test spec3.metadata.sample == :ThreePrime
        @test spec3.trace_specs[1].unit == 1

        hierarchy = HierarchySpec(
            HierarchyNode(:top, children=[
                HierarchyNode(:group, key=:sample, levels=[:ThreePrime, :FivePrime], children=[
                    HierarchyNode(:individual, key=:trace_id),
                ]),
            ]);
            parameter_scope=Dict(:G => :top, :initiation => :top, :R => :group, :decay => :top, :noise => :individual),
        )
        @test hierarchy_node_names(hierarchy.root) == [:top, :group, :individual]
        @test Set(hierarchy_parameter_levels(hierarchy)) == Set([:top, :group, :individual])
        path3 = hierarchy_path(hierarchy, (sample=:ThreePrime, trace_id=:trace001))
        @test path3 == (top=:top, group=:ThreePrime, individual=:trace001)
        groups3 = hierarchy_parameter_groups(hierarchy, path3)
        @test groups3[:G] == (top=:top,)
        @test groups3[:initiation] == (top=:top,)
        @test groups3[:R] == (top=:top, group=:ThreePrime)
        @test groups3[:decay] == (top=:top,)
        @test groups3[:noise] == (top=:top, group=:ThreePrime, individual=:trace001)
        @test_throws ArgumentError hierarchy_path(hierarchy, (sample=:OtherPrime, trace_id=:trace001))
        @test_throws ArgumentError hierarchy_path(hierarchy, (sample=:ThreePrime,))

        rna = StochasticGene.RNAData("rna", "MYC", 3, [1.0, 2.0, 1.0], 1.0)
        multidata = MultiDatasetData(
            [rna, rna],
            [(sample=:ThreePrime, trace_id=:trace001), (sample=:FivePrime, trace_id=:trace002)];
            names=[:ThreePrime, :FivePrime],
        )
        @test multidata.names == [:ThreePrime, :FivePrime]
        @test multidata.metadata[2].sample == :FivePrime
        assignments = hierarchy_assignments(hierarchy, multidata)
        @test assignments[1] isa HierarchyAssignment
        @test assignments[1].dataset == :ThreePrime
        @test assignments[1].parameter_groups[:G] == assignments[2].parameter_groups[:G]
        @test assignments[1].parameter_groups[:R] != assignments[2].parameter_groups[:R]
        @test assignments[1].parameter_groups[:noise] != assignments[2].parameter_groups[:noise]

        trace_specs = [
            DatasetSpec(:ThreePrime_trace001, :trace, "data/3Prime", "gene"; metadata=(sample=:ThreePrime, trace_id=:trace001)),
            DatasetSpec(:ThreePrime_trace002, :trace, "data/3Prime", "gene"; metadata=(sample=:ThreePrime, trace_id=:trace002)),
            DatasetSpec(:FivePrime_trace001, :trace, "data/5Prime", "gene"; metadata=(sample=:FivePrime, trace_id=:trace003)),
            DatasetSpec(:FivePrime_trace002, :trace, "data/5Prime", "gene"; metadata=(sample=:FivePrime, trace_id=:trace004)),
        ]
        plan = shared_parameter_cache_plan(
            hierarchy,
            trace_specs;
            transition_families=[:G, :initiation, :R],
            emission_families=[:noise],
        )
        @test plan isa SharedParameterCachePlan
        @test plan.assignment_transition_group == [1, 1, 2, 2]
        @test plan.assignment_emission_group == [1, 2, 3, 4]
        @test n_transition_rate_groups(plan) == 2
        @test n_emission_groups(plan) == 4
        @test plan.transition_group_keys == [
            (top=:top, group=:ThreePrime),
            (top=:top, group=:FivePrime),
        ]
        @test length(plan.emission_group_keys) == 4
        @test_throws ArgumentError shared_parameter_cache_plan(
            assignments;
            transition_families=[:missing_family],
            emission_families=[:noise],
        )
        shared_spec = (
            cache_plan=plan,
            rate_families=Dict(
                :G => collect(1:4),
                :initiation => [5],
                :R => collect(6:8),
                :decay => [9],
                :noise => collect(10:13),
            ),
        )
        trace_data = StochasticGene.TraceData(
            "shared",
            "MYC",
            1.0,
            ([fill(0.1, 4), fill(0.2, 4), fill(0.3, 4), fill(0.4, 4)], [], 0.0, 1),
        )
        base_rates = [fill(0.1, 4); 0.2; fill(0.3, 3); 1.0; 0.0; 0.1; 0.5; 0.2]
        model = StochasticGene.load_model(
            trace_data,
            base_rates,
            base_rates,
            collect(1:13),
            tuple(),
            ([1, 2], [2, 1], [2, 3], [3, 2]),
            3,
            3,
            0,
            1,
            "",
            1,
            fill(1.0, 13),
            Int[],
            1.0,
            0.01,
            StochasticGene.prob_Gaussian,
            [0.0, 0.1, 0.5, 0.2],
            StochasticGene.Tsit5(),
            tuple(),
            tuple(),
            nothing;
            shared_parameters=shared_spec,
            proposal_cv_levels=Dict(:top => 0.01, :group => 0.02, :noise => 0.003),
        )
        @test StochasticGene.hastrait(model, :recursive_hierarchy)
        @test length(model.rates) == 28
        @test model.trait.recursive_hierarchy.assignment_parameter_indices[6, 1] ==
              model.trait.recursive_hierarchy.assignment_parameter_indices[6, 2]
        @test model.trait.recursive_hierarchy.assignment_parameter_indices[6, 1] !=
              model.trait.recursive_hierarchy.assignment_parameter_indices[6, 3]
        @test model.trait.recursive_hierarchy.assignment_parameter_indices[10, 1] !=
              model.trait.recursive_hierarchy.assignment_parameter_indices[10, 2]
        compact = collect(1.0:length(model.rates))
        expanded = shared_assignment_rates(compact, model.trait.recursive_hierarchy)
        @test length(expanded) == 4
        @test all(length.(expanded) .== 13)
        @test expanded[1][1] == expanded[4][1]  # top-level G rate is shared
        @test expanded[1][6] == expanded[2][6]  # group-level R rate is shared within 3Prime
        @test expanded[1][6] != expanded[3][6]  # group-level R rate differs across groups
        @test expanded[1][10] != expanded[2][10]  # individual noise differs per trace
        @test length(shared_transition_group_rates(compact, model.trait.recursive_hierarchy)) == 2
        @test all(length.(shared_transition_group_rates(compact, model.trait.recursive_hierarchy)) .== 9)
        @test length(shared_emission_group_rates(compact, model.trait.recursive_hierarchy)) == 4
        @test all(length.(shared_emission_group_rates(compact, model.trait.recursive_hierarchy)) .== 4)
        prepared_hmm = StochasticGene.prepare_rates_recursive_hmm(
            compact,
            model.trait.recursive_hierarchy,
        )
        @test prepared_hmm.transition_rates ==
              shared_transition_group_rates(compact, model.trait.recursive_hierarchy)
        @test prepared_hmm.emission_params ==
              shared_emission_group_rates(compact, model.trait.recursive_hierarchy)
        @test !hasproperty(prepared_hmm, :assignment_rates)
        @test size(StochasticGene.rlabels(model), 2) == length(model.rates)
        @test any(contains("ThreePrime"), vec(StochasticGene.rlabels(model)))
        output_groups = StochasticGene._shared_operational_rate_groups(model.trait.recursive_hierarchy)
        @test length(output_groups) == 2
        @test [g.label for g in output_groups] == ["ThreePrime", "FivePrime"]
        @test basename(StochasticGene._shared_output_file("rates_shared-key.txt", output_groups[1].label)) == "rates_shared-key-ThreePrime.txt"
        group_labels, group_rows = StochasticGene._shared_rate_group_rows_and_labels(
            model.trait.recursive_hierarchy,
            output_groups[1],
            StochasticGene.rlabels_GRSM(model),
            (expanded,),
        )
        @test size(group_labels, 2) == 17
        @test length(group_rows[1]) == 17
        @test any(contains("trace001"), vec(group_labels))
        @test group_rows[1][10:13] == expanded[1][10:13]
        @test group_rows[1][14:17] == expanded[2][10:13]
        split_cv = model.proposal
        trait = model.trait.recursive_hierarchy
        top_pos = findfirst(==(trait.assignment_parameter_indices[1, 1]), model.fittedparam)
        group_pos = findfirst(==(trait.assignment_parameter_indices[6, 1]), model.fittedparam)
        noise_pos = findfirst(==(trait.assignment_parameter_indices[10, 1]), model.fittedparam)
        @test split_cv[top_pos] == 0.01
        @test split_cv[group_pos] == 0.02
        @test split_cv[noise_pos] == 0.003

        mktempdir() do root
            d3 = joinpath(root, "data", "3Prime")
            d5 = joinpath(root, "data", "5Prime")
            mkpath(d3)
            mkpath(d5)
            for i in 1:2
                writedlm(joinpath(d3, "gene_trace$(i).txt"), [1:6 fill(0.0, 6) fill(0.1 * i, 6)])
                writedlm(joinpath(d5, "gene_trace$(i).txt"), [1:6 fill(0.0, 6) fill(0.2 * i, 6)])
            end
            keyed_shared = (
                kind=:shared,
                levels=hierarchy,
                datasets=DatasetSpec[
                    DatasetSpec(:ThreePrime_gene, :trace, "3Prime", "gene"; metadata=(sample=:ThreePrime,)),
                    DatasetSpec(:FivePrime_gene, :trace, "5Prime", "gene"; metadata=(sample=:FivePrime,)),
                ],
                transition_families=[:G, :initiation, :R, :decay],
                emission_families=[:noise],
                rate_families=shared_spec.rate_families,
            )
            data2, model2, _ = StochasticGene.make_structures(
                base_rates,
                :trace,
                "unused",
                "MYC",
                "cell",
                "gene",
                "results",
                "shared-real-smoke",
                collect(1:13),
                tuple(),
                ([1, 2], [2, 1], [2, 3], [3, 2]),
                3,
                3,
                0,
                1,
                tuple(),
                nothing,
                root,
                1.0,
                6.0,
                base_rates,
                fill(1.0, 13),
                1,
                Int[],
                1.0,
                "",
                StochasticGene.prob_Gaussian,
                [0.0, 0.1, 0.5, 0.2],
                keyed_shared,
                "ml",
                0.01,
                10,
                0,
                1.0,
                1.0,
                StochasticGene.Tsit5(),
                false,
                3,
                1,
                1.0,
                [],
                [],
            )
            @test length(data2.trace[1]) == 4
            @test data2.trace[3] == 0.0
            @test StochasticGene.hastrait(model2, :recursive_hierarchy)
            @test n_transition_rate_groups(model2.trait.recursive_hierarchy.cache_plan) == 2
            @test n_emission_groups(model2.trait.recursive_hierarchy.cache_plan) == 4
        end

        specs = [
            spec3,
            DatasetSpec(:FivePrime, :trace, "data/5Prime", "5Prime"; metadata=(sample=:FivePrime, replicate=:rep1)),
        ]
        @test_throws ArgumentError hierarchy_assignments(hierarchy, specs)
        @test_throws ArgumentError MultiDatasetData([rna], [(sample=:ThreePrime,), (sample=:FivePrime,)])
    end

    @testset "merged-chain maximum likelihood uses log-likelihood sign" begin
        f1 = StochasticGene.Fit(reshape([1.0], 1, 1), [-10.0], [1.0], -10.0, [0.0], [0.0], 0.0, 1, 1)
        f2 = StochasticGene.Fit(reshape([2.0], 1, 1), [-3.0], [2.0], -3.0, [0.0], [0.0], 0.0, 1, 1)
        parml, llml = StochasticGene.find_ml([f1, f2])
        @test parml == [2.0]
        @test llml == -3.0

        merged = StochasticGene.merge_fit([f1, f2])
        @test merged.parml == [2.0]
        @test merged.llml == -3.0
    end

    @testset "NUTS ignores MH samplesteps" begin
        opts = StochasticGene.load_options(Dict(:inference_method => :nuts, :samplesteps => 123_456))
        @test opts isa StochasticGene.NUTSOptions
        @test opts.n_samples == StochasticGene.NUTSOptions().n_samples
        @test opts.n_adapts == StochasticGene.NUTSOptions().n_adapts

        opts_explicit = StochasticGene.load_options(Dict(:inference_method => :nuts, :samplesteps => 123_456, :n_samples => 321))
        @test opts_explicit.n_samples == 321

        opts_warmup_alias = StochasticGene.load_options(Dict(:inference_method => :nuts, :warmupsteps => 222))
        @test opts_warmup_alias.n_adapts == 222
    end

    @testset "MH thinning options" begin
        opts = StochasticGene.load_options(Dict(:inference_method => :mh, :samplestep => 10, :merge_max_gb => 2))
        @test opts isa StochasticGene.MHOptions
        @test opts.sample_stride == 10
        @test opts.merge_max_memory == 2 * 1024^3
        @test_throws ArgumentError StochasticGene.MHOptions(1, 0, 1.0, 1.0; sample_stride=0)
        @test_throws ArgumentError StochasticGene.MHOptions(0, 0, 1.0, 1.0)
        @test_throws ArgumentError StochasticGene.MHOptions(1, -1, 1.0, 1.0)
        @test_throws ArgumentError StochasticGene.MHOptions(1, 0, 0.0, 1.0)
        @test_throws ArgumentError StochasticGene.MHOptions(1, 0, 1.0, 0.0)

        fit = StochasticGene.Fit(reshape(collect(1.0:20.0), 2, 10), collect(1.0:10.0), [1.0, 2.0], 10.0, zeros(1), zeros(1), 0.0, 5, 10)
        thinned = StochasticGene.memory_aware_thin([fit], 200)
        @test thinned[1].param == fit.param[:, [1, 10]]
        @test thinned[1].ll == fit.ll[[1, 10]]
        @test size(StochasticGene.thin_columns(zeros(1, 10); maxcols=4), 2) <= 4
    end

    @testset "MH warmup rescales when covariance is unavailable" begin
        target = 0.27
        shrink = StochasticGene._adaptive_scale_factor(0, 8_000, target)
        @test shrink == 0.5
        @test StochasticGene._scale_adaptive_proposal(0.02, shrink) == 0.01

        grow = StochasticGene._adaptive_scale_factor(4_000, 8_000, target)
        @test 1.0 < grow <= 1.5
        @test StochasticGene._scale_adaptive_proposal(0.005, grow) > 0.005

        covariance = [1.0 0.0; 0.0 1.0]
        @test StochasticGene._scale_adaptive_proposal(covariance, shrink) ≈
              [1.0 0.0; 0.0 1.0] .* shrink^2
        hierarchical = (covariance, 0.001)
        scaled_hierarchical = StochasticGene._scale_adaptive_proposal(hierarchical, shrink)
        @test scaled_hierarchical[1] ≈ covariance .* shrink^2
        @test scaled_hierarchical[2] == 0.001
    end

    @testset "MH acceptance includes asymmetric proposal correction" begin
        param = [2.0]
        paramt = [1.0]
        d = StochasticGene.product_distribution([StochasticGene.Normal(param[1], 0.2)])
        dt = StochasticGene.product_distribution([StochasticGene.Normal(paramt[1], 0.1)])
        expected = StochasticGene.logpdf(dt, param) - StochasticGene.logpdf(d, paramt)
        @test StochasticGene.mhfactor(param, d, paramt, dt) ≈ expected
        @test StochasticGene.mh_log_acceptance_ratio(
            0.0, 0.0, 0.0, 0.0, param, paramt, d, dt, 1.0,
        ) ≈ expected

        mixed_d = StochasticGene.Distribution[
            StochasticGene.MvNormal([0.0, 0.0], [1.0 0.0; 0.0 1.0]),
            StochasticGene.Normal(0.0, 2.0),
        ]
        mixed_dt = StochasticGene.Distribution[
            StochasticGene.MvNormal([0.5, -0.5], [1.0 0.0; 0.0 1.0]),
            StochasticGene.Normal(1.0, 0.5),
        ]
        x = [0.0, 0.0, 0.0]
        xt = [0.5, -0.5, 1.0]
        expected_mixed =
            StochasticGene.logpdf(mixed_dt[1], x[1:2]) +
            StochasticGene.logpdf(mixed_dt[2], x[3]) -
            StochasticGene.logpdf(mixed_d[1], xt[1:2]) -
            StochasticGene.logpdf(mixed_d[2], xt[3])
        @test StochasticGene.mhfactor(x, mixed_d, xt, mixed_dt) ≈ expected_mixed
    end

    @testset "WAIC uses pointwise probabilities and exact chain pooling" begin
        u = log.([0.2, 0.8])
        v = log.([0.8, 0.2])
        @test StochasticGene.logsumexp(u, v) ≈ log.([1.0, 1.0]) atol=1e-14
        @test StochasticGene.logsumexp([-Inf, Inf], [-Inf, 0.0]) == [-Inf, Inf]

        f1 = StochasticGene.Fit(
            reshape([1.0], 1, 1), [0.0], [1.0], 0.0,
            copy(u), zeros(2), copy(u), 1, 0.0, 1, 1,
        )
        f2 = StochasticGene.Fit(
            reshape([2.0], 1, 1), [0.0], [2.0], 0.0,
            copy(v), zeros(2), copy(v), 1, 0.0, 1, 1,
        )
        merged = StochasticGene.merge_fit([f1, f2])
        expected_lppd = fill(log(0.5), 2)
        expected_var = [var([u[i], v[i]]) for i in eachindex(u)]
        @test merged.lppd ≈ expected_lppd
        @test merged.pwaic ≈ expected_var
        @test merged.waic_n == 2

        data = StochasticGene.RNAData("rna", "gene", 2, [2.0, 1.0], 1.0)
        waic, se = StochasticGene.compute_waic(merged.lppd, merged.pwaic, data)
        contributions = -2 .* (expected_lppd .- expected_var)
        @test waic ≈ 2 * contributions[1] + contributions[2]
        expanded = [contributions[1], contributions[1], contributions[2]]
        @test se ≈ sqrt(length(expanded) * var(expanded))
    end

    @testset "hierarchical priors are excluded from WAIC pointwise terms" begin
        logpredictions = [-2.0, -3.0]
        posterior, pointwise = StochasticGene._hierarchical_hmm_result(
            -5.0, -0.5, [-0.2, -0.3], logpredictions,
        )
        @test posterior == -6.0
        @test pointwise === logpredictions
        @test length(pointwise) == 2
    end

    @testset "MCMC diagnostics remain finite for anticorrelation" begin
        samples = reshape(repeat([0.0, 1.0], 100), 1, :)
        ess = StochasticGene.compute_ess(samples)
        mcse = StochasticGene.compute_mcse(samples)
        @test 0 < ess[1] <= size(samples, 2)
        @test isfinite(mcse[1])
        @test mcse[1] > 0

        trend = reshape(collect(1.0:200.0) .+ 0.1 .* sin.(1:200), 1, :)
        geweke = StochasticGene.compute_geweke(trend)
        @test isfinite(geweke[1])
        @test abs(geweke[1]) > 1
    end

    @testset "trace diagnostics are grouped by parameter role" begin
        data = StochasticGene.TraceData("trace", "gene", 1.0, ([1.0 2.0; 1.5 2.5], [], [0.0], 1), Int[])
        transitions = ([1, 2], [2, 1])
        noisepriors = [50.0, 5.0, 50.0, 5.0]
        rates = [0.1, 0.2, 0.3, 0.4, 1.0, noisepriors...]
        fittedparam = [1, 2, 3, 4, 6, 7, 8, 9]
        model = StochasticGene.load_model(
            data, rates, rates, fittedparam, tuple(), transitions, 2, 1, 0, 1,
            "", 1, 10.0, Int[], 1.0, 0.01, StochasticGene.prob_Gaussian,
            noisepriors, StochasticGene.Tsit5(), tuple(), tuple(), nothing,
        )
        measures = StochasticGene.Measures(
            (1.0, 0.1),
            fill(1.01, length(fittedparam)),
            fill(100.0, length(fittedparam)),
            collect(1.0:length(fittedparam)),
            fill(0.01, length(fittedparam)),
        )

        summaries = StochasticGene.diagnostic_group_summaries(data, model, measures)
        @test [s.group for s in summaries] == [:transition_rates, :noise_parameters]
        @test summaries[1].indices == [1, 2, 3, 4]
        @test summaries[2].indices == [5, 6, 7, 8]
        @test summaries[1].geweke_max_abs == 4.0
        @test summaries[2].geweke_max_abs == 8.0
    end

    @testset "info environment metadata includes package identity" begin
        env = StochasticGene._stochasticgene_environment_info()
        @test env["julia_version"] == string(VERSION)
        @test env["stochasticgene_version"] == string(Base.pkgversion(StochasticGene))
        @test env["stochasticgene_uuid"] == string(Base.PkgId(StochasticGene).uuid)
        @test env["threads"] == Threads.nthreads()
    end

    @testset "coupling transforms support ForwardDiff" begin
        @test isfinite(StochasticGene.ForwardDiff.derivative(StochasticGene.coupling_inhibitory_inv, 0.2))
        @test isfinite(StochasticGene.ForwardDiff.derivative(StochasticGene.coupling_inhibitory_fwd, -0.2))
        @test isfinite(StochasticGene.ForwardDiff.derivative(x -> StochasticGene.logit_range(x, -1.0, 1.0), 0.2))
        @test isfinite(StochasticGene.ForwardDiff.derivative(y -> StochasticGene.invlogit_range(y, -1.0, 1.0), 0.2))
    end

    @testset "transient RNA closure" begin
        transitions = ([1, 2], [2, 1])
        G = 2
        nhist = 30
        decay = 1.0
        rates = [0.3, 0.5, 8.0]
        components = StochasticGene.MComponents(transitions, G, 0, nhist, decay, "")
        problem = StochasticGene.transient_master_problem(components, rates)
        P0 = StochasticGene.transient_master_initial([0.625, 0.375], nhist)
        Psplit = StochasticGene.transient_master_strang(problem, P0, 1.0, 100)
        M = Matrix(StochasticGene.make_mat_M(components, rates))
        Pfull = reshape(StochasticGene.time_evolve(1.0, M, vec(P0), nothing), G, nhist)
        @test sum(abs.(Psplit .- Pfull)) < 1e-4
        @test isapprox(sum(Psplit), 1.0; atol=1e-10)

        # R-step ejection changes the finite R configuration while incrementing mRNA.
        # The current closed-form A-flow is valid only for diagonal productive events,
        # so the adapter must reject this case explicitly.
        r_components = StochasticGene.MComponents(transitions, G, 1, nhist, decay, "")
        @test_throws ArgumentError StochasticGene.transient_master_problem(r_components, [0.3, 0.5, 2.0, 8.0])
    end

    @testset "Biowulf script / swarm emission" begin
        mktempdir() do dir
            script = joinpath(dir, "gene_fit.jl")
            trace_row = (unit=1, interval=1.0, start=1.0, t_end=-1.0, zeromedian=true, background=0.0, active_fraction=1.0)
            StochasticGene.write_fitfile_genes(
                script, 2, (:rna, :rnadwelltime), (rna="data/rna/", dwelltime=("ON.csv", "OFF.csv")),
                "CELL", "MOCK", "res", "lb",
                Int[], tuple(), ([1, 2], [2, 1]), 2, 0, 0, 1, tuple(), nothing, ".", 60.0, 6.0,
                Float64[], 1, 10, Int[], -1.0, "", StochasticGene.prob_Gaussian, [], tuple(), "median", 0.01,
                1000, 0, 1.0, 1.0, false, false, false, "Tsit5()", false, 3, 1, 0.05,
                [trace_row], [];
                inference_method=:mh,
            )
            s = read(script, String)
            @test occursin("@time fit(", s)
            @test occursin("ARGS[1]", s)
            @test occursin("fit(2,", s)
            @test occursin("inference_method=:mh", s)
            @test !occursin("infolder", s) && !occursin("inlabel", s)
            @test occursin(":rna", s) && occursin(":rnadwelltime", s)
            swarmf = joinpath(dir, "batch.swarm")
            StochasticGene.write_swarmfile(swarmf, 2, 1, "gene_fit.jl", ["GENE1", "GENE2"])
            sw = read(swarmf, String)
            @test occursin("gene_fit.jl", sw) && occursin("GENE1", sw) && occursin("GENE2", sw)
            staged = joinpath(dir, "staged")
            StochasticGene.stage_run(joinpath(dir, "src"), staged; copy_specs=false)
            @test isdir(joinpath(staged, "specs"))
            @test isfile(joinpath(staged, "inputs", "manifest.toml"))
            mg = StochasticGene.model_grid(Gset=[2], Rset=[0], Sset=[0], insertset=[1])
            @test length(mg) == 1 && mg[1].G == 2
            outm = joinpath(dir, "minimal")
            mkpath(outm)
            StochasticGene.makeswarm(; filedir=outm, key="k1", juliafile="once.jl", resultfolder="rf", root=".", nchains=3)
            ms = read(joinpath(outm, "once.jl_k1.jl"), String)
            @test occursin("key=", ms) && occursin("\"k1\"", ms)
            sw1 = read(joinpath(outm, "fit.swarm"), String)
            @test occursin("once.jl_k1.jl", sw1)
            rb = joinpath(dir, "results", "batchres")
            mkpath(rb)
            touch(joinpath(rb, "info_mykey.jld2"))
            bout = joinpath(dir, "batchout")
            kfound = StochasticGene.makeswarm_folder("batchres"; root=dir, filedir=bout)
            @test kfound == ["mykey"] || sort(kfound) == ["mykey"]
            @test isfile(joinpath(bout, "fitscript_mykey.jl"))
            @test isfile(joinpath(bout, "fit.swarm"))
        end
    end

    @testset "RNA + ON/OFF + dwell" begin
        Random.seed!(20261111)
        h1, h2 = StochasticGene.test_fit_rnaonoff()
        @test isapprox(h1, h2, rtol=0.05)

        h1, h2 = StochasticGene.test_fit_rnadwelltime()
        @test isapprox(h1, h2, rtol=0.3)

        @test StochasticGene.test_load_model_keyword_compatibility()

        bins_100s = StochasticGene._onoff_output_bins(nothing, 100 / 60, 20.0)
        @test length(bins_100s) == 12
        @test bins_100s[1] ≈ 100 / 60
        @test all(diff(bins_100s) .≈ 100 / 60)

        onoff = StochasticGene.write_ONOFFhistograms(
            [0.3, 0.2, 0.4, 0.5, 1.0],
            ([1, 2], [2, 1]), 2, 1, 0, 1, bins_100s,
        )
        @test names(onoff) == ["time", "ON", "OFF", "ON_CDF", "OFF_CDF"]
        @test all(diff(onoff.ON_CDF) .>= -1e-12)
        @test all(diff(onoff.OFF_CDF) .>= -1e-12)
        @test all(0 .<= onoff.ON_CDF .<= 1)
        @test all(0 .<= onoff.OFF_CDF .<= 1)
        @test sum(onoff.ON) ≈ 1
        @test sum(onoff.OFF) ≈ 1
    end

    @testset "get_rates_ad consistency" begin
        @test StochasticGene.test_get_rates_ad_consistency()
    end

    @testset "run_nuts_fit smoke" begin
        @test StochasticGene.test_run_nuts_fit_smoke()
    end

    @testset "v0.7.8 RNA histogram truncation" begin
        m6pr_hist = [53, 188, 337, 459, 531, 510, 468, 369, 245,
                     171, 112, 66, 36, 14, 9, 6, 4, 1]
        truncated = StochasticGene.truncate_histogram(m6pr_hist, 0.99, 1000)
        @test length(truncated) == 14
        @test sum(truncated) == 3559
        @test StochasticGene.fit_default_spec()[:rna_truncation] == :legacy

        mktempdir() do dir
            writedlm(joinpath(dir, "M6PR_NIr1.txt"), m6pr_hist)
            nlegacy, legacy = StochasticGene.read_rna(
                "M6PR", "NIr1", dir; rna_truncation=:legacy,
            )
            nlegacy_alias, legacy_alias = StochasticGene.read_rna(
                "M6PR", "NIr1", dir; rna_truncation=:legacy99,
            )
            nfull, full = StochasticGene.read_rna(
                "M6PR", "NIr1", dir; rna_truncation=:none,
            )
            @test nlegacy == 14
            @test legacy == truncated
            @test nlegacy_alias == nlegacy
            @test legacy_alias == legacy
            @test nfull == length(m6pr_hist)
            @test full == m6pr_hist
            @test_throws ArgumentError StochasticGene.read_rna(
                "M6PR", "NIr1", dir; rna_truncation=:unknown,
            )
        end
    end

    @testset "tracewise likelihood collection is stable" begin
        traces = [[1.0], [2.0], [3.0]]
        total, pointwise = StochasticGene._tracewise_logpredictions(
            traces,
            StochasticGene.HMM_STACK_MH,
        ) do trace
            only(trace)
        end
        @test total == 6.0
        @test pointwise == [1.0, 2.0, 3.0]

        total_i, pointwise_i = StochasticGene._tracewise_indexed_logpredictions(
            traces,
            StochasticGene.HMM_STACK_MH,
        ) do i, trace
            i * only(trace)
        end
        @test total_i == 14.0
        @test pointwise_i == [1.0, 4.0, 9.0]
    end

    @testset "simulator trace warmup" begin
        transitions = ([1, 2], [2, 1])
        rates = [0.30, 0.15, 0.60, 1.0, 0.10, 0.0, 0.10, 1.0, 0.10]

        @test StochasticGene._automatic_warmuptime(rates, transitions, 1, 0, 1, 10.0) == 100.0

        Random.seed!(2)
        cold = StochasticGene.simulator(
            rates, transitions, 2, 1, 0, 1;
            nhist=0, traceinterval=1.0, totalsteps=0, warmuptime=0.0, verbose=true,
        )
        Random.seed!(2)
        warm = StochasticGene.simulator(
            rates, transitions, 2, 1, 0, 1;
            nhist=0, traceinterval=1.0, totalsteps=0, warmuptime=100.0, verbose=true,
        )
        @test only(cold[2])[1] == 0.0
        @test only(warm[2])[1] == 0.0
        @test only(cold[2])[2] != only(warm[2])[2]

        Random.seed!(3)
        stepped = StochasticGene.simulator(
            rates, transitions, 2, 1, 0, 1;
            nhist=0, traceinterval=1.0, totalsteps=1, warmupsteps=5, verbose=true,
        )
        @test length(stepped[2]) == 2
        @test stepped[2][1][1] == 0.0
        @test stepped[2][2][1] > 0.0

        Random.seed!(4)
        trace = StochasticGene.simulate_trace(
            rates, transitions, 2, 1, 0, 1, 1.0, Int[];
            totaltime=10.0,
        )
        @test size(trace, 2) == 4
        @test !isempty(trace)

        # A sparse process may have no reaction inside the recording window.
        # Its observable trace must nevertheless span the full frame grid.
        sparse_rates = [1e-12, 1e-12, 1e-12, 1e-12, 1.0, 0.0, 0.1, 1.0, 0.1]
        Random.seed!(5)
        sparse = StochasticGene.simulator(
            sparse_rates, transitions, 2, 1, 0, 1;
            nhist=0, traceinterval=1.0, totaltime=10.0, warmuptime=0.0,
        )[1]
        @test size(sparse) == (10, 4)
        @test sparse[:, 1] == collect(1.0:10.0)

        # Event-count burn-in ends at a reaction epoch and therefore samples the
        # embedded jump chain. When physical burn-in is also requested, it must
        # start after the event phase and end between events at a time cutoff.
        reactions = StochasticGene.set_reactions(transitions, 2, 1, 0, 1)
        Random.seed!(6)
        tau_event, state_event = StochasticGene.initialize(rates, 2, 1, reactions, 1)
        _, _, event_end = StochasticGene._warmup_simulation!(
            tau_event, state_event, 0, rates, reactions, transitions,
            2, 1, 0, 1, (); warmupsteps=5, warmuptime=0.0,
        )
        Random.seed!(6)
        tau_physical, state_physical = StochasticGene.initialize(rates, 2, 1, reactions, 1)
        _, _, physical_end = StochasticGene._warmup_simulation!(
            tau_physical, state_physical, 0, rates, reactions, transitions,
            2, 1, 0, 1, (); warmupsteps=5, warmuptime=100.0,
        )
        @test physical_end ≈ event_end + 100.0
    end

    @testset "coupled simulator matches full HMM" begin
        transitions = (([1, 2], [2, 1]), ([1, 2], [2, 1]))
        G, R, S, insertstep = (2, 2), (1, 1), (0, 0), (1, 1)
        coupling = ((1, 2), [(1, 1, 2, 1), (1, 2, 2, 1)])
        rates = [0.3, 0.2, 0.4, 0.5, 1.0,
                 0.25, 0.35, 0.45, 0.55, 1.0,
                 0.2, 0.8]

        components = StochasticGene.TCoupledFullComponents(
            coupling, transitions, G, R, S, insertstep, "",
        )
        unit_rates, coupling_strength, _ = StochasticGene.prepare_rates_coupled(
            rates, coupling, transitions, R, S, insertstep, [0, 0],
        )
        coupling_rates = [
            coupling_strength[k] * unit_rates[components.targets[k][1]][components.targets[k][2]]
            for k in eachindex(components.targets)
        ]
        _, stationary = StochasticGene.make_ap(unit_rates, coupling_rates, 1.0, components)

        Random.seed!(7)
        residence = StochasticGene.simulator_ss(
            rates, transitions, G, R, S, insertstep;
            coupling=coupling, noiseparams=[0, 0], totalsteps=200_000,
            warmuptime=100.0,
        )
        residence ./= sum(residence)
        @test maximum(abs.(stationary .- residence)) < 0.015

        function simulator_stationary_error(rates, coupling, transitions, G, R, S, insertstep;
                                            seed=8, totalsteps=100_000)
            components = StochasticGene.TCoupledFullComponents(
                coupling, transitions, G, R, S, insertstep, "",
            )
            unit_rates, coupling_strength, _ = StochasticGene.prepare_rates_coupled(
                rates, coupling, transitions, R, S, insertstep, zeros(Int, length(R)),
            )
            coupling_rates = [
                coupling_strength[k] * unit_rates[components.targets[k][1]][components.targets[k][2]]
                for k in eachindex(components.targets)
            ]
            _, expected = StochasticGene.make_ap(unit_rates, coupling_rates, 1.0, components)
            Random.seed!(seed)
            observed = StochasticGene.simulator_ss(
                rates, transitions, G, R, S, insertstep;
                coupling=coupling,
                noiseparams=zeros(Int, length(R)),
                totalsteps=totalsteps,
                warmuptime=100.0,
            )
            observed ./= sum(observed)
            maximum(abs.(expected .- observed))
        end

        base_rates = [
            0.3, 0.2, 0.4, 0.5, 1.0,
            0.25, 0.35, 0.45, 0.55, 1.0,
        ]
        @test simulator_stationary_error(
            [base_rates; 0.2; 0.8],
            ((1, 2), [(1, 1, 2, 1), (1, 2, 2, 2)]),
            transitions, G, R, S, insertstep,
        ) < 0.02

        @test simulator_stationary_error(
            [base_rates; 0.15; 0.1; 0.2],
            ((1, 2), [(2, 3, 1, 1), (1, 3, 2, 1), (1, 4, 2, 1)]),
            transitions, G, R, S, insertstep;
            seed=9,
        ) < 0.02

        transitions_hidden = (
            ([1, 2], [2, 1]),
            ([1, 2], [2, 1]),
            ([1, 2], [2, 1], [2, 3], [3, 2], [1, 3], [3, 1]),
        )
        @test simulator_stationary_error(
            [
                0.3, 0.2, 0.4, 1.0,
                0.25, 0.35, 0.45, 1.0,
                0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.3, 1.0,
                0.4, -0.3,
            ],
            make_coupling_hidden_latent(1, 2),
            transitions_hidden, (2, 2, 3), (0, 0, 0), (0, 0, 0), (1, 1, 1);
            seed=10,
        ) < 0.02

        @test simulator_stationary_error(
            [0.3, 0.2, 0.4, 0.5, 1.0, 0.5],
            ((1, 1), [(1, 1, 2, 1)]),
            (([1, 2], [2, 1]),), (2,), (1,), (0,), (1,);
            seed=11,
        ) < 0.02

    end

    @testset "ON/OFF probabilities respect binary-trace offsets" begin
        binary = [1.0 1.0; 1.0 0.0; 0.0 1.0; 0.0 0.0]
        expected = StochasticGene._onoff_probs_from_binary_traces([binary], 2)

        for offset in (0.35, -0.35)
            shifted = binary .+ offset
            observed = StochasticGene._onoff_probs_from_binary_traces(
                [shifted], 2; threshold=offset,
            )
            @test observed == expected
        end
    end

    @testset "repeated finite-experiment ON correlations" begin
        algorithm = StochasticGene.CorrelationTrait(centering=:global_mean)
        result = StochasticGene.test_simulate_trials(
            ntrials=2,
            nexperiments=3,
            trial_time=20.0,
            lags=collect(0:2),
            correlation_algorithm=algorithm,
            warmuptime=20.0,
        )
        @test size(result.ccON_experiments) == (5, 3)
        @test result.n_trials == 2
        @test result.n_experiments == 3
        @test all(result.ccON_lower .<= result.ccON_median .<= result.ccON_upper)
    end

    if FULL_TESTS
        @testset "RNA histograms" begin
            h1, h2 = StochasticGene.test_compare()
            @test isapprox(h1, h2, rtol=0.05)

            h1, h2 = StochasticGene.test_fit_simrna()
            @test isapprox(h1, h2, rtol=0.05)

            h1, h2 = StochasticGene.test_fit_rna()
            @test isapprox(h1, h2, rtol=0.05)
        end

        @testset "RNA + ON/OFF + dwell" begin
            h1, h2 = StochasticGene.test_fit_rnaonoff()
            @test isapprox(h1, h2, rtol=0.05)

            h1, h2 = StochasticGene.test_fit_rnadwelltime()
            @test isapprox(h1, h2, rtol=0.3)
        end

        @testset "Traces (single-unit)" begin
            lower, target, upper = StochasticGene.test_fit_trace()
            @test all(lower .<= target .<= upper)
            # `test_fit_trace_hierarchical` fits a very high-dimensional hierarchical
            # state (slow, machine-dependent sample counts under maxtime). Run it
            # interactively when validating hierarchical traces; see `src/test.jl`.
        end

        @testset "Coupled traces and dwell" begin
            lower, target, upper = StochasticGene.test_fit_tracejoint()
            @test all(lower .<= target .<= upper)

            # Basic coupled dwell-time vs simulator comparison (short 3-unit example)
            cme_vec, sim_vec = StochasticGene.test_compare_3unit()
            @test length(cme_vec) == length(sim_vec)
        end

    end

    @testset "trace_specs utilities" begin
        @test StochasticGene.test_trace_specs_utilities()
    end

    @testset "CombinedData (tracerna split / round-trip + canonical key order)" begin
        len = 5
        h = fill(0.1, len)
        trace = [rand(4, 2)]
        tup = (trace, 0.0, 0.0, 4, 1.0)
        d = StochasticGene.TraceRNAData("lab", "gene", 1.0, tup, len, h, 1.0, Int[])
        b = StochasticGene.CombinedData(d)
        @test StochasticGene.combined_modalities(b) == (:rna, :trace)
        td = StochasticGene.TraceData("lab", "gene", 1.0, tup, Int[])
        rna = StochasticGene.RNAData("lab", "gene", len, h, 1.0, Int[])
        b2 = StochasticGene.CombinedData((trace=td, rna=rna))
        @test StochasticGene.combined_modalities(b2) == (:rna, :trace)
        @test typeof(b) === typeof(b2)
        rna_only = StochasticGene.CombinedData((rna=rna,))
        @test !StochasticGene._trace_or_combined_for_hmm(rna_only)
        @test StochasticGene._trace_or_combined_for_hmm(b2)
        @test StochasticGene.normalize_datatype((:trace, :rna)) == (:rna, :trace)
        @test StochasticGene.normalize_datatype(["trace", "rna"]) == (:rna, :trace)
        @test_throws ArgumentError StochasticGene.normalize_datatype((:rna, :rna))
        d2 = StochasticGene.reconstruct_tracerna(b)
        @test d2.label == d.label && d2.gene == d.gene && d2.interval == d.interval
        @test d2.nRNA == d.nRNA && d2.histRNA == d.histRNA && d2.yield == d.yield
        @test d2.trace == d.trace && d2.units == d.units

        mktempdir() do root
            mkpath(joinpath(root, "data", "rna"))
            mkpath(joinpath(root, "data", "dwelltime"))
            touch(joinpath(root, "data", "dwelltime", "on.csv"))
            touch(joinpath(root, "data", "dwelltime", "off.csv"))
            raw = (
                rna = "rna",
                dwelltime = ["dwelltime/on.csv", "dwelltime/off.csv"],
            )
            resolved = StochasticGene._data_folder_path(raw, root)
            @test resolved.rna == joinpath(root, "data", "rna")
            @test resolved.dwelltime == [
                joinpath(root, "data", "dwelltime", "on.csv"),
                joinpath(root, "data", "dwelltime", "off.csv"),
            ]
            @test raw.dwelltime == ["dwelltime/on.csv", "dwelltime/off.csv"]
        end
    end

    @testset "CombinedData RNA+dwell reporter components" begin
        transitions = ([1, 2], [2, 1], [2, 3], [3, 2])
        G, R, S, insertstep = 3, 2, 2, 1
        onstates = [Int[], Int[], [2, 3], [2, 3]]
        bins = [collect(0.1:0.1:2.0) for _ in 1:4]
        dwell = [ones(length(bins[1])) for _ in 1:4]
        dwell_data = StochasticGene.DwellTimeData("test", "test", bins, dwell, ["ON", "OFF", "ONG", "OFFG"])
        rna_data = StochasticGene.RNAData("test", "test", 20, ones(20), 1.0, Int[])
        combined = StochasticGene.CombinedData((rna=rna_data, dwelltime=dwell_data))

        reporter, components = StochasticGene.make_reporter_components(
            combined, transitions, G, R, S, insertstep, "", onstates, 0.01,
            StochasticGene.prob_Gaussian, Float64[], tuple(), 1,
        )
        @test StochasticGene.combined_modalities(combined) == (:dwelltime, :rna)
        @test reporter !== nothing
        @test components isa StochasticGene.MTComponents

        r = [0.038, 0.3, 0.23, 0.02, 0.25, 0.17, 0.02, 0.06, 0.02, 0.00231]
        rmean = StochasticGene.prior_ratemean(
            transitions, R, S, insertstep, r[end], Float64[],
            StochasticGene.mean_elongationtime(r, transitions, R),
        )
        model = StochasticGene.load_model(
            combined, r, rmean, collect(1:length(r)-1), tuple(), transitions, G, R, S,
            insertstep, "", 2, 10.0, onstates, r[end], 0.05, StochasticGene.prob_Gaussian,
            Float64[], StochasticGene.Tsit5(), tuple(), tuple(), nothing,
        )
        θ = StochasticGene.get_param(model)
        ll, pred = StochasticGene.loglikelihood(θ, combined, model, StochasticGene.MHOptions(1, 0, 1.0, 1.0))
        @test isfinite(ll)
        @test length(pred) == length(StochasticGene.datapdf(combined))
        @test StochasticGene.filename(combined, model) == "_test_test_3221_2.txt"
    end

    @testset "CombinedData independent likelihood assembly" begin
        coupling = tuple()
        transitions = ([1, 2], [2, 1])
        G = 2
        R = 2
        S = 1
        insertstep = 1
        rtarget = Float64[
            0.03, 0.1, 0.5, 0.4, 0.4, 0.01, 1.0, 0.0, 0.05, 1.0, 0.05,
        ]
        interval = 1.0
        # Fixed trace keeps this assembly test deterministic; short stochastic
        # simulations can occasionally produce empty traces.
        trace = [Float64[0.2, 1.1, 0.9, 0.3]]
        nRNA = 8
        h = fill(1 / nRNA, nRNA)
        data = StochasticGene.TraceRNAData(
            "tracerna", "test", interval, (trace, 0.0, 0.0, 4, 1.0),
            nRNA, h, 1.0, Int[],
        )
        priormean = StochasticGene.set_priormean(
            [], transitions, R, S, insertstep, 1.0, [0.0, 0.1, 1.0, 0.1],
            StochasticGene.mean_elongationtime(rtarget, transitions, R), tuple(), coupling, nothing,
        )
        model = StochasticGene.load_model(
            data, rtarget, priormean, Int[1], tuple(), transitions, G, R, S, insertstep,
            "", 1, 10.0, Int[], rtarget[StochasticGene.num_rates(transitions, R, S, insertstep)],
            0.2, StochasticGene.prob_Gaussian, [0.0, 0.1, 1.0, 0.1],
            StochasticGene.Tsit5(), tuple(), coupling, nothing,
        )
        θ = StochasticGene.get_param(model)
        combined = StochasticGene.CombinedData(data)
        opts = StochasticGene.MHOptions(1, 0, 1.0, 1.0)

        ll, pred = StochasticGene.loglikelihood(θ, combined, model, opts; steady_state_solver=:augmented)
        ll_rna, pred_rna = StochasticGene.loglikelihood(θ, StochasticGene.CombinedData((rna=combined.legs.rna,)), model, opts; steady_state_solver=:augmented)
        ll_trace, pred_trace = StochasticGene.loglikelihood(θ, StochasticGene.CombinedData((trace=combined.legs.trace,)), model, opts; steady_state_solver=:augmented)
        @test ll ≈ ll_rna + ll_trace
        @test pred ≈ vcat(pred_rna, pred_trace)

        ll_legacy, pred_legacy = StochasticGene.loglikelihood(θ, data, model; steady_state_solver=:augmented, hmm_stack=opts.likelihood_executor)
        @test ll ≈ ll_legacy
        @test pred ≈ pred_legacy

        ad_opts = StochasticGene.NUTSOptions(n_samples=1, n_adapts=1)
        @test ad_opts.gradient === :finite
        @test StochasticGene.load_options(Dict(:inference_method => :nuts, :samplesteps => 1)).gradient === :finite
        ll_ad, pred_ad = StochasticGene.loglikelihood_ad(θ, combined, model, ad_opts; steady_state_solver=:augmented)
        ll_rna_ad, pred_rna_ad = StochasticGene.loglikelihood_ad(θ, StochasticGene.CombinedData((rna=combined.legs.rna,)), model, ad_opts; steady_state_solver=:augmented)
        ll_trace_ad, pred_trace_ad = StochasticGene.loglikelihood_ad(θ, StochasticGene.CombinedData((trace=combined.legs.trace,)), model, ad_opts; steady_state_solver=:augmented)
        @test ll_ad ≈ ll_rna_ad + ll_trace_ad
        @test pred_ad ≈ vcat(pred_rna_ad, pred_trace_ad)
    end

    @testset "inference benchmark (smoke)" begin
        scen = StochasticGene.benchmark_inference_simrna_small(seed=7)
        @test hasproperty(scen, :data) && hasproperty(scen, :model)
        @test length(StochasticGene.get_param(scen.model)) > 0
        tr = StochasticGene.benchmark_inference_trace_gr2r2(seed=11, totaltime=120.0, ntrials=2)
        @test hasproperty(tr, :data) && hasproperty(tr, :model)
        @test length(StochasticGene.get_param(tr.model)) > 0
        cj = StochasticGene.benchmark_inference_trace_coupled_3x3(seed=11, totaltime=120.0, ntrials=2)
        @test hasproperty(cj, :data) && hasproperty(cj, :model)
        @test length(StochasticGene.get_param(cj.model)) > 0
        cjh = StochasticGene.benchmark_inference_trace_coupled_3x3_g3r0(seed=11, totaltime=120.0, ntrials=2)
        @test hasproperty(cjh, :data) && hasproperty(cjh, :model)
        @test length(StochasticGene.get_param(cjh.model)) > 0
    end

    @testset "staging_key_segment (Result_Fields only)" begin
        r = StochasticGene.Result_Fields("rates", "scRNA", "", "CANX", "3331", "2")
        @test StochasticGene.staging_key_segment(r, :gene) == "CANX"
    end

    @testset "stage_label_to_key key_mode=:fields (Summary vs Result)" begin
        mktempdir() do dir
            src = joinpath(dir, "in")
            mkpath(src)
            write(joinpath(src, "measures_scRNA__3331.csv"), "x\n")
            write(joinpath(src, "rates_scRNA_CANX_3331_2.txt"), "y\n")
            dst = joinpath(dir, "out")
            r = stage_label_to_key(
                src, dst;
                root=dir,
                root_dst=dir,
                key_mode=:fields,
                key_fields=(:label, :model),
                dry_run=true,
            )
            @test r.n == 2
            km = Dict(basename(row.dst) => row.key for row in r.rows)
            @test km["measures_scRNA-3331.csv"] == "scRNA-3331"
            @test km["rates_scRNA-3331.txt"] == "scRNA-3331"
            # (:label, :gene): aggregate CSV uses third stem token only for tuple compatibility with per-run files — not a gene.
            r2 = stage_label_to_key(
                src, dst;
                root=dir,
                root_dst=dir,
                key_mode=:fields,
                key_fields=(:label, :gene),
                dry_run=true,
            )
            @test r2.n == 2
            km2 = Dict(basename(row.dst) => row.key for row in r2.rows)
            @test km2["measures_scRNA.csv"] == "scRNA"
            @test km2["rates_scRNA-CANX.txt"] == "scRNA-CANX"
            # Default keyword `key_fields` for `:fields` (discriminating per-gene + batch CSV friendly).
            rdef = stage_label_to_key(
                src, dst;
                root=dir,
                root_dst=dir,
                key_mode=:fields,
                dry_run=true,
            )
            @test rdef.n == 2
            kmdef = Dict(basename(row.dst) => row.key for row in rdef.rows)
            @test kmdef["measures_scRNA-3331.csv"] == "scRNA-3331"
            @test kmdef["rates_scRNA-CANX-3331-2.txt"] == "scRNA-CANX-3331-2"
        end
    end

    @testset "key-based summary assembly" begin
        mktempdir() do dir
            write(joinpath(dir, "rates_alpha.txt"), "k1,k2\n1.0,2.0\n")
            write(joinpath(dir, "rates_beta.txt"), "k1,k2\n3.0,4.0\n")

            stat_rows = [
                "k1,k2",
                "1.0,2.0",
                "0.1,0.2",
                "1.1,2.1",
                "0.3,0.4",
                "0.5,0.6",
                "0.7,0.8",
                "1.5,2.5",
            ]
            write(joinpath(dir, "param-stats_alpha.txt"), join(stat_rows, "\n") * "\n")
            write(joinpath(dir, "optimized_alpha.txt"), "1.25,2.5\n123.0\ntrue\n")

            measure_rows = String[]
            for i in 1:12
                row = zeros(12)
                if i == 1
                    row[1:4] .= [10.0, 0.5, 100.0, 2.0]
                    row[10:12] .= [20.0, 1.0, 30.0]
                elseif i == 2
                    row[1] = 4.0
                elseif i == 3
                    row[1:2] .= [5.0, 10.0]
                elseif i == 4
                    row[1] = 1.0
                elseif i == 9
                    row[1] = 1.23
                elseif i == 10
                    row[1] = 99.0
                elseif i == 11
                    row[1] = 0.2
                elseif i == 12
                    row[1] = 0.03
                end
                push!(measure_rows, join(string.(row), ","))
            end
            write(joinpath(dir, "measures_alpha.txt"), join(measure_rows, "\n") * "\n")

            out = assemble_all_key(dir)
            @test basename(out.rates) == "rates_key.csv"
            @test basename(out.measures) == "measures_key.csv"
            @test basename(out.stats) == "stats_key.csv"
            @test basename(out.optimized) == "optimized_key.csv"

            rates = DataFrame(CSV.File(joinpath(dir, "rates_key.csv")))
            @test names(rates)[1] == "Model"
            @test rates.Model == ["alpha", "beta"]
            @test rates.k1 == [1.0, 3.0]

            measures = DataFrame(CSV.File(joinpath(dir, "measures_key.csv")))
            @test measures.Model == ["alpha"]
            @test measures.Rhat == [1.23]

            stats = DataFrame(CSV.File(joinpath(dir, "stats_key.csv")))
            @test names(stats)[1] == "Model"
            @test stats.Model == ["alpha"]
            @test stats.k1_Mean == [1.0]
            @test stats[!, "k2_CI97.5"] == [2.5]

            optimized = DataFrame(CSV.File(joinpath(dir, "optimized_key.csv")))
            @test optimized.Model == ["alpha"]
            @test optimized.k1 == [1.25]
            @test optimized.k2 == [2.5]
            @test optimized.OptimizedObjective == [123.0]
            @test optimized.OptimizerConverged == [true]

            summary = only(make_dataframes_key(
                dir; assemble=false, datatype="other",
            ))[2]
            alpha = only(findall(==("alpha"), summary.Key))
            @test summary[alpha, :k1_Optimized] == 1.25
            @test summary[alpha, :OptimizedObjective] == 123.0
            @test summary[alpha, :OptimizerConverged] == true
        end
    end

    @testset "makeswarm_genes records RNA truncation mode" begin
        mktempdir() do dir
            out = makeswarm_genes(
                ["M6PR"];
                filedir=dir,
                datapath="data",
                datacond="NIr1",
                cell="U3A",
                rna_truncation=:none,
            )
            script = read(out.fitfile, String)
            @test occursin("rna_truncation=:none", script)
        end
    end

    @testset "stage_combine_rates (number_of_parameters, new_params, write_out, force)" begin
        mktempdir() do dir
            p1 = joinpath(dir, "a.txt")
            p2 = joinpath(dir, "b.txt")
            d1 = [1.0 2.0 3.0 4.0; 10.0 20.0 30.0 40.0]
            h1 = ["u1_a1", "u1_a2", "u1_a3", "u1_a4"]
            d2 = [5.0 6.0; 50.0 60.0]
            h2 = ["u2_b1", "u2_b2"]
            write_rates_table(p1, d1, h1)
            write_rates_table(p2, d2, h2)
            outpath = joinpath(dir, "merged_custom.txt")
            r = stage_combine_rates(
                [p1, p2],
                outpath,
                [2, 1],
                [9.0, 0.5, 0.6],
                ["Hidden_1", "Coupling_1", "Coupling_2"],
            )
            @test r.nsets == 2
            @test r.dst == abspath(outpath)
            dout, hout = read_rates_table(r.dst)
            @test size(dout) == (2, 12)
            @test dout[1, :] == [1.0, 2.0, 5.0, 9.0, 0.5, 0.6, 3.0, 4.0, 6.0, 9.0, 0.5, 0.6]
            @test hout == [
                "u1_a1", "u1_a2", "u2_b1", "Hidden_1_1", "Coupling_1_1", "Coupling_2_1",
                "u1_a3", "u1_a4", "u2_b2", "Hidden_1_2", "Coupling_1_2", "Coupling_2_2",
            ]

            out2 = joinpath(dir, "no_extra.txt")
            stage_combine_rates([p1, p2], out2, [2, 1], Float64[])
            d2only, h2only = read_rates_table(out2)
            @test size(d2only) == (2, 6)
            @test h2only == ["u1_a1", "u1_a2", "u2_b1", "u1_a3", "u1_a4", "u2_b2"]

            out3 = joinpath(dir, "dry.txt")
            r3 = stage_combine_rates([p1, p2], out3, [2, 1], Float64[], String[], false, false)
            @test !isfile(out3)
            @test r3.dst == abspath(out3)

            outhier = joinpath(dir, "merged_hier.txt")
            stage_combine_rates(
                [p1, p2],
                outhier,
                [2, 1],
                [9.0, 0.5, 0.6],
                ["Hidden_1", "Coupling_1", "Coupling_2"],
                true,
            )
            dh, hh = read_rates_table(outhier)
            @test size(dh) == (2, 9)
            @test dh[1, :] == [1.0, 2.0, 5.0, 3.0, 4.0, 6.0, 9.0, 0.5, 0.6]
            @test hh == [
                "u1_a1", "u1_a2", "u2_b1", "u1_a3", "u1_a4", "u2_b2",
                "Hidden_1", "Coupling_1", "Coupling_2",
            ]
        end
    end

    @testset "stage_combine_rates_from_csv convenience driver" begin
        mktempdir() do dir
            p1 = joinpath(dir, "u1_rates.txt")
            p2 = joinpath(dir, "u2_rates.txt")
            write_rates_table(p1, [1.0 2.0; 10.0 20.0], ["u1_a1", "u1_a2"])
            write_rates_table(p2, [5.0; 50.0;;], ["u2_b1"])

            csv_path = joinpath(dir, "couplings.csv")
            df = DataFrame(
                Model_name=["k_free", "k_act", "k_inh"],
                c12=["free", ">0", "<0"],
            )
            CSV.write(csv_path, df)

            specs = stage_combine_rates_specs_from_csv(
                csv_path,
                ["c12"],
                ["Coupling_1"];
                coupling_mode_values=Dict(:free => 0.0, :activate => 0.2, :inhibit => -0.2),
                base_new_params=[9.0],
                base_new_labels=["Hidden_1"],
            )
            @test length(specs) == 3
            @test specs[1].new_params == [9.0, 0.0]
            @test specs[2].new_params == [9.0, 0.2]
            @test specs[3].new_params == [9.0, -0.2]

            out = joinpath(dir, "out")
            res = stage_combine_rates_from_csv(
                csv_path,
                [p1, p2],
                [2, 1],
                out;
                coupling_mode_values=Dict(:free => 0.0, :activate => 0.2, :inhibit => -0.2),
                base_new_params=[9.0],
                base_new_labels=["Hidden_1"],
            )
            @test res.n == 3
            d_act, h_act = read_rates_table(joinpath(out, "rates_k_act.txt"))
            @test d_act[1, :] == [1.0, 2.0, 5.0, 9.0, 0.2]
            @test h_act == ["u1_a1", "u1_a2", "u2_b1", "Hidden_1", "Coupling_1"]

            out_flag = joinpath(dir, "out_flag")
            res_flag = stage_combine_rates_from_csv(
                csv_path,
                [p1, p2],
                [2, 1],
                out_flag;
                key_flag="pilotA",
                coupling_mode_values=Dict(:free => 0.0, :activate => 0.2, :inhibit => -0.2),
                base_new_params=[9.0],
                base_new_labels=["Hidden_1"],
            )
            @test res_flag.n == 3
            @test all(startswith(row.key, "pilotA-") for row in res_flag.rows)
            @test isfile(joinpath(out_flag, "rates_pilotA-k_act.txt"))
        end
    end

    @testset "coupled CSV comma-token parser" begin
        conns, gammas, ties, modes = StochasticGene.csv_row_to_connections_simple(
            "11,Rsum1",
            "<0,>0",
            "",
            "",
            "23",
            ">0",
            (3, 3),
            (3, 3),
        )
        @test conns == [(1, 1, 2, 1), (1, 4, 2, 1), (1, 5, 2, 1), (1, 6, 2, 1), (2, 2, 1, 3)]
        @test gammas == [-0.1, 0.1, 0.1, 0.1, 0.1]
        @test modes == [:inhibit, :activate, :activate, :activate, :activate]
        @test ties == [[2, 3, 4]]
    end

    @testset "Rsum coupling transforms use overlap-dependent bounds" begin
        coupling = ((1, 2), [(1, 4, 2, 1), (1, 5, 2, 1), (1, 6, 2, 1)], fill(:inhibit, 3))
        couplingindices = [21, 22, 23]
        multiplicities = StochasticGene._rsum_transform_multiplicities(
            coupling, couplingindices, ([21, 22, 23],), (3, 3), (3, 3),
        )
        @test multiplicities == [3, 3, 3]

        f, f_inv, _ = StochasticGene._coupling_transform_triplet(:inhibit, 3)
        for γ in (-0.3, -0.2, -0.01)
            @test f_inv(f(γ)) ≈ γ
        end
        @test -1 / 3 < f_inv(-100.0) < 0.0
        @test -1 / 3 < f_inv(100.0) < 0.0

        ff, ff_inv, _ = StochasticGene._coupling_transform_triplet(:free, 3)
        for γ in (-0.3, 0.0, 2.0)
            @test ff_inv(ff(γ)) ≈ γ
        end
        @test ff_inv(-100.0) > -1 / 3

        # Tied promoter-state couplings are not Rsum: their source conditions
        # are mutually exclusive and retain the ordinary (-1, 0) bound.
        gene_coupling = ((1, 2), [(1, 1, 2, 1), (1, 2, 2, 1)], fill(:inhibit, 2))
        @test StochasticGene._rsum_transform_multiplicities(
            gene_coupling, [21, 22], ([21, 22],), (3, 3), (3, 3),
        ) == [1, 1]
    end

    @testset "stage-native make_fitscript helpers" begin
        mktempdir() do dir
            csv_path = joinpath(dir, "keys.csv")
            CSV.write(csv_path, DataFrame(Model_name=["sA", "sB"]))

            scripts = make_fitscripts_from_csv(
                csv_path;
                filedir=dir,
                juliafile="fitscript",
                resultfolder="rf",
                root=".",
            )
            @test length(scripts) == 2
            @test all(isfile, scripts)

            one = make_fitscript(
                "single-key";
                filedir=dir,
                juliafile="fitscript",
                resultfolder="rf_single",
            )
            @test isfile(one)
            @test basename(one) == "fitscript_single-key.jl"

            cmd = build_julia_script_command(
                "fitscript_sA.jl";
                nthreads=4,
                nprocs=3,
                project=".",
                extra_flags=["--check-bounds=no"],
            )
            @test occursin("--project=.", cmd)
            @test occursin("-t 4", cmd)
            @test occursin("-p 3", cmd)
            @test occursin("fitscript_sA.jl", cmd)

            cfile = make_commandfile_from_csv(
                csv_path;
                filedir=dir,
                commandfile="fit.commands",
                juliafile="fitscript",
                nthreads=2,
                nprocs=5,
            )
            @test isfile(cfile)
            ctext = read(cfile, String)
            @test occursin("-t 2", ctext)
            @test occursin("-p 5", ctext)
            @test occursin("fitscript_sA.jl", ctext)
            @test occursin("fitscript_sB.jl", ctext)

            cfile_direct = make_commandfile(
                ["fitscript_sA.jl", "fitscript_sB.jl"];
                filedir=dir,
                commandfile="direct.commands",
                nthreads=1,
                nprocs=2,
            )
            @test isfile(cfile_direct)
            @test occursin("fitscript_sA.jl", read(cfile_direct, String))

            swarm = make_swarmfile_from_csv(
                csv_path;
                filedir=dir,
                swarmfile="stagefit",
                juliafile="fitscript",
            )
            @test isfile(swarm)
            stext = read(swarm, String)
            @test occursin("fitscript_sA.jl", stext)
            @test occursin("fitscript_sB.jl", stext)

            both = make_fitscripts_and_swarm_from_csv(
                csv_path;
                filedir=joinpath(dir, "both"),
                swarmfile="combo",
                juliafile="emit",
                resultfolder="rf2",
            )
            @test isfile(both.swarm)
            @test length(both.scripts) == 2

            both_cmd = make_fitscripts_and_commandfile_from_csv(
                csv_path;
                filedir=joinpath(dir, "both_cmd"),
                commandfile="combo.commands",
                juliafile="emit2",
                resultfolder="rf3",
            )
            @test isfile(both_cmd.commandfile)
            @test length(both_cmd.scripts) == 2

            staged_root = joinpath(dir, "stage_root")
            spec = Dict(
                :key => "toy-model",
                :resultfolder => "keyed-results",
                :root => staged_root,
                :datatype => "tracejoint",
                :gene => "MYC",
                :inference_method => :advi,
                :maxtime => 123.0,
                :propcv => 0.15,
            )
            staged = stage_write_run_specs(
                Dict("toy-model" => spec);
                filedir=joinpath(dir, "stage_emit"),
                juliafile="fitkey",
                swarmfile="fit",
                nchains=4,
                nthreads=1,
            )
            @test staged.keys == ["toy-model"]
            @test length(staged.specs) == 1
            @test isfile(staged.specs[1].toml)
            @test isfile(staged.specs[1].jld2)
            loaded = StochasticGene.read_run_spec(staged.specs[1].toml)
            @test loaded[:key] == "toy-model"
            @test loaded[:inference_method] == :advi
            @test isfile(only(staged.scripts))
            script_text = read(only(staged.scripts), String)
            @test occursin("fit(; key=\"toy-model\"", script_text)
            @test occursin("resultfolder=\"keyed-results\"", script_text)
            @test occursin("inference_method=:advi", script_text)
            @test occursin("maxtime=123.0", script_text)
            @test occursin("propcv=0.15", script_text)
            @test isfile(only(staged.commandfiles))
            swarm_text = read(only(staged.commandfiles), String)
            @test occursin("-p 4", swarm_text)
            @test occursin("fitkey_toy-model.jl", swarm_text)
        end
    end

end
