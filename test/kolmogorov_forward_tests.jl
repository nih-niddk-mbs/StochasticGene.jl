using Test
using LinearAlgebra
using SparseArrays
using ForwardDiff
using StochasticGene

@testset "Kolmogorov forward and backward solvers" begin
    tr3 = ([1, 2], [2, 1], [2, 3], [3, 2])
    comps1 = StochasticGene.TComponents(tr3, 3, 3, 0, 1, "")
    r_nonstiff = [0.2, 0.1, 0.15, 0.3, 1.0, 1.0, 1.0, 0.5]
    r_stiff = [0.2, 0.1, 0.15, 0.3, 1.0, 100.0, 100.0, 100.0]

    Qtr_ns = StochasticGene.make_mat_T(comps1, r_nonstiff)
    Q_ns = Qtr_ns'
    Qtr_st = StochasticGene.make_mat_T(comps1, r_stiff)
    Q_st = Qtr_st'
    dt = 5.0 / 3.0

    @testset "select_kolmogorov_method dispatch rules" begin
        @test select_kolmogorov_method(Q_ns, dt) === :uniformization
        @test select_kolmogorov_method(transpose(Qtr_ns), dt) === :uniformization
        @test select_kolmogorov_method(SparseMatrixCSC(Q_ns), dt) === :uniformization
        @test select_kolmogorov_method(Matrix(Q_ns), dt) === :exp
        @test select_kolmogorov_method(Q_ns, -dt) === :exp

        # Dense sparse matrix (>= 25% fill) -> :exp
        Q_highfill = sparse([-2.0 1.0 1.0; 1.0 -2.0 1.0; 1.0 1.0 -2.0])
        @test select_kolmogorov_method(Q_highfill, 1.0) === :exp

        # Non-generator sparse matrices -> :exp
        Q_neg_off = spzeros(10, 10)
        Q_neg_off[1, 1] = -1.0; Q_neg_off[1, 2] = -0.5
        @test select_kolmogorov_method(Q_neg_off, 1.0) === :exp

        Q_pos_diag = spzeros(10, 10)
        Q_pos_diag[1, 1] = 1.0
        @test select_kolmogorov_method(Q_pos_diag, 1.0) === :exp

        Q_pos_rowsum = spzeros(10, 10)
        Q_pos_rowsum[1, 1] = -1.0; Q_pos_rowsum[1, 2] = 2.0
        @test select_kolmogorov_method(Q_pos_rowsum, 1.0) === :exp

        # ForwardDiff.Dual -> :exp
        @test select_kolmogorov_method(Q_ns, ForwardDiff.Dual(dt, 1.0)) === :exp
    end

    @testset "Accuracy, stochasticity, and layout invariance" begin
        for (label, Q) in (("non-stiff", Q_ns), ("stiff", Q_st))
            ref = exp(dt * Matrix(Q))
            A_auto = kolmogorov_forward(Q, dt)
            A_auto_exp = kolmogorov_forward(Q, dt, :auto)
            A_unif = kolmogorov_forward(Q, dt, :uniformization)
            A_exp = kolmogorov_forward(Q, dt, :exp)
            A_tsit_sym = kolmogorov_forward(Q, dt, :tsit5)
            A_tsit_alg = kolmogorov_forward(Q, dt, Tsit5())

            @test A_auto ≈ ref atol=1e-12 rtol=1e-12
            @test A_auto == A_auto_exp
            @test A_unif ≈ ref atol=1e-12 rtol=1e-12
            @test A_exp ≈ ref atol=1e-12 rtol=1e-12
            @test A_tsit_sym ≈ ref atol=1e-4 rtol=1e-4
            @test A_tsit_alg == A_tsit_sym

            # Uniformization preserves nonnegativity and row sums = 1
            @test minimum(A_unif) >= 0.0
            @test all(x -> isapprox(x, 1.0; atol=1e-12), sum(A_unif; dims=2))
        end

        # SparseMatrixCSC, Transpose, and Dense Matrix inputs
        ref_ns = exp(dt * Matrix(Q_ns))
        @test kolmogorov_forward(SparseMatrixCSC(Q_ns), dt, :auto) ≈ ref_ns atol=1e-13
        @test kolmogorov_forward(transpose(Qtr_ns), dt, :auto) ≈ ref_ns atol=1e-13
        @test kolmogorov_forward(Matrix(Q_ns), dt, :auto) ≈ ref_ns atol=1e-13
        @test kolmogorov_forward(Matrix(Q_ns), dt, :uniformization) ≈ ref_ns atol=1e-13
    end

    @testset "Substochastic, absorbing, and zero-interval edge cases" begin
        # Substochastic generator with absorbing state (row 5 = 0) and leaky state (row 3)
        n = 12
        Q_sub = spzeros(n, n)
        for i in 1:n
            if i == 5
                continue  # absorbing state: no outgoing transitions, zero diagonal
            elseif i == 3
                Q_sub[i, i] = -3.0
                Q_sub[i, i + 1] = 1.0  # leaky: row sum = -2 < 0
            else
                j = mod1(i + 1, n)
                Q_sub[i, i] = -1.5
                Q_sub[i, j] = 1.5
            end
        end
        @test select_kolmogorov_method(Q_sub, 2.0) === :uniformization
        ref_sub = exp(2.0 * Matrix(Q_sub))
        A_sub = kolmogorov_forward(Q_sub, 2.0, :auto)
        @test A_sub ≈ ref_sub atol=1e-13
        @test minimum(A_sub) >= 0.0
        @test isapprox(A_sub[5, 5], 1.0; atol=1e-13)

        # Zero interval & zero generator
        I_n = Matrix{Float64}(I, n, n)
        for m in (:auto, :uniformization, :exp, :tsit5)
            @test kolmogorov_forward(Q_sub, 0.0, m) ≈ I_n atol=1e-14
            @test kolmogorov_forward(spzeros(n, n), 1.5, m) ≈ I_n atol=1e-14
        end
    end

    @testset "In-place fkf! and fkb! have zero allocations" begin
        n = size(Q_ns, 1)
        u = Matrix{Float64}(I, n, n)
        du = similar(u)
        StochasticGene.fkf!(du, u, Q_ns, 0.0)
        @test (@allocated StochasticGene.fkf!(du, u, Q_ns, 0.0)) == 0
        StochasticGene.fkb!(du, u, Q_ns, 0.0)
        @test (@allocated StochasticGene.fkb!(du, u, Q_ns, 0.0)) == 0
        @test du ≈ -u * Q_ns atol=1e-14
    end

    @testset "Error handling" begin
        @test_throws ArgumentError kolmogorov_forward(Q_ns, dt, :not_a_method)
        @test_throws ArgumentError kolmogorov_forward(Q_ns, -1.0, :uniformization)
        Q_bad = spzeros(6, 6); Q_bad[1, 1] = 2.0
        @test_throws ArgumentError kolmogorov_forward(Q_bad, 1.0, :uniformization)
        @test_throws ArgumentError kolmogorov_backward(Q_ns, dt, :not_a_method)
    end

    @testset "kolmogorov_backward" begin
        ref_b = exp(-0.5 * Matrix(Q_ns))
        @test kolmogorov_backward(Q_ns, 0.5) ≈ ref_b atol=1e-12
        @test kolmogorov_backward(Q_ns, 0.5, :exp) ≈ ref_b atol=1e-12
        @test kolmogorov_backward(Q_ns, 0.5, :tsit5) ≈ ref_b atol=1e-4
    end

    @testset "ForwardDiff compatibility" begin
        f_auto(x) = sum(kolmogorov_forward([-x[1] x[1]; x[2] -x[2]], 1.2, :auto)[1, 2])
        f_exp(x) = sum(kolmogorov_forward([-x[1] x[1]; x[2] -x[2]], 1.2, :exp)[1, 2])
        x0 = [0.4, 0.7]
        g_auto = ForwardDiff.gradient(f_auto, x0)
        g_exp = ForwardDiff.gradient(f_exp, x0)
        eps = 1e-6
        g_fd = [(f_exp(x0 .+ eps .* [1.0, 0.0]) - f_exp(x0 .- eps .* [1.0, 0.0])) / (2eps),
                (f_exp(x0 .+ eps .* [0.0, 1.0]) - f_exp(x0 .- eps .* [0.0, 1.0])) / (2eps)]
        @test g_auto ≈ g_exp atol=1e-12
        @test g_auto ≈ g_fd atol=1e-7
    end

    @testset "Integration with make_ap, dwell time_evolve, and biowulf formatting" begin
        a_auto, p0_auto = StochasticGene.make_ap(r_stiff, dt, comps1)
        a_exp, p0_exp = StochasticGene.make_ap(r_stiff, dt, comps1, :exp)
        @test a_auto ≈ a_exp atol=1e-12
        @test p0_auto ≈ p0_exp atol=1e-12

        # time_evolve accepts new Kolmogorov method symbols via _time_evolve_method
        Q_abs = sparse([-1.0 0.0; 1.0 0.0])
        p_init = [1.0, 0.0]
        v_ref = StochasticGene.time_evolve([0.0, 0.5, 1.0], Q_abs, p_init, 2)
        for m in (:auto, :exp, :uniformization, :tsit5, (:auto, true))
            v = StochasticGene.time_evolve([0.0, 0.5, 1.0], Q_abs, p_init, m)
            @test v ≈ v_ref atol=1e-5
        end

        # Biowulf fitscript formatting preserves :auto / (:auto, true) / Tsit5()
        @test StochasticGene._format_fit_full_kw(:method, :auto) == "method=:auto"
        @test StochasticGene._format_fit_full_kw(:method, (:auto, true)) == "method=(:auto, true)"
        @test StochasticGene._format_fit_full_kw(:method, (:exp, false)) == "method=(:exp, false)"
        @test StochasticGene._format_fit_full_kw(:method, Tsit5()) == "method=StochasticGene.Tsit5()"
        @test StochasticGene._format_fit_full_kw(:method, (Tsit5(), true)) == "method=(StochasticGene.Tsit5(), true)"
    end
end
