@testset "STM output" begin
    SA = OrbitPropagationLibrary.SA
    SVector = OrbitPropagationLibrary.SVector
    SMatrix = OrbitPropagationLibrary.SMatrix
    LA = OrbitPropagationLibrary.LinearAlgebra

    jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
    jd1, _ = datevec2jdate([2020.0, 1, 10, 19, 15, 0])
    jd2, _ = datevec2jdate([2020.0, 1, 10, 19, 30, 0])
    x0 = SA[6800.0, 1000.0, 500.0, -1.0, 7.5, 1.2]
    s0 = build_cartesian_state(x0, jd0, :J2000)

    # Frame validation: :stm requires :J2000 input and output frames
    s_itrf = build_cartesian_state(x0, jd0, :ITRF)
    o_j2k_stm = build_base_output(-1.0, [:state, :stm], :J2000, jd2)
    @test_throws ErrorException build_base_output(-1.0, [:stm], :ITRF, jd2)
    @test_throws ErrorException build_twobody_input(s_itrf, o_j2k_stm)
    @test_throws ErrorException build_numerical_input(s_itrf, build_numerical_options(), o_j2k_stm)

    # Direct struct construction bypassing build_* is also caught in propagate
    @test_throws ErrorException propagate(TwoBody_OplIn(s_itrf, o_j2k_stm))
    @test_throws ErrorException propagate(
        Numerical_OplIn(s_itrf, build_numerical_options(), o_j2k_stm),
    )

    # Output types, :stm-only output, and exact parity with non-STM :state
    df_tb_ref = propagate(build_twobody_input(s0, build_base_output(-1.0, [:state], :J2000, jd2)))
    df_tb = propagate(build_twobody_input(s0, o_j2k_stm))
    df_stm_only = propagate(build_twobody_input(s0, build_base_output(-1.0, [:stm], :J2000, jd2)))

    @test df_tb.state[1] isa SVector{6, Float64}
    @test df_tb.stm[1] isa SMatrix{6, 6, Float64, 36}
    @test df_tb.state[1] == df_tb_ref.state[1]
    @test df_stm_only.stm[1] == df_tb.stm[1]

    # TwoBody STM: symplectic identity Φ' J Φ = J, det(Φ) = 1, and agreement with Numerical 2-body
    J = SMatrix{6, 6, Float64}([zeros(3, 3) LA.I(3); -LA.I(3) zeros(3, 3)])
    Φ_tb = df_tb.stm[1]
    @test maximum(abs.(Φ_tb' * J * Φ_tb - J)) < 1.0e-10
    @test LA.det(Φ_tb) ≈ 1.0 atol = 1.0e-10

    df_num2b = propagate(build_numerical_input(s0, build_numerical_options(), o_j2k_stm))
    @test df_num2b.state[1] isa SVector{6, Float64}
    @test df_num2b.stm[1] isa SMatrix{6, 6, Float64, 36}
    @test maximum(abs.(Φ_tb - df_num2b.stm[1])) < 1.0e-8

    # Multi-step (Δt > 0) composition: Φ(t₂, t₀) ≈ Φ(t₂, t₁) * Φ(t₁, t₀)
    out_multi = build_base_output(900.0, [:state, :stm], :J2000, jd2)
    df_tb_multi = propagate(build_twobody_input(s0, out_multi))
    @test df_tb_multi.time[1] == 900.0 && df_tb_multi.time[end] ≈ 1800.0
    s1_tb = build_cartesian_state(df_tb_multi.state[1], jd1, :J2000)
    Φ_tb_21 = propagate(build_twobody_input(s1_tb, build_base_output(-1.0, [:stm], :J2000, jd2))).stm[1]
    @test df_tb_multi.stm[end] ≈ Φ_tb_21 * df_tb_multi.stm[1] rtol = 1.0e-10

    # Helper for central finite-difference 6x6 STM check
    function _fd_stm(opts)
        out_s = build_base_output(-1.0, [:state], :J2000, jd2)
        M = zeros(6, 6)
        for j in 1:6
            δ = j <= 3 ? 1.0e-3 : 1.0e-6
            dx = SVector{6}(ntuple(k -> k == j ? δ : 0.0, 6))
            sp = propagate(build_numerical_input(build_cartesian_state(x0 + dx, jd0, :J2000), opts, out_s)).state[1]
            sm = propagate(build_numerical_input(build_cartesian_state(x0 - dx, jd0, :J2000), opts, out_s)).state[1]
            M[:, j] = (sp - sm) / (2 * δ)
        end
        return M
    end

    # Numerical STM with conservative perturbations (EGM2008 + Sun + Moon + SRP)
    opts_cons = build_numerical_options(
        use_non_spherical = true,
        use_third_body_sun = true,
        use_third_body_moon = true,
        use_solar_radiation_pressure = true,
        area = 1.0,
        mass = 50.0,
        degree = 8,
        order = 8,
    )
    df_cons = propagate(build_numerical_input(s0, opts_cons, o_j2k_stm))
    Φ_cons = df_cons.stm[1]
    Φ_cons_fd = _fd_stm(opts_cons)
    @test LA.det(Φ_cons) ≈ 1.0 atol = 1.0e-9
    # Orbit crosses SRP penumbra; larger Vern8 steps add ~3e-4 adaptive-step FD jitter
    @test LA.norm(Matrix(Φ_cons) - Φ_cons_fd) / LA.norm(Φ_cons_fd) < 1.0e-3

    # Numerical STM with LEO drag + EGM2008 (dissipative: det(Φ) < 1)
    opts_drag = build_numerical_options(
        use_non_spherical = true,
        use_drag = true,
        area = 10.0,
        mass = 1000.0,
        degree = 4,
        order = 4,
    )
    df_drag = propagate(build_numerical_input(s0, opts_drag, o_j2k_stm))
    Φ_drag = df_drag.stm[1]
    Φ_drag_fd = _fd_stm(opts_drag)
    @test LA.det(Φ_drag) < 1.0
    @test LA.norm(Matrix(Φ_drag) - Φ_drag_fd) / LA.norm(Φ_drag_fd) < 1.0e-6

    # Multi-step numerical composition: Φ(t₂, t₀) ≈ Φ(t₂, t₁) * Φ(t₁, t₀)
    df_num_multi = propagate(build_numerical_input(s0, opts_drag, out_multi))
    @test df_num_multi.time[1] == 900.0 && df_num_multi.time[end] ≈ 1800.0
    s1_num = build_cartesian_state(df_num_multi.state[1], jd1, :J2000)
    Φ_num_21 = propagate(build_numerical_input(s1_num, opts_drag, build_base_output(-1.0, [:stm], :J2000, jd2))).stm[1]
    @test df_num_multi.stm[end] ≈ Φ_num_21 * df_num_multi.stm[1] rtol = 1.0e-7
end
