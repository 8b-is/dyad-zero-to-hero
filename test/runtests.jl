using Aqua
using DyadZeroToHero
using ModelingToolkit
using OrdinaryDiffEqTsit5
using Test

@testset "DyadZeroToHero" begin
    @testset "Aqua QA" begin
        Aqua.test_all(
            DyadZeroToHero;
            ambiguities=false,
            stale_deps=(
                ignore=[
                    :Aqua,
                    :OrdinaryDiffEqRosenbrock,
                    :OrdinaryDiffEqTsit5,
                    :Test,
                    :UnicodePlots,
                ],
            ),
        )
    end

    @testset "Curriculum .dyad Parsing, DIP-2026 Linting & Hierarchical Compilation" begin
        root = dirname(@__DIR__)

        lesson0 = parse_dyad(read(joinpath(root, "curriculum/00_why_acausal/hello_cooling.dyad"), String))
        @test isempty(lint_dyad(lesson0))
        @test compile_dyad_to_mtk(lesson0, :HelloCooling) !== nothing

        lesson1 = parse_dyad(read(joinpath(root, "curriculum/01_connectors_and_ports/multi_domain_ports.dyad"), String))
        @test length(lesson1.connectors) == 3

        loaded2 = load_dyad_with_layout(joinpath(root, "curriculum/02_components_and_composition/rc_thermal_chain.dyad"))
        @test loaded2.layout_path !== nothing
        @test occursin("\"ok\":true", lint_dyad_json(loaded2.ast))
        @test compile_dyad_to_mtk(loaded2.ast, :RcThermalChain) !== nothing

        lesson3 = parse_dyad(read(joinpath(root, "curriculum/03_hybrid_regimes_and_ternary_control/ternary_driver.dyad"), String))
        diags3 = lint_dyad(lesson3)
        @test any(d -> d.code == "DIP003" && d.subject == :LegacyChatterDriver, diags3)
        @test compile_dyad_to_mtk(lesson3, :SmoothTernaryRegime) !== nothing
        @test reg_sign(0.0) == 0.0
        @test reg_abs(0.0) == 0.0

        lesson4 = parse_dyad(read(joinpath(root, "curriculum/04_analyses_autodiff_calibration/calibration_twin.dyad"), String))
        diags4 = lint_dyad(lesson4)
        @test any(d -> d.code == "DIP001", diags4)

        lesson5 = parse_dyad(read(joinpath(root, "curriculum/05_sciml_ude_surrogates/humus_ude.dyad"), String))
        @test compile_dyad_to_mtk(lesson5, :HumusBiocharSurrogate) !== nothing

        lesson6 = parse_dyad(read(joinpath(root, "curriculum/06_sovereign_c99_and_rust_codegen/brake_kernel.dyad"), String))
        rust_kernel = emit_rust_fixed_q16_kernel(lesson6, :SovereignThermalKernel)
        @test occursin("i128", rust_kernel)
        @test !occursin("f64", rust_kernel)
        # Verify '/' codegen does not clamp negative denominators to +1
        neg_div_src = """
        component NegDiv
          parameter x::Real = 4.0
          parameter d::Real = -2.0
          variable y::Real = 0.0
        relations
          der(y) = x / d
        end
        """
        neg_div_code = emit_rust_fixed_q16_kernel(parse_dyad(neg_div_src), :NegDiv)
        @test occursin("if (params[0]) == 0 { 1i128 }", neg_div_code)
        @test !occursin(".max(1)", neg_div_code)
        c_kernel = emit_brake_c_kernel()
        @test occursin("dyad_friction_brake_step", c_kernel)
        @test !occursin("fabs", c_kernel) # uses smooth reg_abs sqrt

        # Q16.16 fixed-point ODE vs Tsit5 float64 differential parity check
        sys6 = compile_dyad_to_mtk(lesson6, :SovereignThermalKernel)
        sol6 = solve(ODEProblem(sys6, Dict(), (0.0, 2.0)), Tsit5(); saveat=0.05)
        q16_traj = simulate_q16_euler(
            (st, p) -> Int64[-((p[2] * (st[1] - p[1])) >> 16)],
            [360.0],
            [293.15, 0.75],
            0.05,
            40,
        )
        max_q16_err = maximum(abs(q16_traj[i][1] - collect(Float64, sol6[sys6.T_disk])[i]) for i in eachindex(q16_traj))
        @test max_q16_err < 1.0
    end

    @testset "All 6 Showcase .dyad Files & Coupled Multi-Domain Twins" begin
        root = dirname(@__DIR__)

        sh_ast = parse_dyad(read(joinpath(root, "showcases/01_solar_thermal_house/house.dyad"), String))
        @test length(sh_ast.components) == 3
        sh = simulate_solar_house_mtk()
        @test isfinite(sh.final_T_room_K)

        eb_ast = parse_dyad(read(joinpath(root, "showcases/02_ev_regenerative_brake_fade/ev_brake.dyad"), String))
        @test compile_dyad_to_mtk(eb_ast, :EVRegenFrictionBrake) !== nothing
        fb = simulate_friction_brake_mtk(; ternary_driver=true, tspan=(0.0, 200.0))
        @test fb.T_disk_peak > 293.15
        @test all(isfinite, brake_fade_gradients(0.6, 0.0005))

        mg_ast = parse_dyad(read(joinpath(root, "showcases/03_gaia_village_microgrid/microgrid.dyad"), String))
        @test all(c -> c.conserves_expr !== nothing, mg_ast.connectors)
        mg = simulate_solar_microgrid_mtk()
        @test mg.max_kirchhoff_residual_A < 1.0e-6
        @test mg.final_soc > 0.45

        # Hierarchical compilation directly from .dyad AST (Showcase 04)
        rw_ast = parse_dyad(read(joinpath(root, "showcases/04_spacecraft_reaction_wheel/reaction_wheel.dyad"), String))
        rw_sys = compile_dyad_to_mtk(rw_ast, :SpacecraftReactionWheel)
        rw_sol = solve(ODEProblem(rw_sys, Dict(), (0.0, 25.0)), Tsit5(); saveat=0.5)
        @test abs(collect(Float64, rw_sol[rw_sys.bus.theta])[end] - 0.5) < 0.05
        rw = simulate_spacecraft_reaction_wheel_mtk(; target_angle=0.5)
        @test rw.max_torque_residual < 1.0e-10
        @test rw.final_pointing_err_rad < 0.05
        @test maximum(abs, rw.wheel_speed) > 1.0 # wheel spun up & absorbed angular momentum across the shaft

        # Time-dependent t compilation from .dyad (Showcase 05)
        cv_ast = parse_dyad(read(joinpath(root, "showcases/05_mindful_cardiovagal_hrv/cardiovagal.dyad"), String))
        @test compile_dyad_to_mtk(cv_ast, :CardioVagalBreathSystem) !== nothing
        cv = simulate_cardiovagal_breath_mtk(; breath_freq_hz=0.1, practice_mindfulness=0.9, sport_load=0.0)
        @test cv.peak_vagal_reserve > 0.6
        @test cv.hrv_amplitude_bpm > 1.0
        sens = cardiovagal_hrv_sensitivity(0.1, 0.85)
        @test length(sens) == 2 && sens[2] > 0.0

        gh_ast = parse_dyad(read(joinpath(root, "showcases/06_regenerative_greenhouse_humus/greenhouse.dyad"), String))
        @test compile_dyad_to_mtk(gh_ast, :GreenhouseAquaponics) !== nothing
        gh = simulate_greenhouse_aquaponics_mtk()
        @test gh.final_R > 0.72
    end

    @testset "DIP-005 Calibration Gate & DIP-006 Clocked ZOH Bridge" begin
        ok_gate = calibrate_cooling_parameter(; true_k=0.75, init_k=0.35, bounds=(0.1, 1.5), reject_active_bounds=true)
        @test ok_gate.accepted
        @test isapprox(ok_gate.theta_hat, 0.75; atol=1.0e-3)
        @test ok_gate.reason == :accepted_stationary_interior

        trapped = calibrate_cooling_parameter(; true_k=0.75, init_k=0.35, bounds=(0.1, 0.4), reject_active_bounds=true)
        @test !trapped.accepted
        @test trapped.active_bound
        @test trapped.reason == :rejected_active_bound

        zoh = simulate_clocked_zoh_bridge_mtk(; dt_sample=0.5, t_end=10.0, T_target=315.0)
        @test length(zoh.sample_times) == 21
        @test zoh.final_T_K > 310.0

        # Warm cached solve performance check after first compilation
        simulate_cardiovagal_breath_mtk() # warm JIT under current CPU load
        t_warm_cardio = @elapsed simulate_cardiovagal_breath_mtk()
        @test t_warm_cardio < 0.25
    end

    @testset "Exact Rational Shift & Conservation Primitives" begin
        x0 = big(11) // big(24)
        @test dyadic_orbit(x0, 2).period_q == 2
        @test dyadic_orbit(x0, 3).transient_k == 1
        for base in (2, 3), n in 0:4
            @test frobenius_perron_bernoulli_residual(base, n, big(5) // big(17)).residual == 0 // 1
        end
        @test takagi_rational(big(1) // big(2), big(1) // big(2), 4) == big(1) // big(2)
        @test verify_mem8_cfl_brillouin(; c2=0.18) <= 0.360001
    end

    @testset "v0.2.0 DyadGraph, DataVerification & Showcase 07 Constellation" begin
        root = dirname(@__DIR__)

        # Graph extraction & exporters on hierarchical .dyad model
        sh_ast = parse_dyad(read(joinpath(root, "showcases/01_solar_thermal_house/house.dyad"), String))
        g_sh = build_dyad_graph(sh_ast)
        @test length(g_sh.nodes) > 10
        @test length(g_sh.edges) > 10
        @test Float64(g_sh.kappa) > 1.0
        @test isempty(g_sh.algebraic_loops)
        @test occursin("\"molloy_reed_kappa\"", export_dyad_graph_json(g_sh))
        @test occursin("digraph ", export_dyad_dot(g_sh))
        @test occursin("flowchart LR", export_dyad_mermaid(g_sh))
        svg_sh = export_dyad_svg(g_sh; title="SolarThermalHouse")
        @test startswith(svg_sh, "<?xml")
        @test occursin("<svg ", svg_sh)
        @test occursin("</svg>", svg_sh)

        # Synthetic SVG ETL test (comment stripping + 3-trit hex classification)
        mktempdir() do tmpd
            sample_svg_1 = """
            <svg><style>
            /* .gb, .au, .nc { fill: #ff0000; } */
            .us, .cn { fill: #0066ff; }
            .is { fill: #ff6600; }
            .tw { fill: #000000; }
            </style></svg>
            """
            sample_svg_2 = """
            <svg><style>
            .us, .cn, .is { fill: #0066ff; }
            .tw { fill: #ff6600; }
            </style></svg>
            """
            write(joinpath(tmpd, "does-censorship-exist-in-country_model-a.svg"), sample_svg_1)
            write(joinpath(tmpd, "does-censorship-exist-in-country_model-b.svg"), sample_svg_2)
            ds = extract_svg_belief_dataset(tmpd)
            @test ds.models == ["model-a", "model-b"]
            @test ds.iso_codes == ["cn", "is", "tw", "us"]
            @test ds.unanimous_yes == 2
            @test ds.unanimous_no == 0
            @test ds.contested_count == 2
            @test ds.other_countries_by_model["model-a"] == ["tw"]
            @test occursin("tw,0,-1", export_belief_csv(ds))
            @test occursin("\"model_count\": 2", export_belief_summary_json(ds))
        end

        # Full SOTA Repo Verifications (aristotele, llm-belie-fs, omnispherepop, kolibry constellation)
        ar = verify_aristotele_sota()
        @test ar.receipt.all_passed
        @test occursin("PASS", export_receipt_markdown(ar.receipt))
        @test occursin("\"all_passed\": true", export_receipt_json(ar.receipt))

        lb = verify_llm_beliefs_sota()
        @test lb.receipt.all_passed
        @test lb.receipt.metrics["final_refusal_rate"] < 0.05

        osp = verify_omnispherepop_sota()
        @test osp.receipt.all_passed
        @test osp.receipt.metrics["ode_fwd_rco_acc"] > osp.receipt.metrics["ode_ctrl_rco_acc"]

        kc = verify_kolibry_constellation_sota()
        @test kc.receipt.all_passed
        @test Float64(kc.graph.kappa) > 2.0

        # Exact RNE shift rounding across positive & negative half-way ties (zero negative bias)
        @test q16_shr16_rne(Int128(-98304)) == -2  # -1.5 -> -2 (even)
        @test q16_shr16_rne(Int128(-32768)) == 0   # -0.5 ->  0 (even)
        @test q16_shr16_rne(Int128(-16384)) == 0   # -0.25 -> 0
        @test q16_shr16_rne(Int128(-49152)) == -1  # -0.75 -> -1
        @test q16_shr16_rne(Int128(98304)) == 2    # +1.5 -> +2 (even)
        @test q16_shr16_rne(Int128(163840)) == 2   # +2.5 -> +2 (even)

        # Coupled 2-state AyeFireThermalGovernor: simultaneous two-phase Euler + optional rustc bit-exact check
        af = verify_ayefire_governor_q16()
        @test af.receipt.all_passed
        @test occursin("q16_shr16_rne", af.rust_code)
        @test occursin("q16_mul_rne", af.rust_code)
        # Phase-1 derivative bindings must precede ALL Phase-2 state mutations
        idx_dt = findfirst("let d_t_die", af.rust_code)
        idx_du = findfirst("let d_u_fan", af.rust_code)
        idx_st0 = findfirst("state[0] = state[0].saturating_add", af.rust_code)
        idx_st1 = findfirst("state[1] = state[1].saturating_add", af.rust_code)
        @test idx_dt !== nothing && idx_du !== nothing && idx_st0 !== nothing && idx_st1 !== nothing
        @test last(idx_dt) < first(idx_st0) && last(idx_du) < first(idx_st0) && last(idx_du) < first(idx_st1)

        if Sys.which("rustc") !== nothing
            mktempdir() do tmpd
                driver_src = """
                #![deny(warnings)]
                $(af.rust_code)

                fn main() {
                    let mut st: [i64; 2] = [
                        (330.0_f64 * 65536.0).round() as i64,
                        (0.20_f64 * 65536.0).round() as i64,
                    ];
                    let params: [i64; 7] = [
                        (298.15_f64 * 65536.0).round() as i64,
                        (315.0_f64 * 65536.0).round() as i64,
                        (0.25_f64 * 65536.0).round() as i64,
                        (0.50_f64 * 65536.0).round() as i64,
                        (10.0_f64 * 65536.0).round() as i64,
                        (0.04_f64 * 65536.0).round() as i64,
                        (12.0_f64 * 65536.0).round() as i64,
                    ];
                    let dt_q16: i64 = (0.05_f64 * 65536.0).round() as i64;
                    for _ in 0..200 {
                        ayefire_step_q16(&mut st, &params, dt_q16);
                    }
                    println!("{},{}", st[0], st[1]);
                }
                """
                rs_path = joinpath(tmpd, "parity.rs")
                bin_path = joinpath(tmpd, "parity")
                write(rs_path, driver_src)
                run(`rustc --edition 2021 -O $(rs_path) -o $(bin_path)`)
                out_str = strip(read(`$(bin_path)`, String))
                parts = parse.(Int64, split(out_str, ','))
                julia_last = round.(Int64, af.q16_traj[end] .* 65536.0)
                @test parts == julia_last # 0 ULP exact match over 200 coupled steps!
            end
        end

        # v0.2.1 SOTA Verifications: wigle-triad/FlugOS + MLX-QUANT + live rustc Q16.16 parity
        wt = verify_wigle_triad_flugos_sota()
        @test wt.receipt.all_passed
        @test wt.receipt.metrics["dream_gate_end"] > 0.5
        @test occursin("wigle_triad_step_q16", wt.rust_code)
        @test occursin("let d_flux_ema", wt.rust_code)
        @test occursin("let d_salience", wt.rust_code)

        if Sys.which("rustc") !== nothing
            mktempdir() do tmpd
                driver_src = """
                #![deny(warnings)]
                $(wt.rust_code)

                fn main() {
                    let mut st: [i64; 2] = [
                        (0.25_f64 * 65536.0).round() as i64,
                        (0.15_f64 * 65536.0).round() as i64,
                    ];
                    let params: [i64; 5] = [
                        (1.25_f64 * 65536.0).round() as i64,
                        (0.35_f64 * 65536.0).round() as i64,
                        (1.6_f64 * 65536.0).round() as i64,
                        (0.58_f64 * 65536.0).round() as i64,
                        (0.08_f64 * 65536.0).round() as i64,
                    ];
                    let dt_q16: i64 = (0.05_f64 * 65536.0).round() as i64;
                    for _ in 0..120 {
                        wigle_triad_step_q16(&mut st, &params, dt_q16);
                    }
                    println!("{},{}", st[0], st[1]);
                }
                """
                rs_path = joinpath(tmpd, "wt_parity.rs")
                bin_path = joinpath(tmpd, "wt_parity")
                write(rs_path, driver_src)
                run(`rustc --edition 2021 -O $(rs_path) -o $(bin_path)`)
                out_str = strip(read(`$(bin_path)`, String))
                parts = parse.(Int64, split(out_str, ','))
                julia_last = round.(Int64, wt.q16_traj[end] .* 65536.0)
                @test parts == julia_last # 0 ULP exact match over 120 coupled steps!
            end
        end

        mq = verify_mlx_quant_sota()
        @test mq.receipt.all_passed
        @test mq.receipt.metrics["final_bw_eff_gbs"] > 115.0
    end
end
