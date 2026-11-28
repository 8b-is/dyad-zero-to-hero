using Aqua
using DyadZeroToHero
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

    @testset "Curriculum .dyad Parsing, DIP-2026 Linting & Compilation" begin
        root = dirname(@__DIR__)
        lesson0 = parse_dyad(read(joinpath(root, "curriculum/00_why_acausal/hello_cooling.dyad"), String))
        @test isempty(lint_dyad(lesson0))
        @test compile_dyad_to_mtk(lesson0, :HelloCooling) !== nothing

        lesson2 = parse_dyad(read(joinpath(root, "curriculum/02_components_and_composition/rc_thermal_chain.dyad"), String))
        @test compile_dyad_to_mtk(lesson2, :RcThermalChain) !== nothing

        lesson3 = parse_dyad(read(joinpath(root, "curriculum/03_hybrid_regimes_and_ternary_control/ternary_driver.dyad"), String))
        diags3 = lint_dyad(lesson3)
        @test any(d -> d.code == "DIP003" && d.subject == :LegacyChatterDriver, diags3)
        @test compile_dyad_to_mtk(lesson3, :SmoothTernaryRegime) !== nothing

        lesson4 = parse_dyad(read(joinpath(root, "curriculum/04_analyses_autodiff_calibration/calibration_twin.dyad"), String))
        diags4 = lint_dyad(lesson4)
        @test any(d -> d.code == "DIP001", diags4)

        lesson6 = parse_dyad(read(joinpath(root, "curriculum/06_sovereign_c99_and_rust_codegen/brake_kernel.dyad"), String))
        rust_kernel = emit_rust_fixed_q16_kernel(lesson6, :SovereignThermalKernel)
        @test occursin("i128", rust_kernel)
        @test !occursin("f64", rust_kernel)
        @test occursin("dyad_friction_brake_step", emit_brake_c_kernel())
    end

    @testset "All 6 Multi-Domain Acausal Showcases" begin
        sh = simulate_solar_house_mtk()
        @test isfinite(sh.final_T_room_K)

        fb = simulate_friction_brake_mtk(; ternary_driver=true, tspan=(0.0, 200.0))
        @test fb.T_disk_peak > 293.15
        @test all(isfinite, brake_fade_gradients(0.6, 0.0005))

        mg = simulate_solar_microgrid_mtk()
        @test mg.max_kirchhoff_residual_A < 1.0e-10
        @test mg.final_soc > 0.45

        rw = simulate_spacecraft_reaction_wheel_mtk(; target_angle=0.5)
        @test rw.max_torque_residual < 1.0e-10
        @test rw.final_pointing_err_rad < 0.05

        cv = simulate_cardiovagal_breath_mtk(; breath_freq_hz=0.1, practice_mindfulness=0.9, sport_load=0.0)
        @test cv.peak_vagal_reserve > 0.6
        @test cv.hrv_amplitude_bpm > 1.0
        sens = cardiovagal_hrv_sensitivity(0.1, 0.85)
        @test length(sens) == 2 && sens[2] > 0.0

        gh = simulate_greenhouse_aquaponics_mtk()
        @test gh.final_R > 0.72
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
end
