module DyadZeroToHero

using ForwardDiff
using ModelingToolkit
using ModelingToolkit: D_nounits as D, t_nounits as t
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqTsit5
using Symbolics

include("DyadParser.jl")
include("DyadGraph.jl")
include("DataVerification.jl")
include("Showcases.jl")
include("RepoVerifications.jl")

using .DyadParser
using .DyadGraph
using .DataVerification
using .Showcases
using .RepoVerifications

export BeliefDatasetSummary,
    BernoulliResidResult,
    BrakeTwinResult,
    CalibrationAcceptanceGate,
    CardiovagalResult,
    ClockedBridgeResult,
    ConstellationReport,
    DyadAnalysisAST,
    DyadChildAST,
    DyadComponentAST,
    DyadConnectorAST,
    DyadDiagnostic,
    DyadGraphEdge,
    DyadGraphNode,
    DyadModuleAST,
    DyadParamAST,
    DyadSystemGraph,
    DyadVarAST,
    DyadicOrbitResult,
    GreenhouseAquaponicsResult,
    HumusTwinResult,
    MicrogridResult,
    ReactionWheelResult,
    SolarHouseResult,
    VerificationCheck,
    VerificationReceipt,
    brake_fade_gradients,
    build_dyad_graph,
    build_friction_brake_system,
    build_ultra_humus_system,
    build_verification_receipt,
    build_weighted_similarity_graph,
    calibrate_cooling_parameter,
    cardiovagal_hrv_sensitivity,
    check_causal_gap,
    check_conservation,
    check_finite_complete,
    check_monotone_nonincreasing,
    check_q16_parity,
    compile_dyad_to_mtk,
    dyadic_orbit,
    emit_brake_c_kernel,
    emit_rust_fixed_q16_kernel,
    export_belief_csv,
    export_belief_summary_json,
    export_dyad_dot,
    export_dyad_graph_json,
    export_dyad_mermaid,
    export_dyad_svg,
    export_receipt_json,
    export_receipt_markdown,
    extract_svg_belief_dataset,
    frobenius_perron_bernoulli_residual,
    lint_dyad,
    lint_dyad_json,
    load_dyad_with_layout,
    mem8_dispersion_sin2_half_omega,
    molloy_reed_kappa,
    parse_dyad,
    q16_mul_rne,
    q16_shr16_rne,
    reg_abs,
    reg_sign,
    simulate_cardiovagal_breath_mtk,
    simulate_clocked_zoh_bridge_mtk,
    simulate_friction_brake_mtk,
    simulate_greenhouse_aquaponics_mtk,
    simulate_q16_euler,
    simulate_solar_house_mtk,
    simulate_solar_microgrid_mtk,
    simulate_spacecraft_reaction_wheel_mtk,
    simulate_ultra_humus_mtk,
    takagi_rational,
    trit_gate,
    verify_aristotele_sota,
    verify_ayefire_governor_q16,
    verify_kolibry_constellation_sota,
    verify_llm_beliefs_sota,
    verify_mem8_cfl_brillouin,
    verify_mlx_quant_sota,
    verify_omnispherepop_sota,
    verify_wigle_triad_flugos_sota

struct DyadicOrbitResult
    x0::Rational{BigInt}
    base::Int
    orbit::Vector{Rational{BigInt}}
    digits::Vector{Int}
    transient_k::Int
    period_q::Int
end

function dyadic_orbit(
    x0::Rational{BigInt}, base::Int=2; max_steps::Int=64
)::DyadicOrbitResult
    base >= 2 || throw(ArgumentError("base must be >= 2"))
    cur = mod(x0, one(Rational{BigInt}))
    orbit = Rational{BigInt}[cur]
    digits = Int[]
    transient_k = -1
    period_q = -1

    for _ in 1:max_steps
        scaled = cur * base
        d = Int(floor(scaled))
        nxt = scaled - d
        push!(digits, d)
        idx = findfirst(==(nxt), orbit)
        push!(orbit, nxt)
        if idx !== nothing
            transient_k = idx - 1
            period_q = length(orbit) - idx
            break
        end
        cur = nxt
    end

    return DyadicOrbitResult(
        mod(x0, one(Rational{BigInt})), base, orbit, digits, transient_k, period_q
    )
end

function _bernoulli_poly(n::Int, x::Rational{BigInt})::Rational{BigInt}
    if n == 0
        return one(Rational{BigInt})
    elseif n == 1
        return x - (1 // 2)
    elseif n == 2
        return x^2 - x + (1 // 6)
    elseif n == 3
        return x^3 - (3 // 2) * x^2 + (1 // 2) * x
    elseif n == 4
        return x^4 - 2 * x^3 + x^2 - (1 // 30)
    else
        throw(ArgumentError("supported degree n in 0..4"))
    end
end

struct BernoulliResidResult
    lhs::Rational{BigInt}
    rhs::Rational{BigInt}
    residual::Rational{BigInt}
end

function frobenius_perron_bernoulli_residual(
    base::Int, n::Int, x::Rational{BigInt}
)::BernoulliResidResult
    base >= 2 || throw(ArgumentError("base must be >= 2"))
    b = big(base)
    acc = zero(Rational{BigInt})
    for j in 0:(base - 1)
        acc += _bernoulli_poly(n, (x + j) // b)
    end
    lhs = acc // b
    rhs = (one(Rational{BigInt}) // (b^n)) * _bernoulli_poly(n, x)
    return BernoulliResidResult(lhs, rhs, lhs - rhs)
end

function takagi_rational(
    x::Rational{BigInt}, w::Rational{BigInt}, depth::Int=6
)::Rational{BigInt}
    acc = zero(Rational{BigInt})
    scale_x = x
    for k in 0:depth
        f = mod(scale_x, one(Rational{BigInt}))
        tri = min(f, one(Rational{BigInt}) - f)
        acc += (w^k) * tri
        scale_x *= 2
    end
    return acc
end

@connector function SplinePort(; name)
    vars = @variables begin
        omega(t)
        tau(t), [connect = Flow]
    end
    return System(Equation[], t, vars, []; name=name)
end

@connector function HeatPort(; name)
    vars = @variables begin
        T(t)
        Q_flow(t), [connect = Flow]
    end
    return System(Equation[], t, vars, []; name=name)
end

function _vehicle_drive_component(; name, ternary_driver::Bool=false)
    @named shaft = SplinePort()
    ps = @parameters begin
        J_eff = 52.5
        R_wheel = 0.15
        d_road = 30.0
        base_torque = 150.0
        tau_pt = 0.2
        v_offset = 15.2
        v_amp = 14.0
        freq = 0.02
        k_driver = 0.35
    end
    vars = @variables begin
        omega(t) = 1.0
        tau_drive(t) = 0.0
        v_veh(t)
        v_ref(t)
        err(t)
        u_cmd(t)
        throttle(t)
        brake_cmd(t)
    end
    cmd_expr = if ternary_driver
        0.5 * (tanh((err - 0.8) / 0.25) + tanh((err + 0.8) / 0.25))
    else
        tanh(k_driver * err)
    end
    smooth_pos = 0.5 * (u_cmd + sqrt(u_cmd^2 + 1.0e-4))
    smooth_neg = 0.5 * (-u_cmd + sqrt(u_cmd^2 + 1.0e-4))
    eqs = [
        v_veh ~ omega * R_wheel,
        v_ref ~ v_offset + v_amp * sin(2 * pi * freq * t),
        err ~ v_ref - v_veh,
        u_cmd ~ cmd_expr,
        throttle ~ min(1.0, smooth_pos),
        brake_cmd ~ min(1.0, smooth_neg),
        D(tau_drive) ~ (throttle * base_torque * 8.0 - tau_drive) / tau_pt,
        shaft.omega ~ omega,
        J_eff * D(omega) ~ tau_drive + shaft.tau - d_road * R_wheel * v_veh,
    ]
    return System(eqs, t, vars, ps; systems=[shaft], name=name)
end

function _friction_brake_component(; name)
    @named shaft = SplinePort()
    @named disk = HeatPort()
    @named pad = HeatPort()
    ps = @parameters begin
        R_eff = 0.15
        N_surfaces = 2.0
        N_wheels = 4.0
        F_norm_max = 5000.0
        mu_0 = 0.4
        alpha_T = 0.0005
        T_ref = 293.15
        f_partition = 0.6
        omega_eps = 0.5
    end
    vars = @variables begin
        brake_cmd_in(t)
        mu(t)
        T_brake_mag(t)
        P_fric(t)
    end
    smooth_sign = tanh(shaft.omega / omega_eps)
    smooth_abs_omega = shaft.omega * smooth_sign
    eqs = [
        mu ~ mu_0 * (1.0 - alpha_T * (0.5 * (disk.T + pad.T) - T_ref)),
        T_brake_mag ~ mu * (brake_cmd_in * F_norm_max) * R_eff * N_surfaces * N_wheels,
        shaft.tau ~ smooth_sign * T_brake_mag,
        P_fric ~ T_brake_mag * smooth_abs_omega,
        disk.Q_flow ~ -f_partition * P_fric / N_wheels,
        pad.Q_flow ~ -(1.0 - f_partition) * P_fric / N_wheels,
    ]
    return System(eqs, t, vars, ps; systems=[shaft, disk, pad], name=name)
end

function _brake_thermal_component(; name)
    @named heat_disk = HeatPort()
    @named heat_pad = HeatPort()
    ps = @parameters begin
        C_disk = 2500.0
        C_pad = 450.0
        G_rad_pad_disk = 2.5
        h_disk_base = 18.0
        h_pad_base = 4.0
        k_speed = 0.25
        T_ref = 293.15
        omega_eps = 0.5
    end
    vars = @variables begin
        omega_in(t)
        v_in(t)
        T_disk(t) = 293.15
        T_pad(t) = 293.15
    end
    smooth_abs_omega = omega_in * tanh(omega_in / omega_eps)
    eqs = [
        heat_disk.T ~ T_disk,
        heat_pad.T ~ T_pad,
        C_disk * D(T_disk) ~
            heat_disk.Q_flow - (h_disk_base + k_speed * smooth_abs_omega) * (T_disk - T_ref) +
            G_rad_pad_disk * (T_pad - T_disk),
        C_pad * D(T_pad) ~
            heat_pad.Q_flow - (h_pad_base + k_speed * v_in) * (T_pad - T_ref) -
            G_rad_pad_disk * (T_pad - T_disk),
    ]
    return System(eqs, t, vars, ps; systems=[heat_disk, heat_pad], name=name)
end

const _CORE_SYS_LOCK = ReentrantLock()
const _CORE_SYS_CACHE = Dict{Symbol,Any}()

function _cached_core_sys(builder::Function, key::Symbol)
    lock(_CORE_SYS_LOCK) do
        return get!(builder, _CORE_SYS_CACHE, key)
    end
end

function build_friction_brake_system(; ternary_driver::Bool=false)
    key = ternary_driver ? :VehicleFrictionBrake_ternary : :VehicleFrictionBrake_tanh
    return _cached_core_sys(key) do
        vd = _vehicle_drive_component(; name=:vd, ternary_driver=ternary_driver)
        b = _friction_brake_component(; name=:b)
        th = _brake_thermal_component(; name=:th)
        eqs = [
            connect(vd.shaft, b.shaft),
            connect(b.disk, th.heat_disk),
            connect(b.pad, th.heat_pad),
            b.brake_cmd_in ~ vd.brake_cmd,
            th.omega_in ~ vd.omega,
            th.v_in ~ vd.v_veh,
        ]
        mtkcompile(System(eqs, t; systems=[vd, b, th], name=:VehicleFrictionBrake))
    end
end

struct BrakeTwinResult
    times::Vector{Float64}
    speed_mps::Vector{Float64}
    T_disk_K::Vector{Float64}
    T_pad_K::Vector{Float64}
    mu_min::Float64
    T_disk_peak::Float64
    T_pad_peak::Float64
end

function simulate_friction_brake_mtk(;
    f_partition::Float64=0.6,
    alpha_T::Float64=0.0005,
    ternary_driver::Bool=false,
    tspan::Tuple{Float64,Float64}=(0.0, 200.0),
)::BrakeTwinResult
    compiled = build_friction_brake_system(; ternary_driver=ternary_driver)
    u0 = Dict(
        compiled.vd.omega => 1.0,
        compiled.vd.tau_drive => 0.0,
        compiled.th.T_disk => 293.15,
        compiled.th.T_pad => 293.15,
    )
    pmap = Dict(compiled.b.f_partition => f_partition, compiled.b.alpha_T => alpha_T)
    sol = solve(ODEProblem(compiled, merge(u0, pmap), tspan), Tsit5(); reltol=1.0e-6, abstol=1.0e-8, saveat=2.0)

    td = collect(Float64, sol[compiled.th.T_disk])
    tp = collect(Float64, sol[compiled.th.T_pad])
    return BrakeTwinResult(
        collect(Float64, sol.t),
        collect(Float64, sol[compiled.vd.v_veh]),
        td,
        tp,
        minimum(collect(Float64, sol[compiled.b.mu])),
        maximum(td),
        maximum(tp),
    )
end

function brake_fade_gradients(f_part::Float64=0.6, alpha_T::Float64=0.0005)::Vector{Float64}
    compiled = build_friction_brake_system()
    u0 = Dict(
        compiled.vd.omega => 1.0,
        compiled.vd.tau_drive => 0.0,
        compiled.th.T_disk => 293.15,
        compiled.th.T_pad => 293.15,
    )
    base_prob = ODEProblem(compiled, u0, (0.0, 120.0))
    return ForwardDiff.gradient([f_part, alpha_T]) do theta
        pr = remake(
            base_prob;
            p=[compiled.b.f_partition => theta[1], compiled.b.alpha_T => theta[2]],
        )
        sol = solve(pr, Rodas5P(); reltol=1.0e-6, abstol=1.0e-8, save_everystep=false)
        sol[compiled.th.T_disk][end]
    end
end

function emit_brake_c_kernel()::String
    @variables T_disk T_pad omega brake
    @parameters mu_0 alpha_T T_ref F_norm_max R_eff N_surfaces N_wheels f_part
    smooth_abs = sqrt(omega^2 + 0.5^2) - 0.5
    T_int = 0.5 * (T_disk + T_pad)
    mu = mu_0 * (1.0 - alpha_T * (T_int - T_ref))
    T_mag = mu * (brake * F_norm_max) * R_eff * N_surfaces * N_wheels
    P_fric = T_mag * smooth_abs
    q_disk = f_part * P_fric / N_wheels
    q_pad = (1.0 - f_part) * P_fric / N_wheels
    code = Symbolics.build_function(
        [mu, T_mag, q_disk, q_pad],
        [T_disk, T_pad, omega, brake],
        [mu_0, alpha_T, T_ref, F_norm_max, R_eff, N_surfaces, N_wheels, f_part];
        target=Symbolics.CTarget(),
        fname=:dyad_friction_brake_step,
        expression=Val{true},
    )
    return String(code)
end

function molloy_reed_kappa(degrees::AbstractVector{<:Integer})::Rational{BigInt}
    sum_d = sum(big(d) for d in degrees; init=big(0))
    sum_d == 0 && return big(0) // big(1)
    sum_d2 = sum(big(d)^2 for d in degrees; init=big(0))
    return sum_d2 // sum_d
end

struct HumusTwinResult
    times::Vector{Float64}
    H_maom::Vector{Float64}
    C_char::Vector{Float64}
    C_labile::Vector{Float64}
    R_recalcitrance::Vector{Float64}
    Omega_crumb::Vector{Float64}
end

function build_ultra_humus_system()
    return _cached_core_sys(:UltraHumusSystem) do
        ps = @parameters begin
            J_root = 0.045
            alpha_lcp = 0.42
            phi_photo = 1.0
            beta_char = 0.12
            k_ox = 0.003
            k_char_decay = 0.0001
            gamma_char = 0.5
            mu_root_labile = 0.012
            k_labile_turn = 0.06
        end
        vars = @variables begin
            H_maom(t) = 1.8
            C_char(t) = 0.85
            C_labile(t) = 1.4
            R_recalc(t)
            Omega_crumb(t)
        end
        eqs = [
            R_recalc ~ (H_maom + C_char) / (C_labile + H_maom + C_char),
            Omega_crumb ~ min(
                1.0, (0.35 * C_labile * (1.0 + gamma_char * C_char) + 0.25 * H_maom) / (1.0 + 0.5 * C_labile)
            ),
            D(H_maom) ~
                alpha_lcp * phi_photo * J_root +
                beta_char * C_char * 0.05 -
                (k_ox / (1.0 + gamma_char * C_char)) * H_maom,
            D(C_char) ~ -k_char_decay * C_char + 0.002,
            D(C_labile) ~ mu_root_labile * phi_photo - k_labile_turn * C_labile,
        ]
        mtkcompile(System(eqs, t, vars, ps; name=:UltraHumusSystem))
    end
end

function simulate_ultra_humus_mtk(; tspan::Tuple{Float64,Float64}=(0.0, 365.0))::HumusTwinResult
    compiled = build_ultra_humus_system()
    u0 = Dict(
        compiled.H_maom => 1.8,
        compiled.C_char => 0.85,
        compiled.C_labile => 1.4,
    )
    sol = solve(ODEProblem(compiled, u0, tspan), Tsit5(); reltol=1.0e-6, abstol=1.0e-8, saveat=5.0)
    return HumusTwinResult(
        collect(Float64, sol.t),
        collect(Float64, sol[compiled.H_maom]),
        collect(Float64, sol[compiled.C_char]),
        collect(Float64, sol[compiled.C_labile]),
        collect(Float64, sol[compiled.R_recalc]),
        collect(Float64, sol[compiled.Omega_crumb]),
    )
end

mem8_dispersion_sin2_half_omega(kx::Real, ky::Real; c2::Real=0.18) =
    c2 * (sin(kx / 2)^2 + sin(ky / 2)^2)

function verify_mem8_cfl_brillouin(; c2::Float64=0.18)::Float64
    max_val = 0.0
    for kx in range(0.0, pi; length=65), ky in range(0.0, pi; length=65)
        v = mem8_dispersion_sin2_half_omega(kx, ky; c2=c2)
        0.0 <= v < 1.0 || error("mem8 CFL Brillouin violation at ($kx, $ky): $v")
        v > max_val && (max_val = v)
    end
    return max_val
end

end # module DyadZeroToHero
