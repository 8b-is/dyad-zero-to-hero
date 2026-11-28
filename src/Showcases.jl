module Showcases

using ForwardDiff
using ModelingToolkit
using ModelingToolkit: D_nounits as D, t_nounits as t
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqTsit5

export CalibrationAcceptanceGate,
    CardiovagalResult,
    ClockedBridgeResult,
    GreenhouseAquaponicsResult,
    MicrogridResult,
    ReactionWheelResult,
    SolarHouseResult,
    calibrate_cooling_parameter,
    cardiovagal_hrv_sensitivity,
    simulate_cardiovagal_breath_mtk,
    simulate_clocked_zoh_bridge_mtk,
    simulate_greenhouse_aquaponics_mtk,
    simulate_solar_house_mtk,
    simulate_solar_microgrid_mtk,
    simulate_spacecraft_reaction_wheel_mtk

@connector function ElectricalPin(; name)
    vars = @variables begin
        v(t)
        i(t), [connect = Flow]
    end
    return System(Equation[], t, vars, []; name=name)
end

@connector function ThermalPort(; name)
    vars = @variables begin
        T(t)
        Q_flow(t), [connect = Flow]
    end
    return System(Equation[], t, vars, []; name=name)
end

@connector function MechShaftPort(; name)
    vars = @variables begin
        omega(t)
        tau(t), [connect = Flow]
    end
    return System(Equation[], t, vars, []; name=name)
end

_reg_sign(x, eps=0.05) = x / sqrt(x^2 + eps^2)
_trit_gate(x, band=0.5, steep=0.2) = 0.5 * (tanh((x - band) / steep) + tanh((x + band) / steep))

struct CardiovagalResult
    times::Vector{Float64}
    heart_rate_bpm::Vector{Float64}
    vagal_tone::Vector{Float64}
    respiratory_phase::Vector{Float64}
    hrv_amplitude_bpm::Float64
    mean_hr_bpm::Float64
    peak_vagal_reserve::Float64
end

"""
    simulate_cardiovagal_breath_mtk(; breath_freq_hz=0.1, practice_mindfulness=0.85, sport_load=0.0, tspan=(0.0, 60.0))

Acausal autonomic cardiorespiratory twin modeling respiratory sinus arrhythmia (RSA),
coherent `0.1 Hz` yoga/meditation breathing, and aerobic workload recovery.
"""
function simulate_cardiovagal_breath_mtk(;
    breath_freq_hz::Float64=0.1,
    practice_mindfulness::Float64=0.85,
    sport_load::Float64=0.0,
    tspan::Tuple{Float64,Float64}=(0.0, 60.0),
)::CardiovagalResult
    ps = @parameters begin
        f_breath = breath_freq_hz
        mindfulness = practice_mindfulness
        sport = sport_load
        hr_base = 64.0
        tau_v = 1.6
        tau_s = 6.0
        tau_hr = 1.2
    end
    vars = @variables begin
        breath_wave(t)
        vagal(t) = 0.5
        symp(t) = 0.25
        hr(t) = 68.0
    end
    eqs = [
        breath_wave ~ sin(2 * pi * f_breath * t),
        D(vagal) ~ (0.35 + 0.55 * mindfulness + 0.25 * breath_wave - vagal) / tau_v,
        D(symp) ~ (0.15 + 0.85 * sport - 0.12 * mindfulness * vagal - symp) / tau_s,
        D(hr) ~ (hr_base + 48.0 * symp - 22.0 * vagal - hr) / tau_hr,
    ]
    sys = mtkcompile(System(eqs, t, vars, ps; name=:CardioVagalBreathSystem))
    sol = solve(ODEProblem(sys, Dict(), tspan), Tsit5(); reltol=1.0e-7, abstol=1.0e-9, saveat=0.25)

    hr_vals = collect(Float64, sol[sys.hr])
    vag_vals = collect(Float64, sol[sys.vagal])
    br_vals = collect(Float64, sol[sys.breath_wave])
    tail_idx = max(1, div(length(hr_vals), 2))
    hr_tail = hr_vals[tail_idx:end]
    return CardiovagalResult(
        collect(Float64, sol.t),
        hr_vals,
        vag_vals,
        br_vals,
        maximum(hr_tail) - minimum(hr_tail),
        sum(hr_tail) / length(hr_tail),
        maximum(vag_vals),
    )
end

"""
    cardiovagal_hrv_sensitivity(breath_freq_hz=0.1, mindfulness=0.85) -> Vector{Float64}

Compute exact `ForwardDiff` gradient `[d(vagal_tail)/d(breath_freq_hz), d(vagal_tail)/d(mindfulness)]`.
"""
function cardiovagal_hrv_sensitivity(
    breath_freq_hz::Float64=0.1, mindfulness::Float64=0.85
)::Vector{Float64}
    ps = @parameters f_breath = breath_freq_hz m_focus = mindfulness
    vars = @variables vagal(t) = 0.5
    eqs = [D(vagal) ~ (0.35 + 0.55 * m_focus + 0.25 * sin(2 * pi * f_breath * t) - vagal) / 1.6]
    sys = mtkcompile(System(eqs, t, vars, ps; name=:VagalSens))
    base_prob = ODEProblem(sys, Dict(), (0.0, 20.0))

    return ForwardDiff.gradient([breath_freq_hz, mindfulness]) do theta
        pr = remake(base_prob; p=[sys.f_breath => theta[1], sys.m_focus => theta[2]])
        sol = solve(pr, Tsit5(); reltol=1.0e-6, abstol=1.0e-8, save_everystep=false)
        sol[sys.vagal][end]
    end
end

struct MicrogridResult
    times::Vector{Float64}
    bus_voltage::Vector{Float64}
    soc::Vector{Float64}
    T_battery_K::Vector{Float64}
    max_kirchhoff_residual_A::Float64
    final_soc::Float64
    peak_battery_K::Float64
end

function _solar_panel_unit(; name, I_sun_val::Float64)
    @named pin = ElectricalPin()
    ps = @parameters I_sun = I_sun_val
    eqs = [pin.i ~ -I_sun * max(0.0, sin(pi * t / 12.0))]
    return System(eqs, t, [], ps; systems=[pin], name=name)
end

function _battery_unit(; name, R_int_val::Float64=0.08)
    @named pin = ElectricalPin()
    @named heat = ThermalPort()
    ps = @parameters begin
        V_oc = 24.0
        R_int = R_int_val
        Q_cap = 120.0
        C_th = 4200.0
    end
    vars = @variables begin
        soc(t) = 0.45
        T_bat(t) = 295.0
    end
    eqs = [
        pin.i ~ (pin.v - V_oc * (0.9 + 0.15 * soc)) / R_int,
        D(soc) ~ pin.i / Q_cap,
        heat.T ~ T_bat,
        C_th * D(T_bat) ~ pin.i^2 * R_int + heat.Q_flow,
    ]
    return System(eqs, t, vars, ps; systems=[pin, heat], name=name)
end

function _dc_load_unit(; name, P_load_val::Float64)
    @named pin = ElectricalPin()
    ps = @parameters P_load = P_load_val
    eqs = [pin.i ~ (P_load / 576.0) * pin.v]
    return System(eqs, t, [], ps; systems=[pin], name=name)
end

function _ambient_convection_unit(; name, G_th_val::Float64=18.0, T_amb_val::Float64=293.15)
    @named heat = ThermalPort()
    ps = @parameters G_th = G_th_val T_amb = T_amb_val
    eqs = [heat.Q_flow ~ G_th * (heat.T - T_amb)]
    return System(eqs, t, [], ps; systems=[heat], name=name)
end

"""
    simulate_solar_microgrid_mtk(; g_sun_peak=18.0, p_dc_load=140.0, tspan=(0.0, 12.0))

Acausal electro-thermal village solar microgrid enforcing Kirchhoff current balance
(`solar.pin.i + battery.pin.i + load.pin.i == 0`) and thermal heat seam conservation
across autonomous `ModelingToolkit` sub-components.
"""
function simulate_solar_microgrid_mtk(;
    g_sun_peak::Float64=18.0,
    p_dc_load::Float64=140.0,
    tspan::Tuple{Float64,Float64}=(0.0, 12.0),
)::MicrogridResult
    solar = _solar_panel_unit(; name=:solar, I_sun_val=g_sun_peak)
    battery = _battery_unit(; name=:battery)
    load = _dc_load_unit(; name=:load, P_load_val=p_dc_load)
    ambient = _ambient_convection_unit(; name=:ambient)

    eqs = [
        connect(solar.pin, battery.pin, load.pin),
        connect(battery.heat, ambient.heat),
    ]
    raw_sys = System(
        eqs,
        t;
        systems=[solar, battery, load, ambient],
        name=:VillageSolarMicrogridSystem,
    )
    sys = mtkcompile(raw_sys)
    u0 = Dict(sys.battery.soc => 0.45, sys.battery.T_bat => 295.0)
    sol = solve(ODEProblem(sys, u0, tspan), Rodas5P(); reltol=1.0e-10, abstol=1.0e-12, saveat=0.25)

    kcl_res = maximum(
        abs.(
            collect(Float64, sol[sys.solar.pin.i]) .+
            collect(Float64, sol[sys.battery.pin.i]) .+
            collect(Float64, sol[sys.load.pin.i])
        ),
    )
    soc_vals = collect(Float64, sol[sys.battery.soc])
    tbat_vals = collect(Float64, sol[sys.battery.T_bat])
    return MicrogridResult(
        collect(Float64, sol.t),
        collect(Float64, sol[sys.battery.pin.v]),
        soc_vals,
        tbat_vals,
        kcl_res,
        soc_vals[end],
        maximum(tbat_vals),
    )
end

struct SolarHouseResult
    times::Vector{Float64}
    T_room_K::Vector{Float64}
    T_mass_K::Vector{Float64}
    heater_trit::Vector{Float64}
    final_T_room_K::Float64
end

function _house_room_zone(; name, T_set_val::Float64)
    @named heat = ThermalPort()
    ps = @parameters C_air = 8.0 G_wall = 0.65 P_heat = 28.0 T_set_p = T_set_val
    vars = @variables T_room(t) = 290.0 T_out(t) u_trit(t)
    eqs = [
        heat.T ~ T_room,
        T_out ~ 282.0 + 7.5 * sin(2 * pi * (t - 8.0) / 24.0),
        u_trit ~ _trit_gate(T_set_p - T_room, 0.8, 0.35),
        C_air * D(T_room) ~
            heat.Q_flow - G_wall * (T_room - T_out) +
            max(0.0, u_trit) * P_heat +
            6.5 * max(0.0, sin(pi * t / 12.0)),
    ]
    return System(eqs, t, vars, ps; systems=[heat], name=name)
end

function _house_masonry_mass(; name)
    @named heat = ThermalPort()
    ps = @parameters C_mass = 36.0 G_rm = 1.9
    vars = @variables T_mass(t) = 291.0
    eqs = [
        heat.Q_flow ~ G_rm * (heat.T - T_mass),
        C_mass * D(T_mass) ~ heat.Q_flow + 4.0 * max(0.0, sin(pi * t / 12.0)),
    ]
    return System(eqs, t, vars, ps; systems=[heat], name=name)
end

"""
    simulate_solar_house_mtk(; T_set=295.15, tspan=(0.0, 24.0))

Multi-zone passive solar house with masonry thermal mass coupled across acausal `ThermalPort` seams.
"""
function simulate_solar_house_mtk(;
    T_set::Float64=295.15,
    tspan::Tuple{Float64,Float64}=(0.0, 24.0),
)::SolarHouseResult
    room = _house_room_zone(; name=:room, T_set_val=T_set)
    masonry = _house_masonry_mass(; name=:masonry)
    eqs = [connect(room.heat, masonry.heat)]
    sys = mtkcompile(System(eqs, t; systems=[room, masonry], name=:SolarThermalHouse))
    sol = solve(ODEProblem(sys, Dict(), tspan), Tsit5(); reltol=1.0e-6, abstol=1.0e-8, saveat=0.5)
    troom = collect(Float64, sol[sys.room.T_room])
    return SolarHouseResult(
        collect(Float64, sol.t),
        troom,
        collect(Float64, sol[sys.masonry.T_mass]),
        collect(Float64, sol[sys.room.u_trit]),
        troom[end],
    )
end

struct ReactionWheelResult
    times::Vector{Float64}
    theta_rad::Vector{Float64}
    omega_sat::Vector{Float64}
    wheel_speed::Vector{Float64}
    max_torque_residual::Float64
    final_pointing_err_rad::Float64
end

"""
    simulate_spacecraft_reaction_wheel_mtk(; target_angle=0.5, tspan=(0.0, 25.0))

1-axis spacecraft bus + reaction wheel coupled across an acausal `MechShaftPort` seam.
Control torque is transmitted across the reaction wheel shaft (`bus.sh.tau + wheel.sh.tau == 0`),
conserving total angular momentum apart from wheel bearing viscous damping and balanced-ternary desaturation.
"""
function simulate_spacecraft_reaction_wheel_mtk(;
    target_angle::Float64=0.5,
    tspan::Tuple{Float64,Float64}=(0.0, 25.0),
)::ReactionWheelResult
    function _bus(; name)
        @named sh = MechShaftPort()
        ps = @parameters I_sat = 24.0
        vars = @variables theta(t) = 0.0 omega(t) = 0.0
        eqs = [
            sh.omega ~ omega,
            D(theta) ~ omega,
            I_sat * D(omega) ~ sh.tau,
        ]
        System(eqs, t, vars, ps; systems=[sh], name=name)
    end
    function _wheel(; name)
        @named sh = MechShaftPort()
        ps = @parameters I_rw = 0.08 kp = 1.8 kd = 6.5 d_visc = 0.002 theta_ref = target_angle
        vars = @variables theta_in(t) omega_w(t) = 0.0 tau_ctrl(t)
        eqs = [
            tau_ctrl ~ kp * (theta_ref - theta_in) - kd * sh.omega,
            sh.tau ~ -tau_ctrl,
            I_rw * D(omega_w) ~
                tau_ctrl - d_visc * _reg_sign(omega_w, 0.2) - 0.04 * _trit_gate(omega_w, 120.0, 10.0),
        ]
        System(eqs, t, vars, ps; systems=[sh], name=name)
    end

    bus = _bus(; name=:bus)
    wheel = _wheel(; name=:wheel)
    eqs = [
        connect(bus.sh, wheel.sh),
        wheel.theta_in ~ bus.theta,
    ]
    sys = mtkcompile(System(eqs, t; systems=[bus, wheel], name=:SpacecraftReactionWheel))
    sol = solve(ODEProblem(sys, Dict(), tspan), Tsit5(); reltol=1.0e-7, abstol=1.0e-9, saveat=0.25)
    t_res = maximum(
        abs.(collect(Float64, sol[sys.bus.sh.tau]) .+ collect(Float64, sol[sys.wheel.sh.tau]))
    )
    th = collect(Float64, sol[sys.bus.theta])
    return ReactionWheelResult(
        collect(Float64, sol.t),
        th,
        collect(Float64, sol[sys.bus.omega]),
        collect(Float64, sol[sys.wheel.omega_w]),
        t_res,
        abs(th[end] - target_angle),
    )
end

struct GreenhouseAquaponicsResult
    times::Vector{Float64}
    T_greenhouse_K::Vector{Float64}
    H_maom::Vector{Float64}
    R_recalcitrance::Vector{Float64}
    final_R::Float64
end

"""
    simulate_greenhouse_aquaponics_mtk(; tspan=(0.0, 180.0))

Coupled greenhouse microclimate and living-root `MAOM` organic humus stabilization twin.
"""
function simulate_greenhouse_aquaponics_mtk(;
    tspan::Tuple{Float64,Float64}=(0.0, 180.0)
)::GreenhouseAquaponicsResult
    ps = @parameters begin
        C_gh = 24.0
        G_env = 0.85
        alpha_photo = 0.042
        beta_char = 0.008
    end
    vars = @variables begin
        T_gh(t) = 293.0
        H_maom(t) = 1.8
        C_char(t) = 0.90
        C_labile(t) = 1.35
        R_recalc(t)
        thermal_act(t)
    end
    eqs = [
        thermal_act ~ max(0.3, min(1.5, 1.0 + 0.04 * (T_gh - 294.0))),
        R_recalc ~ (H_maom + C_char) / (C_labile + H_maom + C_char),
        D(T_gh) ~ (8.5 + 3.0 * sin(2 * pi * t / 30.0) - G_env * (T_gh - 289.0)) / C_gh,
        D(H_maom) ~ alpha_photo * thermal_act + beta_char * C_char - 0.0025 * H_maom,
        D(C_char) ~ -0.0001 * C_char + 0.0022,
        D(C_labile) ~ 0.011 * thermal_act - 0.055 * C_labile,
    ]
    sys = mtkcompile(System(eqs, t, vars, ps; name=:GreenhouseAquaponics))
    sol = solve(ODEProblem(sys, Dict(), tspan), Tsit5(); reltol=1.0e-6, abstol=1.0e-8, saveat=2.0)
    r_vals = collect(Float64, sol[sys.R_recalc])
    return GreenhouseAquaponicsResult(
        collect(Float64, sol.t),
        collect(Float64, sol[sys.T_gh]),
        collect(Float64, sol[sys.H_maom]),
        r_vals,
        r_vals[end],
    )
end

struct CalibrationAcceptanceGate
    theta_hat::Float64
    grad_norm::Float64
    active_bound::Bool
    heldout_rms::Float64
    accepted::Bool
    reason::Symbol
end

"""
    calibrate_cooling_parameter(; true_k=0.75, init_k=0.35, bounds=(0.1, 1.5), grad_norm_max=1e-4, reject_active_bounds=true)

Reference prototype for `DIP-005` calibration stationarity & active-bound acceptance gates:
uses `ForwardDiff` gradients through `OrdinaryDiffEq` trajectories and refuses solutions
that stall with high gradient norm or terminate pinned on a box constraint.
"""
function calibrate_cooling_parameter(;
    true_k::Float64=0.75,
    init_k::Float64=0.35,
    bounds::Tuple{Float64,Float64}=(0.1, 1.5),
    grad_norm_max::Float64=1.0e-4,
    reject_active_bounds::Bool=true,
    max_iters::Int=40,
)::CalibrationAcceptanceGate
    ts = collect(0.0:0.5:5.0)
    obs = [300.0 + 25.0 * exp(-true_k * ti) for ti in ts]

    ps = @parameters k_cool = init_k T_inf = 300.0
    vars = @variables T(t) = 325.0
    sys = mtkcompile(System([D(T) ~ -k_cool * (T - T_inf)], t, vars, ps; name=:CoolingCalib))
    base_prob = ODEProblem(sys, Dict(), (0.0, 5.0))

    function loss(kv)
        pr = remake(base_prob; p=[sys.k_cool => kv[1]])
        sol = solve(pr, Tsit5(); saveat=ts, reltol=1.0e-7, abstol=1.0e-9)
        pred = sol[sys.T]
        return sum((pred[i] - obs[i])^2 for i in eachindex(ts)) / length(ts)
    end

    k = clamp(init_k, bounds[1], bounds[2])
    g_val = 0.0
    for _ in 1:max_iters
        g = ForwardDiff.gradient(loss, [k])[1]
        h = ForwardDiff.hessian(loss, [k])[1, 1]
        g_val = abs(g)
        step = abs(h) > 1.0e-9 ? clamp(g / abs(h), -0.35, 0.35) : 0.05 * g
        k = clamp(k - step, bounds[1], bounds[2])
        if g_val <= grad_norm_max
            break
        end
    end
    final_grad = abs(ForwardDiff.gradient(loss, [k])[1])
    rms = sqrt(loss([k]))
    at_bound = isapprox(k, bounds[1]; atol=1.0e-6) || isapprox(k, bounds[2]; atol=1.0e-6)
    reason = if reject_active_bounds && at_bound
        :rejected_active_bound
    elseif final_grad > grad_norm_max
        :rejected_nonstationary_gradient
    else
        :accepted_stationary_interior
    end
    return CalibrationAcceptanceGate(k, final_grad, at_bound, rms, reason == :accepted_stationary_interior, reason)
end

struct ClockedBridgeResult
    times::Vector{Float64}
    plant_T_K::Vector{Float64}
    zoh_heat_W::Vector{Float64}
    sample_times::Vector{Float64}
    final_T_K::Float64
end

"""
    simulate_clocked_zoh_bridge_mtk(; dt_sample=0.5, t_end=10.0, T_target=315.0)

Reference prototype for `DIP-006` explicit clocked <-> continuous bridge semantics:
a discrete periodic controller samples continuous plant temperature every `dt_sample` seconds
via `PresetTimeCallback` (Zero-Order Hold input `u_zoh`), preventing adaptive solver order collapse.
"""
function simulate_clocked_zoh_bridge_mtk(;
    dt_sample::Float64=0.5,
    t_end::Float64=10.0,
    T_target::Float64=315.0,
)::ClockedBridgeResult
    ps = @parameters C_th = 4.0 G_amb = 0.8 T_amb = 295.0 u_zoh = 0.0
    vars = @variables T(t) = 295.0
    sys = mtkcompile(System([D(T) ~ (u_zoh - G_amb * (T - T_amb)) / C_th], t, vars, ps; name=:ClockedThermalPlant))
    prob = ODEProblem(sys, Dict(), (0.0, t_end))

    sample_times = collect(0.0:dt_sample:t_end)
    tick_set = Set(sample_times)
    zoh_log_t = Float64[]
    zoh_log_u = Float64[]
    kp = 2.4

    # Initial tick command at t = 0
    u0_cmd = clamp(kp * (T_target - 295.0) + 0.8 * (T_target - 295.0), 0.0, 40.0)
    prob = remake(prob; p=[sys.u_zoh => u0_cmd])
    push!(zoh_log_t, 0.0)
    push!(zoh_log_u, u0_cmd)

    cb = ModelingToolkit.SciMLBase.DiscreteCallback(
        (u, t_now, integrator) -> t_now > 0.0 && any(ts -> abs(t_now - ts) < 1.0e-12, tick_set),
        function (integrator)
            T_meas = integrator[sys.T]
            u_cmd = clamp(kp * (T_target - T_meas) + 0.8 * (T_target - 295.0), 0.0, 40.0)
            integrator.ps[sys.u_zoh] = u_cmd
            push!(zoh_log_t, integrator.t)
            push!(zoh_log_u, u_cmd)
        end;
        save_positions=(false, true),
    )

    sol = solve(prob, Tsit5(); callback=cb, tstops=sample_times, reltol=1.0e-7, abstol=1.0e-9, saveat=0.25)
    tvals = collect(Float64, sol[sys.T])
    return ClockedBridgeResult(collect(Float64, sol.t), tvals, zoh_log_u, zoh_log_t, tvals[end])
end

end # module Showcases
