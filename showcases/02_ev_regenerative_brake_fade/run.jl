using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "ev_brake.dyad"), String))
sys = compile_dyad_to_mtk(ast, :EVRegenFrictionBrake)
dyad_sol = solve(ODEProblem(sys, Dict(), (0.0, 20.0)), Tsit5(); saveat=1.0)
println("Compiled ev_brake.dyad peak T_disk = ", round(maximum(collect(Float64, dyad_sol[sys.T_disk])) - 273.15; digits=2), " C")

res = simulate_friction_brake_mtk(; ternary_driver=true, tspan=(0.0, 200.0))
grads = brake_fade_gradients(0.6, 0.0005)
println("Showcase 02: Full EV/FrictionBrake peak T_disk = ", round(res.T_disk_peak - 273.15; digits=2), " C | min_mu = ", round(res.mu_min; digits=4))
println("Exact ForwardDiff sensitivities [dT_disk/df_part, dT_disk/dalpha_T] = ", grads)
println(lineplot(res.times, res.T_disk_K .- 273.15; title="Showcase 02: Brake Disk Thermal Fade (C)", xlabel="Time [s]", ylabel="C"))
