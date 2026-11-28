using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

hum = simulate_ultra_humus_mtk(; tspan=(0.0, 365.0))
println("365-day Organic Humus Surrogate Trajectory:")
println("  H_maom: ", round(hum.H_maom[1]; digits=3), " -> ", round(hum.H_maom[end]; digits=3))
println("  R_recalcitrance: ", round(hum.R_recalcitrance[1]; digits=3), " -> ", round(hum.R_recalcitrance[end]; digits=3))
println("  Omega_crumb: ", round(hum.Omega_crumb[end]; digits=3))

zoh = simulate_clocked_zoh_bridge_mtk(; dt_sample=0.5, t_end=10.0, T_target=315.0)
println("DIP-006 Clocked ZOH Bridge (dt=0.5s): ticks=", length(zoh.sample_times), ", final T=", round(zoh.final_T_K; digits=2), " K")
