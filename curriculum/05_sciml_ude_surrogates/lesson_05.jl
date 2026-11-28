using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

hum = simulate_ultra_humus_mtk(; tspan=(0.0, 365.0))
println("365-day UltraHumus trajectory:")
println("  H_maom: ", round(hum.H_maom[1]; digits=3), " -> ", round(hum.H_maom[end]; digits=3))
println("  R_recalcitrance: ", round(hum.R_recalcitrance[1]; digits=3), " -> ", round(hum.R_recalcitrance[end]; digits=3), " (threshold >= 0.75)")
println("  Omega_crumb: ", round(hum.Omega_crumb[end]; digits=3))
