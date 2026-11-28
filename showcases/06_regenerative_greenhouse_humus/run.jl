using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using UnicodePlots
using DyadZeroToHero

gh = simulate_greenhouse_aquaponics_mtk()
println("Showcase 06: GaiaGreenhouseAquaponics 180d final H_maom = ", round(gh.H_maom[end]; digits=3), " | R_recalcitrance = ", round(gh.final_R; digits=4))
println(lineplot(gh.times, gh.R_recalcitrance; title="Showcase 06: Project ULTRA Soil Recalcitrance R_t", xlabel="Days", ylabel="R_t"))
