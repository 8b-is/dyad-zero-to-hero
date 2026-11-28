using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "greenhouse.dyad"), String))
sys = compile_dyad_to_mtk(ast, :GreenhouseAquaponics)
dyad_sol = solve(ODEProblem(sys, Dict(), (0.0, 60.0)), Tsit5(); saveat=5.0)
println("Compiled greenhouse.dyad 60d R_recalc = ", round(collect(Float64, dyad_sol[sys.R_recalc])[end]; digits=4))

gh = simulate_greenhouse_aquaponics_mtk()
println("Showcase 06: GreenhouseAquaponics 180d final H_maom = ", round(gh.H_maom[end]; digits=3), " | R_recalcitrance = ", round(gh.final_R; digits=4))
println(lineplot(gh.times, gh.R_recalcitrance; title="Showcase 06: Organic Soil Carbon Recalcitrance R_t", xlabel="Days", ylabel="R_t"))
