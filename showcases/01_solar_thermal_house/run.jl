using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "house.dyad"), String))
diags = lint_dyad(ast)
println("Parsed house.dyad components=", [c.name for c in ast.components], " | diagnostics=", length(diags))

res = simulate_solar_house_mtk()
println("SolarThermalHouse final T_room = ", round(res.final_T_room_K - 273.15; digits=2), " C")
println(lineplot(res.times, res.T_room_K .- 273.15; title="Showcase 01: Solar Thermal House Room Temp (C)", xlabel="Hours", ylabel="C"))
