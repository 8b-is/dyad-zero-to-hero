using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "microgrid.dyad"), String))
println("Parsed microgrid.dyad: ", [c.name for c in ast.components], " | @conserves=", [c.conserves_expr for c in ast.connectors], " | diagnostics=", length(lint_dyad(ast)))

res = simulate_solar_microgrid_mtk()
println("Showcase 03: VillageSolarMicrogrid final SOC = ", round(res.final_soc * 100; digits=1), "% | peak T_bat = ", round(res.peak_battery_K - 273.15; digits=2), " C | KCL max residual = ", res.max_kirchhoff_residual_A, " A")
println(lineplot(res.times, res.soc .* 100.0; title="Showcase 03: Village Microgrid Battery SOC (%)", xlabel="Hours", ylabel="%"))
