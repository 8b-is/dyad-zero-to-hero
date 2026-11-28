using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

dyad_src = read(joinpath(@__DIR__, "hello_cooling.dyad"), String)
ast = parse_dyad(dyad_src)
diags = lint_dyad(ast)
println("Parsed components: ", [c.name for c in ast.components], " | lint diagnostics: ", length(diags))

sys = compile_dyad_to_mtk(ast, :HelloCooling)
sol = solve(ODEProblem(sys, Dict(), (0.0, 12.0)), Tsit5(); saveat=0.4)

temps = collect(Float64, sol[sys.mass.T])
qflows = collect(Float64, sol[sys.mass.port.Q_flow])
println("Initial T = $(round(temps[1]; digits=2)) K -> Final T = $(round(temps[end]; digits=2)) K")
println("Net heat flow at equilibrium = $(round(qflows[end]; digits=4)) W")
println(lineplot(collect(Float64, sol.t), temps; title="HelloCooling (Compiled from .dyad)", xlabel="Time [s]", ylabel="T [K]"))
