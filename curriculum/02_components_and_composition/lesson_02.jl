using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "rc_thermal_chain.dyad"), String))
sys = compile_dyad_to_mtk(ast, :RcThermalChain)
sol = solve(ODEProblem(sys, Dict(), (0.0, 40.0)), Tsit5(); saveat=1.0)
println(lineplot(collect(Float64, sol.t), collect(Float64, sol[sys.T2]); title="RcThermalChain Secondary Mass T2(t)", xlabel="t [s]", ylabel="K"))
