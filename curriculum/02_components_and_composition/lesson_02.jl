using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

dyad_path = joinpath(@__DIR__, "rc_thermal_chain.dyad")
loaded = load_dyad_with_layout(dyad_path)
println("DIP-008 sidecar loaded: ", basename(something(loaded.layout_path, "none")))
println("JSON diagnostics: ", lint_dyad_json(loaded.ast))

sys = compile_dyad_to_mtk(loaded.ast, :RcThermalChain)
sol = solve(ODEProblem(sys, Dict(), (0.0, 40.0)), Tsit5(); saveat=1.0)
println(lineplot(collect(Float64, sol.t), collect(Float64, sol[sys.n2.T2]); title="RcThermalChain Secondary Mass T2(t)", xlabel="t [s]", ylabel="K"))
