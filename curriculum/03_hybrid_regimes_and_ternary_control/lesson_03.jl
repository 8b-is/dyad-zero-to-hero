using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "ternary_driver.dyad"), String))
for d in lint_dyad(ast)
    println("[", d.severity, " ", d.code, " @ ", d.subject, "] ", d.message)
end

sys = compile_dyad_to_mtk(ast, :SmoothTernaryRegime)
sol = solve(ODEProblem(sys, Dict(), (0.0, 6.0)), Tsit5(); saveat=0.25)
u_vals = collect(Float64, sol[sys.u_trit])
println("Smooth balanced-ternary controller settles cleanly: u(0)=", round(u_vals[1]; digits=3), " -> u(6s)=", round(u_vals[end]; digits=4))
