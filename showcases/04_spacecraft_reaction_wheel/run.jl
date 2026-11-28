using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "reaction_wheel.dyad"), String))
sys = compile_dyad_to_mtk(ast, :SpacecraftReactionWheel)
dyad_sol = solve(ODEProblem(sys, Dict(), (0.0, 25.0)), Tsit5(); saveat=1.0)
println("Compiled reaction_wheel.dyad final theta = ", round(collect(Float64, dyad_sol[sys.bus.theta])[end]; digits=4), " rad")

res = simulate_spacecraft_reaction_wheel_mtk(; target_angle=0.5)
println("Showcase 04: ReactionWheel pointing error = ", round(res.final_pointing_err_rad; digits=5), " rad | torque seam residual = ", res.max_torque_residual, " N*m")
println(lineplot(res.times, res.theta_rad; title="Showcase 04: Spacecraft Attitude Slew (rad)", xlabel="Time [s]", ylabel="rad"))
