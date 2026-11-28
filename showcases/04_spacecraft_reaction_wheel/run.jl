using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using UnicodePlots
using DyadZeroToHero

res = simulate_spacecraft_reaction_wheel_mtk(; target_angle=0.5)
println("Showcase 04: ReactionWheel pointing error = ", round(res.final_pointing_err_rad; digits=5), " rad | torque seam residual = ", res.max_torque_residual, " N*m")
println(lineplot(res.times, res.theta_rad; title="Showcase 04: Spacecraft Attitude Slew (rad)", xlabel="Time [s]", ylabel="rad"))
