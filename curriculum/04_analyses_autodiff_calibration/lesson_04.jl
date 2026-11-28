using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "calibration_twin.dyad"), String))
println("DIP-001 static check output:")
for d in lint_dyad(ast)
    println("  -> [", d.severity, " ", d.code, "] ", d.message)
end

grads = brake_fade_gradients(0.6, 0.0005)
println("Exact ForwardDiff sensitivities on FrictionBrake: dT_disk/df_partition=", round(grads[1]; digits=4), " K, dT_disk/dalpha_T=", round(grads[2]; digits=4), " K")

ok_gate = calibrate_cooling_parameter(; true_k=0.75, init_k=0.35, bounds=(0.1, 1.5), reject_active_bounds=true)
trapped_gate = calibrate_cooling_parameter(; true_k=0.75, init_k=0.35, bounds=(0.1, 0.4), reject_active_bounds=true)
println("DIP-005 interior fit: theta_hat=", round(ok_gate.theta_hat; digits=5), " grad=", round(ok_gate.grad_norm; sigdigits=3), " accepted=", ok_gate.accepted, " (", ok_gate.reason, ")")
println("DIP-005 bound-trapped fit: theta_hat=", round(trapped_gate.theta_hat; digits=5), " grad=", round(trapped_gate.grad_norm; sigdigits=3), " accepted=", trapped_gate.accepted, " (", trapped_gate.reason, ")")
