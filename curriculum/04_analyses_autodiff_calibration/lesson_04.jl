using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "calibration_twin.dyad"), String))
println("DIP-001 static check output:")
for d in lint_dyad(ast)
    println("  -> [", d.code, "] ", d.message)
end

grads = brake_fade_gradients(0.6, 0.0005)
println("Exact ForwardDiff sensitivities on FrictionBrake: dT_disk/df_partition=", round(grads[1]; digits=4), " K, dT_disk/dalpha_T=", round(grads[2]; digits=4), " K")
