using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "brake_kernel.dyad"), String))
println("=== 1. Zero-Float Rust Q16.16 Kernel (DIP-006) ===")
println(emit_rust_fixed_q16_kernel(ast, :SovereignThermalKernel; fname="sovereign_thermal_step_q16"))

println("\n=== 2. C99 ISO-friendly FrictionBrake Kernel ===")
println(emit_brake_c_kernel())
