using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "brake_kernel.dyad"), String))
println("=== 1. Zero-Float Rust Q16.16 Kernel (DIP-007) ===")
println(emit_rust_fixed_q16_kernel(ast, :SovereignThermalKernel; fname="sovereign_thermal_step_q16"))

# Differential parity check between exact MTK Tsit5 and pure integer Q16.16 Euler step
sys = compile_dyad_to_mtk(ast, :SovereignThermalKernel)
sol = solve(ODEProblem(sys, Dict(), (0.0, 2.0)), Tsit5(); saveat=0.05)

q16_traj = simulate_q16_euler(
    (st, p) -> Int64[-((p[2] * (st[1] - p[1])) >> 16)], # sorted params: [T_amb, k_cool]
    [360.0],
    [293.15, 0.75],
    0.05,
    40,
)
max_err = maximum(abs(q16_traj[i][1] - collect(Float64, sol[sys.T_disk])[i]) for i in eachindex(q16_traj))
println("Q16.16 vs float64 Tsit5 max trajectory diff over 2.0s: ", round(max_err; digits=3), " K")

println("\n=== 2. C99 Smooth FrictionBrake Kernel ===")
println(emit_brake_c_kernel())
