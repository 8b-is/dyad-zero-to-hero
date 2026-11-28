using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using ModelingToolkit
using OrdinaryDiffEqTsit5
using UnicodePlots
using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "cardiovagal.dyad"), String))
sys = compile_dyad_to_mtk(ast, :CardioVagalBreathSystem)
dyad_sol = solve(ODEProblem(sys, Dict(), (0.0, 60.0)), Tsit5(); saveat=1.0)
println("Compiled cardiovagal.dyad steady vagal = ", round(collect(Float64, dyad_sol[sys.vagal])[end]; digits=3))

med = simulate_cardiovagal_breath_mtk(; breath_freq_hz=0.1, practice_mindfulness=0.92, sport_load=0.0)
rush = simulate_cardiovagal_breath_mtk(; breath_freq_hz=0.28, practice_mindfulness=0.15, sport_load=0.7)
sens = cardiovagal_hrv_sensitivity(0.1, 0.85)

println("=== Showcase 05: Autonomic Breath & HRV Resonance (0.1 Hz Coherent vs Rushed) ===")
println("  0.1 Hz Slow Coherent Breath : mean HR = ", round(med.mean_hr_bpm; digits=1), " bpm | HRV RSA swing = ", round(med.hrv_amplitude_bpm; digits=2), " bpm | peak vagal = ", round(med.peak_vagal_reserve; digits=3))
println("  Rushed / Stressed Baseline  : mean HR = ", round(rush.mean_hr_bpm; digits=1), " bpm | HRV RSA swing = ", round(rush.hrv_amplitude_bpm; digits=2), " bpm | peak vagal = ", round(rush.peak_vagal_reserve; digits=3))
println("  ForwardDiff sensitivity d(vagal)/d([breath_freq, mindfulness]) = ", round.(sens; digits=4))
println(lineplot(med.times, med.heart_rate_bpm; title="Coherent 0.1 Hz Breath Heart Rate Oscillation (bpm)", xlabel="Time [s]", ylabel="BPM"))
