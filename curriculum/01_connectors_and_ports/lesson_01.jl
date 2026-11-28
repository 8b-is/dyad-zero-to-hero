using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using DyadZeroToHero

ast = parse_dyad(read(joinpath(@__DIR__, "multi_domain_ports.dyad"), String))
for c in ast.connectors
    println("Connector ", c.name, " -> potential=", c.potentials, ", flow(sum=0)=", c.flows)
end

mg = simulate_solar_microgrid_mtk()
println("Verified live KCL residual across ElectricalPin seams: max |i_solar + i_batt + i_load| = ", mg.max_kirchhoff_residual_A, " A")
