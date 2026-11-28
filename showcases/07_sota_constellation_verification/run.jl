using DyadZeroToHero

println("=== Showcase 07: SOTA Constellation Modelling, Graphs & Data Verification ===")

ar = verify_aristotele_sota()
println(export_receipt_markdown(ar.receipt))

osp = verify_omnispherepop_sota()
println(export_receipt_markdown(osp.receipt))

maps_dir = "/Users/peterlodri/workspace/llm-belie-fs/maps"
lb = verify_llm_beliefs_sota(; maps_dir=(isdir(maps_dir) ? maps_dir : nothing))
println(export_receipt_markdown(lb.receipt))

kc = verify_kolibry_constellation_sota()
println(export_receipt_markdown(kc.receipt))

af = verify_ayefire_governor_q16()
println(export_receipt_markdown(af.receipt))
write(joinpath(@__DIR__, "ayefire_governor_q16.rs"), af.rust_code)

assets_dir = joinpath(@__DIR__, "..", "..", "assets")
mkpath(assets_dir)
write(
    joinpath(assets_dir, "constellation_graph.svg"),
    export_dyad_svg(
        kc.graph;
        title="8b-is & peterlodri-sec SOTA Constellation Graph",
        subtitle="Verified 2026-11-28 recent movers & shared ternary/Dyad interfaces",
    ),
)
println("Wrote ", joinpath(assets_dir, "constellation_graph.svg"))
