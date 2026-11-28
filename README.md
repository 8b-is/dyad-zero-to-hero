# Dyad Language: Zero to Hero (`DyadZeroToHero.jl`)

<p align="center">
  <img src="assets/hero-banner.png" alt="From acausal connect(a, b) blocks through smooth no-chatter curves to ModelingToolkit, ForwardDiff, and fixed-point Q16.16 Rust" width="860">
</p>

<p align="center">
  <a href="https://github.com/peterlodri-sec/dyad-zero-to-hero/actions/workflows/ci.yml"><img src="https://github.com/peterlodri-sec/dyad-zero-to-hero/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://julialang.org"><img src="https://img.shields.io/badge/Julia-1.10+-389826?logo=julia&logoColor=white" alt="Julia 1.10+"></a>
  <a href="https://github.com/JuliaTesting/Aqua.jl"><img src="https://img.shields.io/badge/Aqua.jl-tested-44A8B3" alt="Aqua.jl"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="MIT License"></a>
  <a href="https://github.com/DyadLang/DyadCommunityRegistry/pull/1"><img src="https://img.shields.io/badge/DyadCommunityRegistry-PR%20%231-orange" alt="DyadCommunityRegistry PR #1"></a>
  <a href="https://github.com/peterlodri-sec/dyad-zero-to-hero/commits/main"><img src="https://img.shields.io/github/last-commit/peterlodri-sec/dyad-zero-to-hero" alt="Last Commit"></a>
  <a href="https://github.com/peterlodri-sec/dyad-zero-to-hero/stargazers"><img src="https://img.shields.io/github/stars/peterlodri-sec/dyad-zero-to-hero?style=social" alt="GitHub stars"></a>
</p>

MIT-licensed curriculum, seven multi-domain `ModelingToolkit` models, an open `.dyad` subset parser and compiler (`src/DyadParser.jl`), bipartite causal/acausal topology graph extractor with SVG/Mermaid/DOT exporters (`src/DyadGraph.jl`), data-engineering verification receipts (`src/DataVerification.jl`), zero-float simultaneous two-phase `Q16.16` Rust/C99 codegen with ties-to-even `q16_shr16_rne`, and eight upstream proposals (`DIP-001` to `DIP-008`) grounded in runnable code. Built on `ModelingToolkit.jl`, `OrdinaryDiffEq.jl`, `ForwardDiff.jl`, `Symbolics.jl`, and `UnicodePlots.jl`.

## Quickstart

```bash
git clone https://github.com/peterlodri-sec/dyad-zero-to-hero.git
cd dyad-zero-to-hero

# Install MIT dependencies and run Aqua QA + parser/compiler tests + all 6 domain models
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# Run Lesson 00 (Two-component HeatPort assembly compiled from .dyad)
julia --project=. curriculum/00_why_acausal/lesson_00.jl

# Run Lesson 04 (DIP-001 lint check + ForwardDiff calibration gate)
julia --project=. curriculum/04_analyses_autodiff_calibration/lesson_04.jl

# Run Showcase 04 (Hierarchical spacecraft bus + reaction wheel angular momentum seam)
julia --project=. showcases/04_spacecraft_reaction_wheel/run.jl
```

## Curriculum (`curriculum/`)

Each directory pairs a `.dyad` file with an executable `.jl` script.

| # | Module | What It Demonstrates | Files |
|---|---|---|---|
| `00` | Why Acausal | `HeatPort` energy conservation between `LumpedMass` and `AmbientSink` via `connect(...)` | [`curriculum/00_why_acausal/`](curriculum/00_why_acausal/lesson_00.jl) |
| `01` | Connectors and Ports | Effort equalization (`T`, `v`, `omega`) and zero-sum flow laws | [`curriculum/01_connectors_and_ports/`](curriculum/01_connectors_and_ports/lesson_01.jl) |
| `02` | Components and Layout Sidecars | Hierarchical two-node RC chain, `lint_dyad_json`, and `.dyad.layout.json` (`DIP-008`) | [`curriculum/02_components_and_composition/`](curriculum/02_components_and_composition/lesson_02.jl) |
| `03` | Smooth and Ternary Regimes | Replacing `sign(w)` chatter with algebraic `reg_sign` and deadband `trit_gate` (`DIP-003`) | [`curriculum/03_hybrid_regimes_and_ternary_control/`](curriculum/03_hybrid_regimes_and_ternary_control/lesson_03.jl) |
| `04` | Calibration and Acceptance Gates | `ForwardDiff` trajectories and `grad_norm_max` / active-bound checks (`DIP-001`, `DIP-005`) | [`curriculum/04_analyses_autodiff_calibration/`](curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| `05` | Surrogates and ZOH Bridges | Organic humus ODEs plus periodic `DiscreteCallback` ZOH sample control (`DIP-006`) | [`curriculum/05_sciml_ude_surrogates/`](curriculum/05_sciml_ude_surrogates/lesson_05.jl) |
| `06` | Embedded C99 and `Q16.16` Rust | Lowering `.dyad` equations to C99 and `#![no_std]` fixed-point `i64`/`i128` Rust (`DIP-007`) | [`curriculum/06_sovereign_c99_and_rust_codegen/`](curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl) |

## Multi-Domain Models (`showcases/`)

| # | Showcase | Coupled Domains | What Gets Verified |
|---|---|---|---|
| `01` | [`01_solar_thermal_house`](showcases/01_solar_thermal_house/run.jl) | Air + Masonry `ThermalPort` | Hierarchical `house.dyad` with `trit_gate` deadband heating |
| `02` | [`02_ev_regenerative_brake_fade`](showcases/02_ev_regenerative_brake_fade/run.jl) | `SplinePort` + Disc/Pad `ThermalPort` | Smooth `reg_sign` fade and `ForwardDiff` thermal gradient |
| `03` | [`03_gaia_village_microgrid`](showcases/03_gaia_village_microgrid/run.jl) | `ElectricalPin` + Battery `ThermalPort` | `Rodas5P()` DAE index-1 solve with `2.77e-8 A` max KCL residual |
| `04` | [`04_spacecraft_reaction_wheel`](showcases/04_spacecraft_reaction_wheel/run.jl) | Satellite Bus + Wheel `MechShaftPort` | Torque transferred across shaft seam (`bus.sh.tau + wheel.sh.tau < 1e-10`) |
| `05` | [`05_mindful_cardiovagal_hrv`](showcases/05_mindful_cardiovagal_hrv/run.jl) | Cardiopulmonary RSA + Autonomic Balance | `0.1 Hz` coherent breathing vs load and `ForwardDiff` sensitivity |
| `06` | [`06_regenerative_greenhouse_humus`](showcases/06_regenerative_greenhouse_humus/run.jl) | Greenhouse Climate + Soil Carbon ODEs | Coupled microclimate and MAOM organic carbon stabilization |
| `07` | [`07_sota_constellation_verification`](showcases/07_sota_constellation_verification/run.jl) | `aristotele`, `omnispherepop`, `llm-belie-fs`, `kolibry`, `AyeFire` 2-state `Q16.16` | Cross-repo `.dyad` models, `DyadGraph` SVGs (`kappa`, Tarjan SCCs), SVG CSS ETL, and `0`-ULP RNE Rust parity |

### Constellation & Graph Engine (`v0.2.2`)

Verified across `FLUG-OS v2.3.0` (`8b-is/FLUG-OS`, 48 kHz clean ES8311 voice + 802.11 NetWatch + NetStress on `ADA:MEDUSA`), `wigle-triad v3.3.0` (`wiglewww` `--probe-live`), `Aristotele v0.8.1` (`g8t.is` verified zero-float capsules), `Kolibry v0.2.2`, `MLX-QUANT v3.0.0-alpha.3`, `omnispherepop v1.7.0`, and `llm-belie-fs v0.2.3`.

<p align="center">
  <img src="assets/constellation_graph.svg" alt="8b-is and peterlodri-sec SOTA Constellation Graph generated by DyadGraph.jl" width="860">
</p>

## Measured Solve Performance

Measured on Apple M-series arm64 (`Julia 1.13.4`, `ModelingToolkit 11.47`) using cached compiled `System` graphs (`_cached_system`), single-pass `ForwardDiff` Gauss-Newton calibration (`calibrate_cooling_parameter`), and `O(log N)` sorted tick lookup (`simulate_clocked_zoh_bridge_mtk`):

| Benchmark | Cold First Call (ms) | Warm Call (ms) |
|---|---|---|
| `SolarThermalHouse` | `4376.9` | `4.81` |
| `VehicleFrictionBrake` | `1547.2` | `10.02` |
| `VillageSolarMicrogrid` (`Rodas5P` DAE) | `5358.5` | `5.73` |
| `SpacecraftReactionWheel` | `865.5` | `4.58` |
| `CardioVagalBreathSystem` | `756.6` | `4.15` |
| `GreenhouseAquaponics` | `867.6` | `4.04` |
| `CalibrationGate` (Gauss-Newton) | `6588.5` | `17.73` |
| `ClockedZOHBridge` | `3496.5` | `3.85` |
| `simulate_q16_euler` (40 steps, `i64`/`i128`) | | `0.016` (`15.75 us`) |

## Upstream Proposals (`DIP-2026`)

Full technical notes live in [`proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md`](proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md) and the open issues below:

- `DIP-001` ([`DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55)): Keep `structural` variability on parameters inherited into `analysis` blocks (`DyadTimeseries` `UnionAll` lowering fix).
- `DIP-002` ([`DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56)): Avoid self-referential `T_inf = T_inf` bindings in `dyad document`, externalize SVGs above `32 KiB`, and fail builds on broken `:example_block` snippets.
- `DIP-003` ([`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57)): Standard smooth and balanced-ternary intrinsics (`reg_sign`, `reg_abs`, `trit_gate`).
- `DIP-004`: Optional `@conserves power = v * i` annotations on `connector` blocks.
- `DIP-005` ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Calibration `grad_norm_max` and active-bound acceptance gates.
- `DIP-006` ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Explicit `SampleHold(dt)` and `ZeroOrderHold(dt)` clocked-continuous bridge contracts (related to `DyadIssues#54`).
- `DIP-007` ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Flattened embedded C99 and `#![no_std]` fixed-point `Q16.16` Rust codegen targets.
- `DIP-008` ([`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57)): Optional `.dyad.layout.json` diagram sidecars and `dyad check --json` diagnostics.
