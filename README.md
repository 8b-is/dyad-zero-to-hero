# Dyad Language — Zero to Hero (`DyadZeroToHero.jl`)

An open-source MIT curriculum, **6 runnable acausal multi-domain showcase projects**, an open `.dyad` subset parser + static conservation/chatter linter + `ModelingToolkit` compiler + **zero-float Rust / C99 codegen**, and the **DIP-2026** Dyad Language Improvement Proposal (`DIP-001`–`DIP-008`).

Built directly alongside open SciML (`ModelingToolkit.jl`, `OrdinaryDiffEq.jl`, `ForwardDiff.jl`, `Symbolics.jl`) with zero proprietary credentials or closed-registry pins, and paired as the open-source companion (`Unit B`) to the zero-float Rust + ARM64 ASM `dyad-mapping` engine (`Unit A`).

---

## Quickstart

```bash
git clone https://github.com/peterlodri-sec/dyad-zero-to-hero.git
cd dyad-zero-to-hero

# Install open-source MIT dependencies and run full test suite (Aqua + Parser + Showcases)
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# Run Lesson 0 (Acausal Ports vs Causal Wiring)
julia --project=. curriculum/00_why_acausal/lesson_00.jl

# Run Showcase #5 (Cardiovagal 0.1 Hz Yoga / Meditation Breath & Sport HRV)
julia --project=. showcases/05_mindful_cardiovagal_hrv/run.jl
```

---

## Progressive Zero-to-Hero Curriculum (`curriculum/`)

Each lesson pairs clean declarative `.dyad` models with executable Julia code, `UnicodePlots` terminal visualization, and explicit design takeaways:

| # | Module | Concept Mastered | Files |
|---|---|---|---|
| **00** | **Why Acausal** | Bidirectional Noether/Kirchhoff `connect(...)` vs brittle directional wiring | [`curriculum/00_why_acausal/`](curriculum/00_why_acausal/lesson_00.jl) |
| **01** | **Connectors & Ports** | Potential equalization (`T`, `v`, `omega`) & flow sum conservation (`Q_flow`, `i`, `tau`) | [`curriculum/01_connectors_and_ports/`](curriculum/01_connectors_and_ports/lesson_01.jl) |
| **02** | **Components & Composition** | `parameter`, `structural`, `initial`, `der(x)`, hierarchical assemblies | [`curriculum/02_components_and_composition/`](curriculum/02_components_and_composition/lesson_02.jl) |
| **03** | **Hybrid Regimes & Ternary Control** | Eliminating `sign(ω)` standstill chatter via `reg_sign` & balanced-ternary `trit_gate` (`{-1, 0, +1}`) | [`curriculum/03_hybrid_regimes_and_ternary_control/`](curriculum/03_hybrid_regimes_and_ternary_control/lesson_03.jl) |
| **04** | **Analyses & `ForwardDiff` Calibration** | Differentiating ODE trajectories end-to-end through `Rodas5P` / `Tsit5` | [`curriculum/04_analyses_autodiff_calibration/`](curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| **05** | **SciML UDE Surrogates** | Physics-informed neural/parametric closure with conservation ports & stationarity gates | [`curriculum/05_sciml_ude_surrogates/`](curriculum/05_sciml_ude_surrogates/lesson_05.jl) |
| **06** | **Sovereign C99 & Zero-Float Rust Codegen** | Compiling `.dyad` dynamics into C99 & `#![deny(clippy::float_arithmetic)]` Q16.16 Rust | [`curriculum/06_sovereign_c99_and_rust_codegen/`](curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl) |

---

## 6 Complete Multi-Domain Showcase Projects (`showcases/`)

| # | Showcase | Physical Domains Coupled | Key Capabilities |
|---|---|---|---|
| **01** | [`01_solar_thermal_house`](showcases/01_solar_thermal_house/run.jl) | Air + Masonry `ThermalPort` | Passive solar glazing + `trit_gate` deadband thermostat |
| **02** | [`02_ev_regenerative_brake_fade`](showcases/02_ev_regenerative_brake_fade/run.jl) | Vehicle `SplinePort` + Disc/Pad `ThermalPort` | Smooth `reg_sign` friction fade + exact `ForwardDiff` gradient |
| **03** | [`03_gaia_village_microgrid`](showcases/03_gaia_village_microgrid/run.jl) | Solar `ElectricalPin` + Battery Joule `ThermalPort` | Exact Kirchhoff `i_solar + i_batt + i_load == 0` verified |
| **04** | [`04_spacecraft_reaction_wheel`](showcases/04_spacecraft_reaction_wheel/run.jl) | Satellite + BLDC Wheel `MechShaftPort` | Precision slew + ternary thruster momentum desaturation |
| **05** | [`05_mindful_cardiovagal_hrv`](showcases/05_mindful_cardiovagal_hrv/run.jl) | Cardiopulmonary RSA + Vagal/Sympathetic Balance | Models `0.1 Hz` yoga/meditation coherence vs sport recovery + `ForwardDiff` sensitivity |
| **06** | [`06_regenerative_greenhouse_humus`](showcases/06_regenerative_greenhouse_humus/run.jl) | Greenhouse Climate + `Project ULTRA` Soil MAOM | Biochar + living-root `R_recalcitrance` thermodynamic lock |

---

## Dyad Language Improvement Proposal (`DIP-2026`)

Read the full specification in [`proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md`](proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md), grounded in empirical testing across 14 Dyad 3.5 demo suites (`74` analyses):

- **`DIP-001`**: Preserve `structural` variability through analysis inheritance IR (`DyadTimeseries` UnionAll fix).
- **`DIP-002`**: Hygienic behavior documentation symbol namespaces, externalized SVG icons (`<200 KiB`), & strict doctests.
- **`DIP-003`**: Core smooth & balanced-ternary regime intrinsics (`reg_sign`, `reg_abs`, `trit_gate`).
- **`DIP-004`**: Static physical conservation & dual-port dimensional checking (`@conserves`).
- **`DIP-005`**: First-class calibration acceptance & stationarity gates (`grad_norm_max`, `heldout_rms_max`, active-bound policy).
- **`DIP-006`**: Open lowering & deterministic sovereign codegen (`--target=mtk-open`, `--target=c99-iso26262`, `--target=rust-zero-float`).
- **`DIP-007`**: Explicit clocked ↔ continuous ZOH / sample-hold bridge contracts.
- **`DIP-008`**: Agent-ergonomic `.dyad.layout.json` diagram sidecar separation + `dyad check --json`.
