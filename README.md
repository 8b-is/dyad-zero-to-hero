# Dyad Language — Zero to Hero (`DyadZeroToHero.jl`)

An open-source (MIT) starter curriculum, **6 runnable multi-domain acausal showcases**, an educational `.dyad` subset parser + static linter + hierarchical `ModelingToolkit` compiler + **zero-float `Q16.16` Rust / C99 step codegen** (`src/DyadParser.jl`), and the **`DIP-2026`** Dyad Language Improvement Proposal (`DIP-001`–`DIP-008`).

Built directly on open SciML packages (`ModelingToolkit.jl`, `OrdinaryDiffEq.jl`, `ForwardDiff.jl`, `Symbolics.jl`, `UnicodePlots.jl`) with zero proprietary dependencies.

---

## Quickstart

```bash
git clone https://github.com/peterlodri-sec/dyad-zero-to-hero.git
cd dyad-zero-to-hero

# Install MIT dependencies and run the full test suite (Aqua + Parser + Showcases + DIP checks)
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# Run Lesson 00 (Acausal Ports vs Causal Wiring)
julia --project=. curriculum/00_why_acausal/lesson_00.jl

# Run Lesson 04 (DIP-001 + ForwardDiff Calibration + DIP-005 Active-Bound Gate)
julia --project=. curriculum/04_analyses_autodiff_calibration/lesson_04.jl

# Run Showcase 04 (Hierarchical Spacecraft Bus + Reaction Wheel Seam)
julia --project=. showcases/04_spacecraft_reaction_wheel/run.jl
```

---

## Progressive Zero-to-Hero Curriculum (`curriculum/`)

Each module pairs declarative `.dyad` models with executable Julia scripts and terminal plots:

| # | Module | Concept Mastered | Files |
|---|---|---|---|
| **00** | **Why Acausal** | Effort/flow port seams (`HeatPort`) vs fragile signal-flow wiring | [`curriculum/00_why_acausal/`](curriculum/00_why_acausal/lesson_00.jl) |
| **01** | **Connectors & Ports** | Potential equalization (`T`, `v`, `omega`) & flow conservation (`sum = 0`) | [`curriculum/01_connectors_and_ports/`](curriculum/01_connectors_and_ports/lesson_01.jl) |
| **02** | **Components & Layout Sidecars** | Hierarchical composition, JSON lint diagnostics, & `.dyad.layout.json` (`DIP-008`) | [`curriculum/02_components_and_composition/`](curriculum/02_components_and_composition/lesson_02.jl) |
| **03** | **Smooth & Ternary Regimes** | Replacing discontinuous `sign(ω)` chatter with `reg_sign` & `trit_gate` (`DIP-003`) | [`curriculum/03_hybrid_regimes_and_ternary_control/`](curriculum/03_hybrid_regimes_and_ternary_control/lesson_03.jl) |
| **04** | **Calibration & Stationarity Gates** | `ForwardDiff` trajectories + `grad_norm_max` / bound checks (`DIP-001`, `DIP-005`) | [`curriculum/04_analyses_autodiff_calibration/`](curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| **05** | **Surrogates & Clocked ZOH Bridges** | Long-horizon surrogates + periodic `SampleHold` / ZOH bridges (`DIP-006`) | [`curriculum/05_sciml_ude_surrogates/`](curriculum/05_sciml_ude_surrogates/lesson_05.jl) |
| **06** | **Embedded C99 & Rust `Q16.16` Codegen** | Lowering `.dyad` ODEs to C99 & `#![no_std]` zero-float `Q16.16` Rust (`DIP-007`) | [`curriculum/06_sovereign_c99_and_rust_codegen/`](curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl) |

---

## 6 Multi-Domain Acausal Showcases (`showcases/`)

| # | Showcase | Domains Coupled | Key Highlights |
|---|---|---|---|
| **01** | [`01_solar_thermal_house`](showcases/01_solar_thermal_house/run.jl) | Air + Masonry `ThermalPort` | Hierarchical `house.dyad` + deadband `trit_gate` thermostat |
| **02** | [`02_ev_regenerative_brake_fade`](showcases/02_ev_regenerative_brake_fade/run.jl) | `SplinePort` + Disc/Pad `ThermalPort` | Smooth `reg_sign` friction fade + `ForwardDiff` sensitivity |
| **03** | [`03_gaia_village_microgrid`](showcases/03_gaia_village_microgrid/run.jl) | Solar `ElectricalPin` + Battery `ThermalPort` | `Rodas5P()` DAE index-1 solve + verified Kirchhoff KCL residual |
| **04** | [`04_spacecraft_reaction_wheel`](showcases/04_spacecraft_reaction_wheel/run.jl) | Bus + Reaction Wheel `MechShaftPort` | Hierarchical `reaction_wheel.dyad` + Newton-Euler torque seam conservation |
| **05** | [`05_mindful_cardiovagal_hrv`](showcases/05_mindful_cardiovagal_hrv/run.jl) | Cardiopulmonary RSA + Autonomic Tone | `0.1 Hz` coherent breathing vs aerobic load + `ForwardDiff` gradient |
| **06** | [`06_regenerative_greenhouse_humus`](showcases/06_regenerative_greenhouse_humus/run.jl) | Greenhouse Climate + Soil Carbon Balance | Coupled climate/organic-carbon stabilization ODEs |

---

## Dyad Language Improvement Proposal (`DIP-2026`)

Read [`proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md`](proposals/DYAD_LANGUAGE_IMPROVEMENT_PROPOSAL.md) and the corresponding open issues on `DyadLang/DyadIssues`:

- **`DIP-001`** ([`DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55)): Preserve `structural` parameter variability across `analysis` inheritance (`DyadTimeseries` `UnionAll` lowering fix).
- **`DIP-002`** ([`DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56)): Hygienic `dyad document` parameter bindings (avoid `T_inf = T_inf` cycles), externalized SVGs (`>32 KiB`), & strict `:example_block`.
- **`DIP-003`** ([`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57)): Core smooth & balanced-ternary regime intrinsics (`reg_sign`, `reg_abs`, `trit_gate`).
- **`DIP-004`**: Static physical conservation & dual-port dimensional checking (`@conserves`).
- **`DIP-005`** ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Declarative calibration stationarity & active-bound acceptance gates (`grad_norm_max`, `reject_active_bounds`).
- **`DIP-006`** ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Explicit clocked ↔ continuous `SampleHold` / `ZeroOrderHold` bridge contracts (related to `DyadIssues#54`).
- **`DIP-007`** ([`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58)): Deterministic embedded C99 & `#![no_std]` zero-float `Q16.16` Rust codegen targets.
- **`DIP-008`** ([`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57)): Optional `.dyad.layout.json` diagram sidecar separation + `dyad check --json`.
