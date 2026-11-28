# Dyad Language Improvement Proposal (`DIP-2026`)

**Status:** Open Draft Specification (`v1.1`)
**Target:** Declarative Acausal Modeling Language (`Dyad` / `.dyad`) & Toolchain (`dyad compile`, `dyad document`, `dyad check`)
**Tracked Upstream:** [`DyadLang/DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55), [`#56`](https://github.com/DyadLang/DyadIssues/issues/56), [`#57`](https://github.com/DyadLang/DyadIssues/issues/57), [`#58`](https://github.com/DyadLang/DyadIssues/issues/58)

---

## Executive Summary

Declarative `.dyad` models combine acausal physical port conservation (`connect(a, b)`) with readable text syntax and SciML compilation. Studying real workflows across open `ModelingToolkit` 11, `Symbolics` 7, `ForwardDiff` 1.5, and embedded fixed-point codegen highlighted eight focused language and tooling improvements—each backed by a minimal runnable prototype inside this repository:

| DIP | Summary | Upstream Issue | Runnable Prototype |
|---|---|---|---|
| **`DIP-001`** | Preserve `structural` variability across `analysis` inheritance (`DyadTimeseries` `UnionAll` lowering) | [`DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55) | [`src/DyadParser.jl`](../src/DyadParser.jl), [`lesson_04.jl`](../curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| **`DIP-002`** | `dyad document`: avoid cyclic `p = p` parameter bindings, externalize `>32 KiB` SVGs, enforce `:example_block` | [`DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56) | [`lint_dyad`](../src/DyadParser.jl) (`DIP002` cyclic check) |
| **`DIP-003`** | Core smooth & balanced-ternary regime intrinsics (`reg_sign`, `reg_abs`, `trit_gate`) | [`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57) | [`ternary_driver.dyad`](../curriculum/03_hybrid_regimes_and_ternary_control/ternary_driver.dyad) |
| **`DIP-004`** | Static physical conservation & dual-port bilinear annotations (`@conserves`) | — | [`microgrid.dyad`](../showcases/03_gaia_village_microgrid/microgrid.dyad) |
| **`DIP-005`** | Declarative calibration stationarity & active-bound acceptance gates (`grad_norm_max`, `reject_active_bounds`) | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`calibrate_cooling_parameter`](../src/Showcases.jl), [`lesson_04.jl`](../curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| **`DIP-006`** | Explicit multi-rate clocked ↔ continuous `SampleHold` / `ZeroOrderHold` bridge contracts | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`simulate_clocked_zoh_bridge_mtk`](../src/Showcases.jl), [`lesson_05.jl`](../curriculum/05_sciml_ude_surrogates/lesson_05.jl) |
| **`DIP-007`** | Deterministic embedded C99 & `#![no_std]` fixed-point `Q16.16` Rust codegen targets | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`emit_rust_fixed_q16_kernel`](../src/DyadParser.jl), [`lesson_06.jl`](../curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl) |
| **`DIP-008`** | Optional `.dyad.layout.json` diagram sidecars & structured `dyad check --json` diagnostics | [`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57) | [`rc_thermal_chain.dyad.layout.json`](../curriculum/02_components_and_composition/rc_thermal_chain.dyad.layout.json), [`lint_dyad_json`](../src/DyadParser.jl) |

---

## DIP-001: Preserve `structural` Variability Across `analysis` Inheritance

*Tracked at [`DyadLang/DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55) (related context: `#53`).*

### Problem Observed
When a component or base `analysis` declares a `structural parameter` with a structured or `UnionAll` type (e.g., `structural parameter data::DyadData.DyadTimeseries`), inheritance lowering (`extends TransientAnalysis` / `extends CalibrationAnalysis`) can lose the `structural` variability flag and emit it into runtime symbolic `@parameters`, triggering a `SymbolicUtils.BasicSymbolicImpl{SymReal}(::Type{DyadTimeseries})` `MethodError` before instantiation.

### Proposal
1. Carry an explicit `is_structural::Bool` (or `Variability` enum) across inherited `analysis` blocks and never lower `structural` fields into symbolic `@parameters`.
2. Emit an explicit compile-time diagnostic (`E_NONNUMERIC_SYMBOLIC_PARAM`) if a non-`Real` / `UnionAll` parameter is referenced in runtime symbolic equations without `structural`.

---

## DIP-002: Hygienic `dyad document` Symbol Namespaces, External SVGs & Strict Doctests

*Tracked at [`DyadLang/DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56).*

### Problem Observed
Three recurring failure modes appear in generated documentation pipelines:
1. Generated behavior probes emit self-referential `p = p` (`T_inf = T_inf`) parameter bindings that trigger `ParameterBindingsGraph` cycle errors in `ModelingToolkit`.
2. Inlining rendered multi-domain component SVGs (often `>300–700 KiB`) into HTML trips Documenter's `200 KiB` `size_threshold` (`HTMLSizeThresholdError`).
3. Grouping `:example_block` under `warnonly` lets broken `@example` blocks pass CI silently.

### Proposal
1. Prefix generated probe bindings (e.g. `__default_T_inf`) or use literal defaults so caller namespaces never alias parameter symbols.
2. Externalize component SVGs into `assets/diagrams/<Component>.svg` via `<img>` links (at minimum when `>32 KiB`, or unconditionally).
3. Remove `:example_block` from `warnonly` by default (or provide `--strict`).

---

## DIP-003: Standard Smooth & Balanced-Ternary Regime Intrinsics

*Tracked at [`DyadLang/DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57).*

### Problem Observed
Dry friction, check valves, and deadband controllers written with raw `sign(ω)` or `abs(x)` suffer adaptive step-size chatter around zero crossings and zero/undefined derivatives under `ForwardDiff.Dual` calibration.

### Proposal
Standardize smooth differentiable intrinsics alongside an optional deadband selector:
- **`reg_sign(x, eps = 0.05) = x / sqrt(x^2 + eps^2)`** — algebraic $C^\infty$ regularized sign (free of `tanh` overflow on large tangent perturbations; `reg_sign(0, eps) == 0`).
- **`reg_abs(x, eps = 0.05) = sqrt(x^2 + eps^2) - eps`** — strictly convex $C^\infty$ regularized magnitude (`reg_abs(0, eps) == 0`).
- **`trit_gate(x, deadband = 0.8, steepness = 0.25)`** $\in (-1, +1)$ — smooth Kleene balanced-ternary selector making coast/standstill (`0`) a first-class explicit regime.
- Compiler lint `DIP003` warns when raw `sign`/`abs`/`ifelse` appears directly alongside `der(...)` in differential equations.

---

## DIP-004: Static Physical Conservation & Dual-Port Annotations (`@conserves`)

### Proposal
Allow optional effort/flow bilinear metadata directly inside `connector` declarations:
```dyad
connector ElectricalPin
  potential v::Voltage
  flow i::Current
  @conserves power = v * i
end
```
This lets static checkers verify consistent effort/flow units and closed-seam power balance before solving.

---

## DIP-005: Calibration Stationarity & Active-Bound Acceptance Gates

*Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58).*

### Problem Observed
Box-constrained optimizers hitting iteration caps or lower/upper bounds can still report convergence while residual gradients remain large.

### Proposal
Add declarative acceptance properties to calibration analyses:
```dyad
grad_norm_max = 1e-4
reject_active_bounds = true
heldout_rms_max = 0.2
```
Failing any gate marks artifacts diagnostic-only (`accepted = false`) instead of silently exporting invalid parameters. Prototype: `calibrate_cooling_parameter` in [`src/Showcases.jl`](../src/Showcases.jl) and [`lesson_04.jl`](../curriculum/04_analyses_autodiff_calibration/lesson_04.jl).

---

## DIP-006: Explicit Clocked ↔ Continuous ZOH Bridge Contracts

*Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) (related context: `#54`).*

### Proposal
Require explicit typed `SampleHold(dt, phase_offset)` / `ZeroOrderHold(dt)` boundaries when discrete clocked blocks drive continuous acausal plants, so solvers schedule exact discontinuities (`tstops`) without collapsing multistep order across zero-order-hold transitions. Prototype: `simulate_clocked_zoh_bridge_mtk` in [`src/Showcases.jl`](../src/Showcases.jl).

---

## DIP-007: Deterministic Embedded C99 & `#![no_std]` Fixed-Point Rust Codegen

*Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58).*

### Proposal
Support first-class flattened deployment targets alongside `ModelingToolkit`:
1. **`--target=c99`**: allocation-free MISRA/ISO-friendly C99 step kernels.
2. **`--target=rust-zero-float`**: deterministic `#![no_std]` signed **`Q16.16`** integer step functions (`#![deny(clippy::float_arithmetic)]`) for FPU-less microcontrollers and bit-exact edge loops.

Prototypes: `emit_rust_fixed_q16_kernel`, `simulate_q16_euler`, and `emit_brake_c_kernel` demonstrated in [`lesson_06.jl`](../curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl).

---

## DIP-008: Optional `.dyad.layout.json` Sidecars & `dyad check --json`

*Tracked at [`DyadLang/DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57).*

### Proposal
1. Store visual schematic coordinates (`placement`, edge splines, zoom) in an optional sibling `<Model>.dyad.layout.json` file so `.dyad` diffs stay focused purely on physics and topology (demonstrated in [`rc_thermal_chain.dyad.layout.json`](../curriculum/02_components_and_composition/rc_thermal_chain.dyad.layout.json)).
2. Provide `dyad check --json` emitting structured machine-readable diagnostics (prototyped by `lint_dyad_json`).
