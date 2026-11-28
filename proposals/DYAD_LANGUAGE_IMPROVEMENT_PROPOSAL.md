# Dyad Language Improvement Proposal (`DIP-2026`)

**Status:** Draft Specification (`v1.0`)
**Target:** Declarative Acausal Modeling Language (`Dyad` / `.dyad`) & Toolchain (`dyad compile`, `dyad document`, `dyad check`)
**Empirical Basis:** Hands-on audit across all 14 `DyadDemos` 3.5 suites (`3,412` assertions, `74` concrete analyses), open `ModelingToolkit` 11 / `Symbolics` 7 / `ForwardDiff` 1.5 lowering, and zero-float sovereign codegen targets (`#![deny(clippy::float_arithmetic)]` Rust & ARM64 NEON).

---

## Executive Summary

Declarative `.dyad` models combine Noether/Kirchhoff acausal port conservation (`connect(a, b)`) with human- and AI-readable text syntax and automatic SciML compilation. However, empirical testing of Dyad `3.5.x` across automotive, thermal, aerospace, and neural-UDE projects reveals eight concrete ergonomics, soundness, and codegen gaps:

1. **`DIP-001` — `structural` Variability Preservation Across Analysis Inheritance (`#1958`)**
2. **`DIP-002` — Hygienic Docs Namespacing, External SVG Assets & Strict Doctest Gates**
3. **`DIP-003` — Core Smooth & Balanced-Ternary Regime Intrinsics (`reg_sign`, `reg_abs`, `trit_gate`)**
4. **`DIP-004` — Static Conservation & Dual-Port Dimensional Checking (`@conserves`)**
5. **`DIP-005` — First-Class Calibration & UDE Stationarity / Acceptance Gates**
6. **`DIP-006` — Open Lowering & Sovereign Codegen (`--target=mtk-open`, `c99-iso26262`, `rust-zero-float`)**
7. **`DIP-007` — Explicit Multi-Rate Clocked ↔ Continuous Bridge Contracts**
8. **`DIP-008` — Agent-Ergonomic `.dyad.layout.json` Separation & Structured JSON Diagnostics**

An open prototype implementing `DIP-001`, `DIP-002`, `DIP-003`, `DIP-005`, `DIP-006`, and `DIP-008` checks is included directly in [`src/DyadParser.jl`](../src/DyadParser.jl) (`parse_dyad`, `lint_dyad`, `compile_dyad_to_mtk`, `emit_rust_fixed_q16_kernel`).

---

## DIP-001: Preserve `structural` Variability Across `analysis` Inheritance IR

### Problem Observed
In `DyadDemos/QuarterTruckSciML` and `DyadDemos/DrivelineSciML`, `calibration.dyad` inherits `structural parameter data::DyadData.DyadTimeseries` from `CalibrationAnalysis`. During compiler IR lowering, variability metadata is dropped (`member.final` overrides `structural`), emitting:

```julia
append!(__params, @parameters (data::DyadData.DyadTimeseries))
```

Because `DyadTimeseries` is a parametric / `UnionAll` Julia struct rather than a symbolic scalar type, instantiating `__System` throws `MethodError: Cannot convert an object of type Type{DyadTimeseries} to an object of type DataType` before calibration even starts, forcing fragile post-codegen fix scripts (`fix_analysis_codegen.jl`).

### Proposal
1. Propagate a strict `variability::Variability` (`:structural`, `:parameter`, `:variable`, `:constant`) bit on every AST & IR node through inheritance resolution (`extends`).
2. Emit `structural` fields strictly as plain typed struct fields on the generated Analysis container — **never** inside `@parameters` or symbolic `initial_conditions`.
3. Add a compile-time typecheck rejecting `structural parameter` declarations if the lowered target still references them inside differential/algebraic symbolic equations.

---

## DIP-002: Hygienic `dyad document` Symbol Namespaces, External SVGs & Strict Doctests

### Problem Observed
Auditing `dyad document` across 14 packages surfaced three systematic documentation failures:
- **Self-referential parameter cycles (12+ components across `FIRFilterComponents`, `HybridTransmission`, `PassiveSuspension`, `SatelliteGNC`, `MakieWebinar`)**: Generated examples write `@variables T_inf ...; Hello(T_inf=T_inf, ...)`, creating cyclic `ParameterBindingsGraph` errors when constructors call `__dyad_seed_parameter!`.
- **Inline SVG bloat**: `dyad document FrictionBrakeDemo` inlines the `731.7 KiB` `brake_caliper.svg` directly into Markdown, tripping `Documenter.HTML()`'s `200 KiB` threshold (`HTMLSizeThresholdError`).
- **Silent broken examples**: `:example_block` is grouped into `warnonly`, allowing CI to exit `0` even when generated documentation blocks throw exceptions.

### Proposal
1. Prefix symbolic probing variables in generated docs (`@variables __sym_T_inf` or numeric defaults `Hello()`) so caller namespaces never alias parameter symbols.
2. Emit `<img src="assets/...">` relative references automatically whenever an SVG asset exceeds `32 KiB`, keeping every generated page under `Documenter`'s `200 KiB` default without waiving the limit.
3. Make `:example_block` failures fatal by default in `dyad document --check`.

---

## DIP-003: Standardize Smooth & Balanced-Ternary Regime Intrinsics

### Problem Observed
Real models (e.g., `FrictionBrake.dyad`, `Driver.dyad`, thermostats, thruster deadbands) frequently reach for discontinuous `sign(ω)`, `abs(ω)`, and `ifelse(e > 0, e, 0)`:
- Zero-crossing at `ω = 0` triggers stiffness/event chatter and breaks `ForwardDiff` dual derivatives.
- Yet ad-hoc hand-rolled `tanh(...)` workarounds scatter magic constants across components and obscure controller intent.

### Proposal
Provide first-class built-in `.dyad` intrinsics with clean analytic `ForwardDiff` & `Symbolics` derivatives:
- `reg_sign(x, eps = 0.05) = tanh(x / eps)`
- `reg_abs(x, eps = 0.05) = x * tanh(x / eps)`
- `trit_gate(x, deadband = 0.8, steepness = 0.25) = 0.5 * (tanh((x - deadband)/steepness) + tanh((x + deadband)/steepness))` (smooth Kleene balanced-ternary `{-1, 0, +1}` regime selector matching `Driver` / bang-coast-bang controllers).
- Compiler diagnostic `DIP003` emits a warning whenever raw `sign`/`abs`/`ifelse` appears directly inside `relations` alongside `der(...)`.

---

## DIP-004: Static Physical Conservation & Dual-Port Dimensional Checking (`@conserves`)

### Problem Observed
Acausal connectors derive their power from Emmy Noether's seam law (`potential` equalized across nodes, `flow` summing to zero). Today, connector authors must remember by convention that conjugate pairs (`v` & `i`, `omega` & `tau`, `T` & `Q_flow`) represent consistent effort/flow duals, and power-sign conventions (`+` into component vs `+` out) vary silently across third-party libraries.

### Proposal
Introduce optional conjugate metadata on `connector` blocks:
```dyad
connector ElectricalPin
  potential v::Voltage
  flow i::Current
  @conserves power = v * i
end
```
Enable static graph checks verifying:
1. Dimensional compatibility of every `@conserves` bilinear product across connected ports.
2. Zero net boundary source/sink imbalance on closed autonomous subsystems (modulo declared thermal/electrical losses).

---

## DIP-005: First-Class Calibration & UDE Stationarity Acceptance Gates

### Problem Observed
Across `QuarterTruckSciML`, `DrivelineSciML`, and `MotorTemperatureSciML`, optimizers hitting `MaxIters` or function-value stops (`ftol`) or active parameter bounds (`gamma` pinned on lower bound with `11.27%` bias) occasionally returned nominal "success" statuses without physical convergence, risking invalid weight exports.

### Proposal
Extend `CalibrationAnalysis` and UDE training specs with mandatory declarative acceptance gates:
```dyad
acceptance {
  require_retcode = ["Success", "SOLVE_SUCCEEDED"]
  grad_norm_max = 1e-8
  reject_active_bounds = true
  heldout_rms_max = 0.2
}
```
Failing any acceptance gate marks artifacts `diagnostic_only` and refuses weight export by default (`export_weights = false` unless `--allow-unconverged`).

---

## DIP-006: Open Lowering & Sovereign Codegen (`--target=rust-zero-float`, `mtk-open`, `c99`)

### Problem Observed
Many industrial and edge systems (bare-metal ARM64 microcontrollers, Android NDK engines compiled with `#![deny(clippy::float_arithmetic)]`, deterministic flight/vehicle loops) cannot embed a Julia runtime or IEEE-754 floating-point drift, while academic teams need pure MIT `ModelingToolkit` lowering without closed-registry dependencies.

### Proposal
Standardize three first-class lowering targets in `dyad compile`:
1. `--target=mtk-open`: pure open-source `ModelingToolkit.System` Julia code with zero proprietary runtime shims.
2. `--target=c99-iso26262`: self-contained allocation-free MISRA/ISO-friendly C99 step function (`Symbolics.CTarget` hardened).
3. `--target=rust-zero-float`: deterministic fixed-point (`Q16.16` `i64`/`i128` and exact `RationalPQ`) Rust module passing `#![deny(clippy::float_arithmetic)]` out of the box (demonstrated in `emit_rust_fixed_q16_kernel`).

---

## DIP-007: Explicit Multi-Rate Clocked ↔ Continuous Bridge Contracts

### Problem Observed
In `FIRFilterComponents`, clocked discrete filters and continuous `Sine`/`Integrator` blocks meet through `PeriodicClock` and `Sampler`, yet phase offsets, zero-order-hold persistence vs impulse sampling, and `ForwardDiff` interaction across clock boundaries remain implicit in lowered callback hooks.

### Proposal
Make discrete-continuous domain crossings explicit via typed bridge components (`SampleHold(dt, phase_offset)` and `ZeroOrderHold(dt)`) carrying static rate annotations, enabling exact piecewise-smooth sensitivity analysis and deterministic FPGA/bare-metal timer codegen.

---

## DIP-008: `.dyad.layout.json` Separation & Structured JSON Compiler Diagnostics

### Problem Observed
In real `.dyad` files (`FrictionBrake.dyad`, `Driver.dyad`, `firfilter.dyad`), `50%–80%` of lines consist of inline `metadata { "_links": { "id9": { "edges": [{"x": 561, "y": 500}] } } }` GUI coordinates and `^{...}` hashes interleaved with physics equations. For LLM coding agents and human code reviewers alike, moving one block on a canvas generates hundreds of lines of noisy git diffs.

### Proposal
1. Automatically store pure visual geometry (`icon` placement, splines, canvas zoom) in sibling `<Component>.dyad.layout.json` files while keeping `.dyad` 100% pure behavioral physics + docstrings!
2. Provide `dyad check --json` emitting structured machine-readable diagnostics (`code`, `severity`, `file`, `line`, `subject`, `fix_hint`) so autonomous agents can repair equations deterministically in a single edit pass.
