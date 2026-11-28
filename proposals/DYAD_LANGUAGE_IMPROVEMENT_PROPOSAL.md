# Dyad Language Improvement Proposal (`DIP-2026`)

**Status:** Draft Specification (`v1.2`)
**Target:** `.dyad` language specification and CLI (`dyad compile`, `dyad document`, `dyad check`)
**Issues:** [`DyadLang/DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55), [`#56`](https://github.com/DyadLang/DyadIssues/issues/56), [`#57`](https://github.com/DyadLang/DyadIssues/issues/57), [`#58`](https://github.com/DyadLang/DyadIssues/issues/58)

Declarative `.dyad` models pair equation-based physics with `connect(a, b)` conservation rules and SciML compilation. Testing `.dyad` workflows against open `ModelingToolkit` 11, `Symbolics` 7, `ForwardDiff` 1.5, and fixed-point codegen exposed eight specific language and toolchain gaps. Each item below links directly to an upstream issue and a runnable prototype in this repository.

| DIP | Proposal | Upstream Issue | Prototype in This Repo |
|---|---|---|---|
| `DIP-001` | Preserve `structural` variability across `analysis` inheritance (`DyadTimeseries` lowering) | [`DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55) | [`src/DyadParser.jl`](../src/DyadParser.jl), [`lesson_04.jl`](../curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| `DIP-002` | Fix cyclic `p = p` doc probes, externalize SVGs above `32 KiB`, fail on broken `@example` blocks | [`DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56) | [`lint_dyad`](../src/DyadParser.jl) (`DIP002` check) |
| `DIP-003` | Standardize smooth and ternary intrinsics (`reg_sign`, `reg_abs`, `trit_gate`) | [`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57) | [`ternary_driver.dyad`](../curriculum/03_hybrid_regimes_and_ternary_control/ternary_driver.dyad) |
| `DIP-004` | Optional `@conserves` bilinear invariants on `connector` declarations | Local check | [`microgrid.dyad`](../showcases/03_gaia_village_microgrid/microgrid.dyad) |
| `DIP-005` | Declarative `grad_norm_max` and active-bound rejection gates for calibration analyses | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`calibrate_cooling_parameter`](../src/Showcases.jl), [`lesson_04.jl`](../curriculum/04_analyses_autodiff_calibration/lesson_04.jl) |
| `DIP-006` | Explicit `SampleHold(dt)` / `ZeroOrderHold(dt)` contracts between clocked and continuous subsystems | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`simulate_clocked_zoh_bridge_mtk`](../src/Showcases.jl), [`lesson_05.jl`](../curriculum/05_sciml_ude_surrogates/lesson_05.jl) |
| `DIP-007` | Deterministic C99 and `#![no_std]` fixed-point `Q16.16` Rust targets | [`DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) | [`emit_rust_fixed_q16_kernel`](../src/DyadParser.jl), [`lesson_06.jl`](../curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl) |
| `DIP-008` | Optional `.dyad.layout.json` diagram sidecars and `dyad check --json` diagnostics | [`DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57) | [`rc_thermal_chain.dyad.layout.json`](../curriculum/02_components_and_composition/rc_thermal_chain.dyad.layout.json), [`lint_dyad_json`](../src/DyadParser.jl) |

## DIP-001: Preserve `structural` Variability Across `analysis` Inheritance

Tracked at [`DyadLang/DyadIssues#55`](https://github.com/DyadLang/DyadIssues/issues/55) (related context: `#53`).

When a component or base `analysis` declares a `structural parameter` with a structured or `UnionAll` type such as `DyadData.DyadTimeseries`, lowering an inherited `analysis` (`extends TransientAnalysis` or `extends CalibrationAnalysis`) can drop the `structural` variability flag and emit the field into runtime `@parameters`. Instantiating the system then calls `BasicSymbolicImpl{SymReal}(::Type{DyadTimeseries})` and fails with a `MethodError`.

Proposed fix:
1. Keep an explicit `is_structural::Bool` flag on every inherited AST and IR parameter node.
2. Emit `structural` fields strictly as Julia struct fields on the analysis container, never inside symbolic `@parameters`.
3. Emit a compile-time error (`E_NONNUMERIC_SYMBOLIC_PARAM`) naming the parameter and declaring type if a non-`Real` or `UnionAll` parameter reaches runtime symbolic equations without `structural`.

## DIP-002: `dyad document` Parameter Bindings, External SVGs, and `:example_block`

Tracked at [`DyadLang/DyadIssues#56`](https://github.com/DyadLang/DyadIssues/issues/56).

Three concrete failures occur in generated doc pipelines:
1. Generated behavior snippets bind defaults via self-referential `p = p` (such as `T_inf = T_inf`), triggering `ParameterBindingsGraph` cycle errors in `ModelingToolkit`.
2. Inlining rendered component SVGs (often `300 KiB` to `700 KiB` on multi-domain blocks) inside Markdown trips Documenter's `200 KiB` HTML threshold (`HTMLSizeThresholdError`).
3. Putting `:example_block` inside `warnonly` lets broken `@example` snippets pass CI.

Proposed fix:
1. Emit numeric literals or gensymmed probe bindings (`__default_T_inf`) in generated doc snippets.
2. Write rendered component SVGs to `assets/diagrams/<Component>.svg` and embed `<img src="...">` whenever size exceeds `32 KiB`.
3. Remove `:example_block` from `warnonly` (or gate CI builds under `--strict`).

## DIP-003: Standard Smooth and Ternary Regime Intrinsics

Tracked at [`DyadLang/DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57).

Dry friction, check valves, and thruster deadbands written with raw `sign(w)` or `abs(x)` trigger zero-crossing step rejection near standstill (`w = 0`) and return zero or undefined derivatives under `ForwardDiff.Dual` calibration.

Proposed intrinsics:
- `reg_sign(x, eps = 0.05) = x / sqrt(x^2 + eps^2)`: smooth algebraic sign with `reg_sign(0, eps) == 0` and no `tanh` saturation under large dual steps.
- `reg_abs(x, eps = 0.05) = sqrt(x^2 + eps^2) - eps`: smooth convex magnitude with `reg_abs(0, eps) == 0`.
- `trit_gate(x, deadband = 0.8, steepness = 0.25) = 0.5 * (tanh((x - deadband) / steepness) + tanh((x + deadband) / steepness))`: maps input into `(-1, +1)` with a flat `0` coasting band.
- Lint warning `DIP003` flags raw `sign`, `abs`, and `ifelse` when used inside equations alongside `der(...)`.

## DIP-004: Conservation Metadata on Connectors (`@conserves`)

Allow optional bilinear effort-flow metadata inside `connector` blocks:

```dyad
connector ElectricalPin
  potential v::Voltage
  flow i::Current
  @conserves power = v * i
end
```

Static passes can verify dimensional consistency of `potential * flow` across every `connect(...)` set before numerical flattening.

## DIP-005: Calibration Stationarity and Active-Bound Gates

Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58).

Box-constrained optimizers hitting iteration caps or lower/upper bounds often report termination while gradient norms remain non-zero. Adding declarative checks to calibration blocks blocks silent acceptance:

```dyad
grad_norm_max = 1e-4
reject_active_bounds = true
heldout_rms_max = 0.2
```

If any check fails, mark outputs `accepted = false` instead of exporting fitted parameters. The runnable prototype `calibrate_cooling_parameter` in [`src/Showcases.jl`](../src/Showcases.jl) shows both interior Gauss-Newton convergence (`k_hat = 0.75`) and bound rejection (`bounds = (0.1, 0.4)`).

## DIP-006: Explicit Clocked and Continuous ZOH Bridges

Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58) (related context: `#54`).

Implicitly mixing clocked discrete controllers with continuous ODE/DAE plants can force adaptive multistep solvers down to order 1 across undocumented step jumps. Explicit `SampleHold(dt, phase)` and `ZeroOrderHold(dt)` boundary components declare exact clock ticks so solvers can schedule `tstops` directly. Prototype: `simulate_clocked_zoh_bridge_mtk` in [`src/Showcases.jl`](../src/Showcases.jl).

## DIP-007: Deterministic C99 and Fixed-Point `Q16.16` Rust Codegen

Tracked at [`DyadLang/DyadIssues#58`](https://github.com/DyadLang/DyadIssues/issues/58).

Add flattened embedded targets alongside standard `ModelingToolkit` lowering:
1. `--target=c99`: allocation-free C99 step functions (`Symbolics.CTarget` hardened).
2. `--target=rust-zero-float`: `#![no_std]` signed `Q16.16` (`i64`/`i128`) Rust step kernels compatible with `#![deny(clippy::float_arithmetic)]` for FPU-less microcontrollers.

Prototypes `emit_rust_fixed_q16_kernel`, `simulate_q16_euler`, and `emit_brake_c_kernel` are verified in [`lesson_06.jl`](../curriculum/06_sovereign_c99_and_rust_codegen/lesson_06.jl).

## DIP-008: Optional `.dyad.layout.json` Sidecars and JSON Lint Output

Tracked at [`DyadLang/DyadIssues#57`](https://github.com/DyadLang/DyadIssues/issues/57).

1. Move optional schematic placement (`x`, `y`, spline routes, zoom) into an adjacent `<Model>.dyad.layout.json` file so `.dyad` git diffs contain physics and connections only. Example: [`rc_thermal_chain.dyad.layout.json`](../curriculum/02_components_and_composition/rc_thermal_chain.dyad.layout.json).
2. Support `dyad check --json` with `{ok, errors, warnings, diagnostics}` (`lint_dyad_json` in [`src/DyadParser.jl`](../src/DyadParser.jl)).
