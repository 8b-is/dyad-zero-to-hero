# Showcase 07: SOTA Constellation Verification & Graph Generation

Formal `.dyad` models, causal/acausal topology graphs (`DyadGraph`), and invariant verification suites (`DataVerification` + `RepoVerifications`) spanning:

- `aristotele_hybrid_moe.dyad` -> `8b-is/aristotele` (`v0.8.0`: 4-tier hybrid request conservation, `Maple 20B-A1B` `8/256` active experts, `pack5`/`TQ1_0`/`TQ2_0` bitwidths, `F_TOSS` schedule, `ForwardDiff` privacy/thermal sensitivity)
- `llm_belief_ablation.dyad` -> `peterlodri-sec/llm-belie-fs` (`v0.2.0`: rank-1 / 5-stage directional refusal decay vs KL drift + 15-model geopolitical SVG ETL)
- `omnispherepop_rco_anyrate.dyad` -> `8b-is/omnispherepop` & `peterlodri-sec/omnispherepop` (`v1.6.0`: Any-Rate progressive residual decay, SmoothQuant+Hadamard relaxation, `2.80 bpw` RCO phase cliff, JNSP orthogonality, `Q16.16` differential parity)
- `kolibry_tiered_moe.dyad` -> `8b-is/kolibry` & `8b-is/MLX-QUANT` (3-tier GPU/RAM/SSD cache residency & `pack5` Metal bandwidth)
- `wigle_triad_flugos.dyad` -> `8b-is/wigle-triad` & `FlugOS` (`aye-flug-os v0.4.0`: `QuiescenceGateQ15` + `ADA:MEDUSA` `432 Hz` `MEM|8` salience relaxation + `#![no_std]` `Q16.16` Rust kernel)
- `mlx_quant_anyrate_2plane.dyad` -> `8b-is/MLX-QUANT` (`v3.0.0-alpha.2`: progressive 2-plane ternary MSE decay + `115.61 GB/s` Metal bandwidth saturation)

Run with:

```bash
julia --project=. showcases/07_sota_constellation_verification/run.jl
```
