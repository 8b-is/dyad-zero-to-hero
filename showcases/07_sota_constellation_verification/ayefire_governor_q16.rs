// Auto-generated from Dyad component `AyeFireThermalGovernor` - zero floating-point arithmetic.
// Compatible with `#![no_std]` and `#![deny(clippy::float_arithmetic)]`.
// Uses simultaneous two-phase Explicit Euler + ties-to-even Q16.16 shift rounding.
//   state[0] = T_die (Q16.16)
//   state[1] = u_fan (Q16.16)
//   params[0] = T_amb (Q16.16)
//   params[1] = T_set (Q16.16)
//   params[2] = k_cool (Q16.16)
//   params[3] = k_damp (Q16.16)
//   params[4] = k_fan_cool (Q16.16)
//   params[5] = k_gov (Q16.16)
//   params[6] = q_load (Q16.16)
#[inline]
pub const fn q16_shr16_rne(x: i128) -> i64 {
    let q: i128 = x >> 16;
    let r: i128 = x & 0xFFFF;
    let round_up: i128 = if r > 0x8000 || (r == 0x8000 && (q & 1) != 0) { 1 } else { 0 };
    (q + round_up) as i64
}

#[inline]
pub const fn q16_mul_rne(a: i64, b: i64) -> i64 {
    q16_shr16_rne((a as i128) * (b as i128))
}

#[inline]
pub fn ayefire_step_q16(state: &mut [i64; 2], params: &[i64; 7], dt_q16: i64) {
    let d_t_die: i64 = params[6] - q16_mul_rne(params[2], state[0] - params[0]) - q16_mul_rne(params[4], state[1]);
    let d_u_fan: i64 = q16_mul_rne(params[5], state[0] - params[1]) - q16_mul_rne(params[3], state[1]);
    state[0] = state[0].saturating_add(q16_mul_rne(d_t_die, dt_q16));
    state[1] = state[1].saturating_add(q16_mul_rne(d_u_fan, dt_q16));
}
