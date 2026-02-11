//! Constant-time-ish math helpers used in the Gaussian (Table 3) path.
//!
//! These helpers avoid calling transcendental functions (like `exp`) in hot paths by
//! working in base-2 and using a polynomial approximation for `2^x` on `[0, 1]`.
//!
//! Notes:
//! - This is **not** a formal constant-time proof. It is intended to reduce obvious
//!   timing variability and expensive operations in sensitive sampling/accept paths.
//! - Floating point ops are used; on most modern CPUs these are constant latency, but
//!   that is not guaranteed across all targets.

use crate::sampling::SeededRng;

pub(crate) fn bernoulli_pow2_neg(y: f64, rng: &mut SeededRng) -> bool {
    // Returns true with probability approximately 2^{-y}.
    //
    // Constant-time-ish behavior:
    // - Avoid early returns that branch on `y` (which may depend on secret-derived norms).
    // - Clamp into a representable range for a 64-bit threshold sampler.
    //
    // Approximation details:
    // - We sample by comparing a uniform u64 to `floor(2^{-y}·2^64)`.
    // - For y<=0 we clamp to y=0, which yields acceptance probability 1-2^-64.
    // - For y>=64 we clamp to y=64, which yields acceptance probability 0.
    //
    // These endpoint errors are at most 2^-64, and the fractional `2^{-f}` factor is
    // approximated by `pow2_unit` on [0,1].
    debug_assert!(y.is_finite());
    let y = y.clamp(0.0, 64.0);

    let n = y.floor() as u32;
    let f = y - (n as f64);
    debug_assert!(f >= 0.0 && f < 1.0);

    // 2^{-f} = 2^{1-f} / 2. With g=1-f ∈ (0,1], approximate 2^{g}.
    let g = 1.0 - f;
    let two_pow_g = pow2_unit(g);

    // Scale: floor(2^{-f} * 2^64) = floor(2^{1-f} * 2^63).
    const TWO_POW_63: f64 = 9_223_372_036_854_775_808.0; // 2^63
    let scaled_f = two_pow_g * TWO_POW_63;
    let scaled = if scaled_f >= (u64::MAX as f64) {
        u64::MAX
    } else {
        scaled_f as u64
    };

    let threshold = scaled >> n;
    rng.next_u64() < threshold
}

pub(crate) fn pow2_unit(x: f64) -> f64 {
    debug_assert!(x >= 0.0 && x <= 1.0);
    // 53-bit accurate minimax polynomial approximation of 2^x on [0,1].
    // Coefficients adapted from FACCT-style approximations (see `discrete-gaussian` crate).
    #[rustfmt::skip]
    return 1.0
        + x * (0.69314718055994595236057875808910466730594635009766
        + x * (0.24022650695906239137755733281665015965700149536133
        + x * (5.5504108665615274620375174663422512821853160858154e-2
        + x * (9.618129099454324551499162510026508243754506111145e-3
        + x * (1.33335586337906793555352358282561908708885312080383e-3
        + x * (1.54035121930721417794415972757349209132371470332146e-4
        + x * (1.52531771389177337269358811222552674280450446531177e-5
        + x * (1.32083432055888705908372905001302299865528766531497e-6
        + x * (1.02533862337995870705910481015393775905408801918384e-7
        + x * (6.5588174947098374579243424450491345423230882261123e-9
        + x * 6.264729520369589538179779228995857492945376066018e-10))))))))));
}
