use rand_chacha::ChaCha20Rng;
use rand_core::{RngCore, SeedableRng};

use crate::error::Result;
use crate::ring::{mod_signed_i64, Poly, PolyVec, N};

#[derive(Clone, Debug)]
pub struct SeededRng(ChaCha20Rng);

impl SeededRng {
    pub fn from_seed(seed: [u8; 32]) -> Self {
        Self(ChaCha20Rng::from_seed(seed))
    }

    pub fn next_u32(&mut self) -> u32 {
        self.0.next_u32()
    }

    pub fn next_u64(&mut self) -> u64 {
        (u64::from(self.next_u32()) << 32) | u64::from(self.next_u32())
    }

    pub fn next_f64(&mut self) -> f64 {
        // Uniform in [0, 1) with 53 bits of precision.
        let v = self.next_u64() >> 11;
        (v as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

pub fn sample_uniform_i32(rng: &mut SeededRng, low: i32, high: i32) -> i32 {
    debug_assert!(low <= high);
    let range = (high as i64 - low as i64 + 1) as u32;
    let zone = (u64::from(u32::MAX) + 1) / (range as u64) * (range as u64);
    loop {
        let v = rng.next_u32() as u64;
        if v < zone {
            return low + (v as u32 % range) as i32;
        }
    }
}

pub fn sample_uniform_u32(rng: &mut SeededRng, upper: u32) -> u32 {
    debug_assert!(upper > 0);
    let zone = (u64::from(u32::MAX) + 1) / (upper as u64) * (upper as u64);
    loop {
        let v = rng.next_u32() as u64;
        if v < zone {
            return (v as u32) % upper;
        }
    }
}

pub fn sample_uniform_poly(rng: &mut SeededRng, q: u32, low: i32, high: i32) -> Result<Poly> {
    let mut coeffs = [0u32; N];
    for c in coeffs.iter_mut() {
        let v = sample_uniform_i32(rng, low, high) as i64;
        *c = mod_signed_i64(v, q);
    }
    Ok(Poly { coeffs })
}

pub fn sample_uniform_vec(
    rng: &mut SeededRng,
    q: u32,
    len: usize,
    low: i32,
    high: i32,
) -> Result<PolyVec> {
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        out.push(sample_uniform_poly(rng, q, low, high)?);
    }
    Ok(out)
}

#[cfg(feature = "gaussian")]
pub fn sample_gaussian_vec(rng: &mut SeededRng, q: u32, len: usize, sigma: f64) -> Result<PolyVec> {
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        out.push(sample_gaussian_poly(rng, q, sigma)?);
    }
    Ok(out)
}

#[cfg(feature = "gaussian-ct")]
pub fn sample_gaussian_vec_ct(
    rng: &mut SeededRng,
    q: u32,
    len: usize,
    sigma: f64,
) -> Result<PolyVec> {
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        out.push(sample_gaussian_poly_ct(rng, q, sigma)?);
    }
    Ok(out)
}

#[cfg(feature = "gaussian")]
pub fn sample_gaussian_poly(rng: &mut SeededRng, q: u32, sigma: f64) -> Result<Poly> {
    if !(sigma.is_finite() && sigma > 0.0) {
        return Err(crate::error::PinoNiotError::InvalidParameter(
            "sigma must be finite and > 0",
        ));
    }

    let (k, inv_k2, delta) = discrete_gaussian_params(sigma)?;

    let mut coeffs = [0u32; N];
    for c in coeffs.iter_mut() {
        let x = sample_discrete_gaussian_i64(rng, k, inv_k2, delta);
        *c = mod_signed_i64(x, q);
    }
    Ok(Poly { coeffs })
}

#[cfg(feature = "gaussian")]
fn sample_discrete_gaussian_i64(rng: &mut SeededRng, k: u32, inv_k2: f64, delta: f64) -> i64 {
    loop {
        if let Some(z) = sample_discrete_gaussian_candidate(rng, k, inv_k2, delta) {
            return z;
        }
    }
}

#[cfg(feature = "gaussian-ct")]
pub fn sample_gaussian_poly_ct(rng: &mut SeededRng, q: u32, sigma: f64) -> Result<Poly> {
    // “Bounded-time” wrapper around the discrete Gaussian sampler:
    // - Always performs a fixed number of proposal attempts per coefficient.
    // - Falls back to the exact (unbounded) sampler only if none of the fixed attempts accept.
    //
    // We pick a fairly large constant so the fallback is extraordinarily unlikely in practice
    // (the fallback is correctness-preserving but reintroduces unbounded timing variability).
    const MAX_ATTEMPTS: usize = 64;

    if !(sigma.is_finite() && sigma > 0.0) {
        return Err(crate::error::PinoNiotError::InvalidParameter(
            "sigma must be finite and > 0",
        ));
    }

    let (k, inv_k2, delta) = discrete_gaussian_params(sigma)?;

    let mut coeffs = [0u32; N];
    for c in coeffs.iter_mut() {
        let mut chosen = None;
        for _ in 0..MAX_ATTEMPTS {
            let cand = sample_discrete_gaussian_candidate(rng, k, inv_k2, delta);
            if let Some(z) = cand {
                if chosen.is_none() {
                    chosen = Some(z);
                }
            }
        }
        let z = match chosen {
            Some(z) => z,
            None => sample_discrete_gaussian_i64(rng, k, inv_k2, delta),
        };
        *c = mod_signed_i64(z, q);
    }

    Ok(Poly { coeffs })
}

#[cfg(feature = "gaussian")]
fn discrete_gaussian_params(sigma: f64) -> Result<(u32, f64, f64)> {
    // FACCT base parameter θ0 = sqrt(1/(2 ln 2)) giving ρ_{θ0}(x) = 2^{-x^2}.
    const THETA0: f64 = 0.849_321_800_288_02;

    // Choose integer k such that θ' = k·θ0 ≥ σ. This makes the correction step very
    // high acceptance (θ'≈σ for our σ values).
    let alpha = 1.0 / (2.0 * sigma * sigma * std::f64::consts::LN_2);
    if !(alpha.is_finite() && alpha > 0.0) {
        return Err(crate::error::PinoNiotError::InvalidParameter(
            "sigma too large/small for parameter derivation",
        ));
    }

    let mut k = (sigma / THETA0).ceil() as u32;
    if k == 0 {
        k = 1;
    }
    loop {
        let inv_k2 = 1.0 / ((k as f64) * (k as f64));
        if inv_k2 <= alpha {
            let delta = (alpha - inv_k2).max(0.0);
            return Ok((k, inv_k2, delta));
        }
        k = k
            .checked_add(1)
            .ok_or(crate::error::PinoNiotError::InvalidParameter(
                "k overflow while deriving Gaussian params",
            ))?;
    }
}

#[cfg(feature = "gaussian")]
fn sample_discrete_gaussian_candidate(
    rng: &mut SeededRng,
    k: u32,
    inv_k2: f64,
    delta: f64,
) -> Option<i64> {
    let z0 = sample_dk_theta0_candidate(rng, k, inv_k2)?;
    if z0 > (i64::MAX as u64) {
        return None;
    }

    // Correction step (θ' -> σ): accept with probability 2^{-z^2(α - 1/k^2)}.
    if delta > 0.0 {
        let zf = z0 as f64;
        let y = (zf * zf) * delta;
        if !crate::ctmath::bernoulli_pow2_neg(y, rng) {
            return None;
        }
    }

    // Symmetrize: choose a sign bit, but reject “negative zero” so 0 is not over-weighted.
    let sign = (rng.next_u32() & 1) as u32;
    if z0 == 0 && sign == 1 {
        return None;
    }
    Some(if sign == 0 { z0 as i64 } else { -(z0 as i64) })
}

#[cfg(feature = "gaussian")]
fn sample_dk_theta0_candidate(rng: &mut SeededRng, k: u32, inv_k2: f64) -> Option<u64> {
    debug_assert!(k > 0);
    let x = sample_theta0_nonneg(rng) as u64;
    let y = sample_uniform_below_u32(rng, k) as u64;

    // Candidate z = kx + y, with x~D_{θ0} on Z>=0 and y uniform in [0,k).
    let z = (k as u64) * x + y;

    // Acceptance prob = 2^{-t/k^2} where t = y(y + 2kx) = z^2 - (kx)^2.
    let t = y * (y + 2 * (k as u64) * x);
    let y_exp = (t as f64) * inv_k2;
    if crate::ctmath::bernoulli_pow2_neg(y_exp, rng) {
        Some(z)
    } else {
        None
    }
}

#[cfg(feature = "gaussian")]
fn sample_theta0_nonneg(rng: &mut SeededRng) -> u32 {
    // Sample x ∈ {0..=11} with probability proportional to 2^{-x^2}.
    //
    // This is a tiny, fixed table (θ0≈0.849), and truncation beyond 11 has negligible mass:
    // 2^{-12^2} = 2^{-144}.
    const CDF: [u128; 12] = [
        0xa3a2446c95b5b00985dbb564c791ff8a,
        0xf57366a2e090880e48c990172b5aff4f,
        0xffad8ae9a9ebe30ee1274b6d77d41f48,
        0xffff5c0be036bde6e5ea39482a37e848,
        0xffffffae24a3539c95f3bf23df9cafda,
        0xfffffffff5c589e770cbc3e6cd77623d,
        0xffffffffffffae2e3a271ee765d51d94,
        0xffffffffffffffff5c5d69c23dd9e082,
        0xffffffffffffffffffffae2ed38f908b,
        0xfffffffffffffffffffffffff5c5db66,
        0xffffffffffffffffffffffffffffffad,
        0xffffffffffffffffffffffffffffffff,
    ];

    let u = ((rng.next_u64() as u128) << 64) | (rng.next_u64() as u128);
    let mut idx: u32 = 0;
    let mut seen: u32 = 0;
    for (i, &thr) in CDF.iter().enumerate() {
        let le = (u <= thr) as u32;
        let take = le & (1 ^ seen);
        let mask = 0u32.wrapping_sub(take);
        idx = (idx & !mask) | ((i as u32) & mask);
        seen |= take;
    }
    idx
}

#[cfg(feature = "gaussian")]
fn sample_uniform_below_u32(rng: &mut SeededRng, upper: u32) -> u32 {
    debug_assert!(upper > 0);
    let n = upper as u64;
    loop {
        let x = rng.next_u64();
        let m = (x as u128) * (n as u128);
        let l = m as u64;
        if l >= n {
            return (m >> 64) as u32;
        }
        // Lemire threshold: t = 2^64 mod n.
        let t = n.wrapping_neg() % n;
        if l >= t {
            return (m >> 64) as u32;
        }
    }
}
