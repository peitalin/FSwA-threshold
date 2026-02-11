use crate::ring::Poly;

pub fn accept_uniform(z: &[Poly], q: u32, bound: i32) -> bool {
    z.iter().all(|p| p.norm_inf_centered(q) <= bound)
}

#[cfg(feature = "gaussian")]
pub fn accept_gaussian(
    r: &[Poly],
    z: &[Poly],
    q: u32,
    sigma: f64,
    m_rej: f64,
    rng: &mut crate::sampling::SeededRng,
) -> bool {
    use crate::ring::center_u32;

    debug_assert_eq!(r.len(), z.len());
    debug_assert!(sigma.is_finite() && sigma > 0.0);
    debug_assert!(m_rej.is_finite() && m_rej >= 1.0);

    // Fig. 3 (Rej) with χ_r = χ_z = D_σ:
    // accept with probability min(exp(-(‖z‖²-‖r‖²)/(2σ²))/M, 1).
    let mut norm2_r = 0f64;
    let mut norm2_z = 0f64;
    for (pr, pz) in r.iter().zip(z.iter()) {
        for i in 0..crate::ring::N {
            let vr = center_u32(pr.coeffs[i], q) as f64;
            let vz = center_u32(pz.coeffs[i], q) as f64;
            norm2_r += vr * vr;
            norm2_z += vz * vz;
        }
    }

    let sigma2 = sigma * sigma;
    let exponent = -((norm2_z - norm2_r) / (2.0 * sigma2));
    let mut p = exponent.exp() / m_rej;
    if p > 1.0 {
        p = 1.0;
    }
    rng.next_f64() < p
}

#[cfg(feature = "gaussian-ct")]
pub fn accept_gaussian_ct(
    r: &[Poly],
    z: &[Poly],
    q: u32,
    sigma: f64,
    m_rej: f64,
    rng: &mut crate::sampling::SeededRng,
) -> bool {
    use crate::ring::center_u32;

    debug_assert_eq!(r.len(), z.len());
    debug_assert!(sigma.is_finite() && sigma > 0.0);
    debug_assert!(m_rej.is_finite() && m_rej >= 1.0);

    let mut norm2_r: u128 = 0;
    let mut norm2_z: u128 = 0;
    for (pr, pz) in r.iter().zip(z.iter()) {
        for i in 0..crate::ring::N {
            let vr = center_u32(pr.coeffs[i], q) as i64;
            let vz = center_u32(pz.coeffs[i], q) as i64;
            norm2_r = norm2_r.saturating_add((vr as i128 * vr as i128) as u128);
            norm2_z = norm2_z.saturating_add((vz as i128 * vz as i128) as u128);
        }
    }

    // p = min(exp(-(‖z‖²-‖r‖²)/(2σ²)) / M, 1)
    //
    // Use base-2 scaling to avoid `exp()` and sample with a 64-bit threshold:
    // p = 2^{-y} where y = (Δ / (2 σ² ln 2)) + log2(M).
    let delta: i128 = (norm2_z as i128).saturating_sub(norm2_r as i128);

    let sigma2 = sigma * sigma;
    let inv = 1.0 / (2.0 * sigma2 * std::f64::consts::LN_2);
    let y = (delta as f64) * inv + m_rej.log2();
    crate::ctmath::bernoulli_pow2_neg(y, rng)
}
