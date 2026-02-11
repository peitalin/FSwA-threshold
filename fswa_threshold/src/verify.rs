use crate::error::{PinoNiotError, Result};
use crate::expand_a::expand_a;
use crate::hash::h_c;
use crate::linalg::{
    mat_vec_mul, round_vec, rounded_vec_add_mod, rounded_vec_sub_mod, vec_sub_mod, vec_sum_mod,
};
use crate::params::{beta_bound, Params, SignatureNorm, SigningDistribution};
use crate::ring::{center_u32, restore_poly, Poly, PolyVec, RoundedPolyVec};
use crate::types::{Signature, VerificationKey};

pub fn combine(
    params: Params,
    vk: &VerificationKey,
    act: &[usize],
    msg: &[u8],
    w_shares: &[(usize, PolyVec)],
    z1_shares: &[(usize, PolyVec)],
) -> Result<Signature> {
    if act.is_empty() {
        return Err(PinoNiotError::InvalidParameter("act must be non-empty"));
    }

    let w_sum = sum_by_act(params.k, params.q, act, w_shares)?;
    let w = round_vec(&w_sum, params.q, params.nu_w);
    let c = h_c(&vk.seed, &vk.b, msg, &w, params.omega, params.q);

    let z = sum_by_act(params.l, params.q, act, z1_shares)?;
    let u = compute_u(params, vk, &c, &z)?;
    let h = rounded_vec_sub_mod(&w, &u, params.q_w());

    Ok(Signature { c, z, h })
}

pub fn verify(
    params: Params,
    n_parties: usize,
    threshold: usize,
    vk: &VerificationKey,
    msg: &[u8],
    sig: &Signature,
) -> Result<bool> {
    if sig.z.len() != params.l {
        return Ok(false);
    }
    if sig.h.len() != params.k {
        return Ok(false);
    }

    let u = compute_u(params, vk, &sig.c, &sig.z)?;
    let w = rounded_vec_add_mod(&u, &sig.h, params.q_w());
    if h_c(&vk.seed, &vk.b, msg, &w, params.omega, params.q) != sig.c {
        return Ok(false);
    }

    Ok(check_norm_bound(
        params, n_parties, threshold, &sig.z, &sig.h,
    ))
}

fn sum_by_act(
    expected_len: usize,
    q: u32,
    act: &[usize],
    shares: &[(usize, PolyVec)],
) -> Result<PolyVec> {
    let mut vecs = Vec::with_capacity(act.len());
    for &party_id in act {
        let v = shares
            .iter()
            .find(|(id, _)| *id == party_id)
            .ok_or(PinoNiotError::MissingMessage(party_id))?
            .1
            .clone();
        if v.len() != expected_len {
            return Err(PinoNiotError::InvalidParameter("vector length mismatch"));
        }
        vecs.push(v);
    }
    Ok(vec_sum_mod(&vecs, q))
}

fn restore_vec(vec: &RoundedPolyVec, nu: u32, q: u32) -> PolyVec {
    vec.iter().map(|p| restore_poly(p, nu, q)).collect()
}

fn mul_vec_by_poly(c: &Poly, vec: &[Poly], q: u32) -> PolyVec {
    vec.iter().map(|p| c.mul_mod(p, q)).collect()
}

fn compute_u(params: Params, vk: &VerificationKey, c: &Poly, z: &[Poly]) -> Result<RoundedPolyVec> {
    let bar_a = expand_a(&vk.seed, params)?;
    let az = mat_vec_mul(&bar_a, z, params.q);

    let b_scaled = restore_vec(&vk.b, params.nu_b, params.q);
    let cb = mul_vec_by_poly(c, &b_scaled, params.q);

    let inner = vec_sub_mod(&az, &cb, params.q);
    Ok(round_vec(&inner, params.q, params.nu_w))
}

fn check_norm_bound(
    params: Params,
    n_parties: usize,
    threshold: usize,
    z: &[Poly],
    h: &RoundedPolyVec,
) -> bool {
    let (b_z_t, b_z_t_is_l2) = match params.signing {
        SigningDistribution::Uniform { gamma } => {
            let beta = beta_bound(params.omega, params.eta, n_parties, threshold);
            if beta >= gamma {
                return false;
            }
            let linf = (threshold as i64) * (i64::from(gamma - beta));
            match params.sig_norm {
                SignatureNorm::Linf => (linf, false),
                SignatureNorm::L2 => {
                    // Conservative: ‖x‖₂ ≤ √d · ‖x‖∞.
                    let d = (params.k + params.l) as f64 * (params.n as f64);
                    let bound = (linf as f64) * d.sqrt();
                    if !bound.is_finite() || bound > (i64::MAX as f64) {
                        return false;
                    }
                    (bound.ceil() as i64, true)
                }
            }
        }
        SigningDistribution::Gaussian { log_sigma, .. } => {
            // Theorem 3 / Table 3 use an ℓ2-style “overwhelming” bound for Gaussian parameters.
            if params.sig_norm != SignatureNorm::L2 {
                return false;
            }
            let sigma = 2f64.powf(log_sigma);
            if !(sigma.is_finite() && sigma > 0.0) {
                return false;
            }
            let d = (params.k + params.l) as f64 * (params.n as f64);
            let t = (params.kappa as f64) * std::f64::consts::LN_2;
            let inside = d + 2.0 * (d * t).sqrt() + 2.0 * t;
            let bound = sigma * (threshold as f64).sqrt() * inside.sqrt();
            if !bound.is_finite() || bound > (i64::MAX as f64) {
                return false;
            }
            (bound.ceil() as i64, true)
        }
    };

    // Per-coordinate error terms in the paper’s correctness bound.
    let term_c_coeff = (params.omega as i64) * (1i64 << params.nu_b);
    let term_round_coeff = 3i64 * (1i64 << (params.nu_w.saturating_sub(1)));

    let bound = match (params.sig_norm, b_z_t_is_l2) {
        (SignatureNorm::Linf, false) => b_z_t
            .saturating_add(term_c_coeff)
            .saturating_add(term_round_coeff),
        (SignatureNorm::L2, true) => {
            let kn = (params.k as f64) * (params.n as f64);
            let err = (kn.sqrt()) * ((term_c_coeff + term_round_coeff) as f64);
            let bound = (b_z_t as f64) + err;
            if !bound.is_finite() || bound > (i64::MAX as f64) {
                return false;
            }
            bound.ceil() as i64
        }
        _ => return false,
    };

    match params.sig_norm {
        SignatureNorm::Linf => {
            if bound > i64::from(i32::MAX) {
                return false;
            }
            let bound = bound as i32;
            let mut max_abs = 0i32;
            for poly in z {
                for &c in poly.coeffs.iter() {
                    max_abs = max_abs.max(center_u32(c, params.q).abs());
                }
            }
            for poly in h.iter().map(|p| restore_poly(p, params.nu_w, params.q)) {
                for &c in poly.coeffs.iter() {
                    max_abs = max_abs.max(center_u32(c, params.q).abs());
                }
            }
            max_abs <= bound
        }
        SignatureNorm::L2 => {
            if bound <= 0 {
                return false;
            }
            let mut norm2: u128 = 0;
            for poly in z {
                for &c in poly.coeffs.iter() {
                    let v = center_u32(c, params.q) as i64;
                    norm2 = norm2.saturating_add((v as i128 * v as i128) as u128);
                }
            }
            for poly in h.iter().map(|p| restore_poly(p, params.nu_w, params.q)) {
                for &c in poly.coeffs.iter() {
                    let v = center_u32(c, params.q) as i64;
                    norm2 = norm2.saturating_add((v as i128 * v as i128) as u128);
                }
            }
            let b2 = (bound as i128 * bound as i128) as u128;
            norm2 <= b2
        }
    }
}
