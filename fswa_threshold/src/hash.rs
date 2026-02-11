use blake3::Hasher;

use crate::encoding::{
    hasher_update_poly_vec, hasher_update_rounded_poly_vec, hasher_update_usize,
};
use crate::ring::{Poly, PolyVec, RoundedPolyVec, N};

pub const DST_H_CMT: &[u8] = b"pino-niot-2025-872:h_cmt:v1";
pub const DST_H_C: &[u8] = b"pino-niot-2025-872:h_c:v1";

pub fn hash32(dst: &[u8], parts: &[&[u8]]) -> [u8; 32] {
    let mut hasher = Hasher::new();
    hasher.update(dst);
    for part in parts {
        hasher.update(part);
    }
    *hasher.finalize().as_bytes()
}

pub fn h_cmt(
    vk_seed: &[u8; 32],
    vk_b: &RoundedPolyVec,
    session_id: &[u8; 16],
    attempt_id: u64,
    party_id: usize,
    w_i: &PolyVec,
) -> [u8; 32] {
    let mut hasher = Hasher::new();
    hasher.update(DST_H_CMT);
    hasher.update(vk_seed);
    hasher_update_rounded_poly_vec(&mut hasher, vk_b);
    hasher.update(session_id);
    hasher.update(&attempt_id.to_le_bytes());
    hasher_update_usize(&mut hasher, party_id);
    hasher_update_poly_vec(&mut hasher, w_i);
    *hasher.finalize().as_bytes()
}

pub fn h_c(
    vk_seed: &[u8; 32],
    vk_b: &RoundedPolyVec,
    msg: &[u8],
    w: &RoundedPolyVec,
    omega: usize,
    q: u32,
) -> Poly {
    let mut hasher = Hasher::new();
    hasher.update(DST_H_C);
    hasher.update(vk_seed);
    hasher_update_rounded_poly_vec(&mut hasher, vk_b);
    hasher.update(msg);
    hasher_update_rounded_poly_vec(&mut hasher, w);
    let digest = hasher.finalize();
    sample_challenge(&digest, omega, q)
}

fn sample_challenge(digest: &blake3::Hash, omega: usize, q: u32) -> Poly {
    let mut coeffs = [0u32; N];
    let mut used = [false; N];

    // Expand the 32-byte digest into a stream.
    let mut hasher = Hasher::new();
    hasher.update(b"pino-niot-2025-872:challenge-xof:v1");
    hasher.update(digest.as_bytes());
    let mut xof = hasher.finalize_xof();

    let mut filled = 0usize;
    while filled < omega {
        let mut b = [0u8; 2];
        xof.fill(&mut b);
        let idx = b[0] as usize; // N=256, so this is unbiased.
        if used[idx] {
            continue;
        }
        used[idx] = true;
        let sign = b[1] & 1;
        coeffs[idx] = if sign == 0 { 1 } else { q - 1 };
        filled += 1;
    }

    Poly { coeffs }
}
