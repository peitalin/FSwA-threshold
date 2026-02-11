use crate::error::Result;
use crate::params::Params;
use crate::ring::{Poly, PolyMatrix, N};

pub const DST_EXPAND_A: &[u8] = b"pino-niot-2025-872:expand_a:v1";

pub fn expand_a(seed: &[u8; 32], params: Params) -> Result<PolyMatrix> {
    let mut hasher = blake3::Hasher::new();
    hasher.update(DST_EXPAND_A);
    hasher.update(seed);
    let mut xof = hasher.finalize_xof();

    let mut matrix = vec![vec![Poly::zero(); params.l]; params.k];
    for row in 0..params.k {
        for col in 0..params.l {
            let mut coeffs = [0u32; N];
            for coeff in coeffs.iter_mut() {
                *coeff = sample_mod_q(&mut xof, params.q);
            }
            matrix[row][col] = Poly { coeffs };
        }
    }

    Ok(matrix)
}

fn sample_mod_q(xof: &mut blake3::OutputReader, q: u32) -> u32 {
    // Unbiased reduction from u32 to [0, q).
    // Accept if v < q * floor(2^32 / q).
    let zone = (u64::from(u32::MAX) + 1) / (q as u64) * (q as u64);
    loop {
        let mut buf = [0u8; 4];
        xof.fill(&mut buf);
        let v = u32::from_le_bytes(buf) as u64;
        if v < zone {
            return (v % (q as u64)) as u32;
        }
    }
}
