use crate::ring::{Poly, PolyVec, RoundedPolyVec};
use zeroize::Zeroize;

/// Verification key: `vk = (seed, b)` (Fig. 5).
#[derive(Clone, Debug)]
pub struct VerificationKey {
    pub seed: [u8; 32],
    pub b: RoundedPolyVec,
}

/// Party secret key share: a set of replicated shares `s_I` (Fig. 5).
#[derive(Clone, Debug)]
pub struct PartySecretKey {
    pub id: usize,
    /// `(share_id, share_value)` where `share_id` is an `n_parties`-bit mask.
    pub shares: Vec<(u8, PolyVec)>,
}

impl Drop for PartySecretKey {
    fn drop(&mut self) {
        for (_, share_vec) in self.shares.iter_mut() {
            for poly in share_vec.iter_mut() {
                poly.zeroize();
            }
        }
    }
}

/// Signature: `sig = (c, z, h)` (Fig. 7).
#[derive(Clone, Debug)]
pub struct Signature {
    pub c: Poly,
    /// Aggregated `z` (length `l`).
    pub z: PolyVec,
    /// Hint `h` in the rounded commitment space (length `k`).
    pub h: RoundedPolyVec,
}
