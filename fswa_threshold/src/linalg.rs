use crate::ring::{round_poly, Poly, PolyMatrix, PolyVec, RoundedPoly, RoundedPolyVec};

pub fn mat_vec_mul(mat: &PolyMatrix, vec: &[Poly], q: u32) -> PolyVec {
    debug_assert!(!mat.is_empty());
    debug_assert_eq!(mat[0].len(), vec.len());

    let mut out = vec![Poly::zero(); mat.len()];
    for (row_idx, row) in mat.iter().enumerate() {
        let mut acc = Poly::zero();
        for (col_idx, a_ij) in row.iter().enumerate() {
            let prod = a_ij.mul_mod(&vec[col_idx], q);
            acc = acc.add_mod(&prod, q);
        }
        out[row_idx] = acc;
    }
    out
}

/// Apply `A := [\\bar A | I_k]` to a length-`(l + k)` vector.
pub fn apply_a(bar_a: &PolyMatrix, vec: &[Poly], k: usize, l: usize, q: u32) -> PolyVec {
    debug_assert_eq!(vec.len(), l + k);
    debug_assert_eq!(bar_a.len(), k);
    debug_assert_eq!(bar_a[0].len(), l);

    let (v1, v2) = vec.split_at(l);
    let mut out = mat_vec_mul(bar_a, v1, q);
    for i in 0..k {
        out[i] = out[i].add_mod(&v2[i], q);
    }
    out
}

pub fn vec_add_mod(a: &[Poly], b: &[Poly], q: u32) -> PolyVec {
    debug_assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| x.add_mod(y, q))
        .collect()
}

pub fn vec_sub_mod(a: &[Poly], b: &[Poly], q: u32) -> PolyVec {
    debug_assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| x.sub_mod(y, q))
        .collect()
}

pub fn vec_sum_mod(vecs: &[PolyVec], q: u32) -> PolyVec {
    debug_assert!(!vecs.is_empty());
    let mut acc = vec![Poly::zero(); vecs[0].len()];
    for v in vecs {
        acc = vec_add_mod(&acc, v, q);
    }
    acc
}

pub fn round_vec(vec: &[Poly], q: u32, nu: u32) -> RoundedPolyVec {
    vec.iter().map(|p| round_poly(p, q, nu)).collect()
}

pub fn rounded_vec_add_mod(a: &[RoundedPoly], b: &[RoundedPoly], q_rounded: u32) -> RoundedPolyVec {
    debug_assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| x.add_mod(y, q_rounded))
        .collect()
}

pub fn rounded_vec_sub_mod(a: &[RoundedPoly], b: &[RoundedPoly], q_rounded: u32) -> RoundedPolyVec {
    debug_assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b.iter())
        .map(|(x, y)| x.sub_mod(y, q_rounded))
        .collect()
}
