use crate::error::{PinoNiotError, Result};
use crate::params::q_rounded;
use zeroize::Zeroize;

pub const N: usize = 256;

#[inline(always)]
fn add_mod_u32(a: u32, b: u32, q: u32) -> u32 {
    debug_assert!(a < q);
    debug_assert!(b < q);
    let sum = a as u64 + b as u64;
    let (reduced, borrow) = sum.overflowing_sub(q as u64);
    let mask = 0u64.wrapping_sub(borrow as u64);
    let out = (reduced & !mask) | (sum & mask);
    out as u32
}

#[inline(always)]
fn sub_mod_u32(a: u32, b: u32, q: u32) -> u32 {
    debug_assert!(a < q);
    debug_assert!(b < q);
    let diff = a as u64 + q as u64 - b as u64;
    let (reduced, borrow) = diff.overflowing_sub(q as u64);
    let mask = 0u64.wrapping_sub(borrow as u64);
    let out = (reduced & !mask) | (diff & mask);
    out as u32
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Poly {
    pub coeffs: [u32; N],
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RoundedPoly {
    pub coeffs: [u32; N],
}

pub type PolyVec = Vec<Poly>;
pub type RoundedPolyVec = Vec<RoundedPoly>;
pub type PolyMatrix = Vec<Vec<Poly>>;

impl Poly {
    pub const fn zero() -> Self {
        Self { coeffs: [0u32; N] }
    }

    pub fn add_mod(&self, other: &Self, q: u32) -> Self {
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            *out_i = add_mod_u32(self.coeffs[i], other.coeffs[i], q);
        }
        Self { coeffs: out }
    }

    pub fn sub_mod(&self, other: &Self, q: u32) -> Self {
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            *out_i = sub_mod_u32(self.coeffs[i], other.coeffs[i], q);
        }
        Self { coeffs: out }
    }

    pub fn shl_mod(&self, shift: u32, q: u32) -> Self {
        if shift == 0 {
            return self.clone();
        }
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            let v = ((self.coeffs[i] as u64) << shift) % (q as u64);
            *out_i = v as u32;
        }
        Self { coeffs: out }
    }

    /// Negacyclic multiplication mod `(X^N + 1)` using schoolbook convolution.
    pub fn mul_naive(&self, other: &Self, q: u32) -> Self {
        let mut acc = [0i128; N];
        for i in 0..N {
            for j in 0..N {
                let prod = (self.coeffs[i] as i128) * (other.coeffs[j] as i128);
                let idx = (i + j) & (N - 1);
                if i + j < N {
                    acc[idx] += prod;
                } else {
                    acc[idx] -= prod;
                }
            }
        }
        let mut out = [0u32; N];
        let q_i128 = q as i128;
        for (i, out_i) in out.iter_mut().enumerate() {
            let mut v = acc[i] % q_i128;
            if v < 0 {
                v += q_i128;
            }
            *out_i = v as u32;
        }
        Self { coeffs: out }
    }

    /// Negacyclic multiplication mod `(X^N + 1)` using the fastest available backend.
    pub fn mul_mod(&self, other: &Self, q: u32) -> Self {
        #[cfg(feature = "ntt-concrete")]
        if let Some(prod) = mul_ntt_concrete(self, other, q) {
            return prod;
        }
        self.mul_naive(other, q)
    }

    pub fn ntt_forward(&mut self) -> Result<()> {
        Err(PinoNiotError::NotImplemented("ring::Poly::ntt_forward"))
    }

    pub fn ntt_inverse(&mut self) -> Result<()> {
        Err(PinoNiotError::NotImplemented("ring::Poly::ntt_inverse"))
    }

    pub fn norm_inf_centered(&self, q: u32) -> i32 {
        self.coeffs
            .iter()
            .map(|&c| center_u32(c, q).abs())
            .max()
            .unwrap_or(0)
    }
}

impl Zeroize for Poly {
    fn zeroize(&mut self) {
        self.coeffs.zeroize();
    }
}

impl Zeroize for RoundedPoly {
    fn zeroize(&mut self) {
        self.coeffs.zeroize();
    }
}

impl RoundedPoly {
    pub const fn zero() -> Self {
        Self { coeffs: [0u32; N] }
    }

    pub fn add_mod(&self, other: &Self, q_rounded: u32) -> Self {
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            *out_i = add_mod_u32(self.coeffs[i], other.coeffs[i], q_rounded);
        }
        Self { coeffs: out }
    }

    pub fn sub_mod(&self, other: &Self, q_rounded: u32) -> Self {
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            *out_i = sub_mod_u32(self.coeffs[i], other.coeffs[i], q_rounded);
        }
        Self { coeffs: out }
    }
}

pub fn center_u32(x: u32, q: u32) -> i32 {
    let half = (q / 2) as i64;
    let x = x as i64;
    let mut v = x;
    if v > half {
        v -= q as i64;
    }
    v as i32
}

pub fn mod_signed_i64(x: i64, q: u32) -> u32 {
    let q_i64 = q as i64;
    let mut v = x % q_i64;
    if v < 0 {
        v += q_i64;
    }
    v as u32
}

pub fn round_poly(poly: &Poly, q: u32, nu: u32) -> RoundedPoly {
    if nu == 0 {
        let mut out = [0u32; N];
        for (i, out_i) in out.iter_mut().enumerate() {
            *out_i = poly.coeffs[i] % q;
        }
        return RoundedPoly { coeffs: out };
    }
    let mut out = [0u32; N];
    let add = 1u32 << (nu - 1);
    let q_out = q_rounded(q, nu);
    for (i, out_i) in out.iter_mut().enumerate() {
        let v = (poly.coeffs[i].wrapping_add(add)) >> nu;
        *out_i = v % q_out;
    }
    RoundedPoly { coeffs: out }
}

pub fn restore_poly(poly: &RoundedPoly, nu: u32, q: u32) -> Poly {
    if nu == 0 {
        return Poly {
            coeffs: poly.coeffs,
        };
    }
    let mut out = [0u32; N];
    for (i, out_i) in out.iter_mut().enumerate() {
        let v = ((poly.coeffs[i] as u64) << nu) % (q as u64);
        *out_i = v as u32;
    }
    Poly { coeffs: out }
}

#[cfg(feature = "ntt-concrete")]
fn mul_ntt_concrete(a: &Poly, b: &Poly, q: u32) -> Option<Poly> {
    use concrete_ntt::prime32::Plan;
    use std::cell::RefCell;

    thread_local! {
        static PLAN: RefCell<Option<(u32, Option<Plan>)>> = RefCell::new(None);
    }

    PLAN.with(|cell| {
        let mut guard = cell.borrow_mut();
        let needs_init = match guard.as_ref() {
            Some((cached_q, _)) => *cached_q != q,
            None => true,
        };
        if needs_init {
            *guard = Some((q, Plan::try_new(N, q)));
        }
        let plan = match guard.as_ref() {
            Some((_, Some(plan))) => plan,
            _ => return None,
        };

        let mut lhs = a.coeffs;
        let mut rhs = b.coeffs;
        plan.fwd(&mut lhs);
        plan.fwd(&mut rhs);
        plan.mul_assign_normalize(&mut lhs, &rhs);
        plan.inv(&mut lhs);
        Some(Poly { coeffs: lhs })
    })
}
