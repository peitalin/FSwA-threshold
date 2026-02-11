#[derive(Clone, Copy, Debug)]
pub enum SigningDistribution {
    /// Uniform-only instantiation (Table 4): `χ_r = U([-γ,γ])` and `χ_z = U([-γ+β, γ-β])`.
    Uniform { gamma: i32 },

    /// Gaussian instantiation (Table 3): `χ_r = χ_z = D_σ`.
    ///
    /// Notes:
    /// - `log_sigma` is base-2 (`σ = 2^{log_sigma}`) as in Table 3.
    /// - `p_acc` is the *total* acceptance probability `p_acc = (1/M)^T` (Table 2 / Table 3).
    ///   For a concrete threshold `T`, each party uses `M = (1/p_acc)^(1/T)`.
    /// - `q_s_bits` is the signing-query budget `Q_s = 2^{q_s_bits}` (Table 3).
    Gaussian {
        log_sigma: f64,
        p_acc: f64,
        q_s_bits: u32,
    },
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SignatureNorm {
    /// Coefficient-wise infinity norm (Dilithium-style).
    Linf,
    /// Euclidean norm over all coefficients (vectorized).
    L2,
}

#[derive(Clone, Copy, Debug)]
pub struct Params {
    /// Cyclotomic degree `n` for `X^n + 1` (Tables 3/4 use `n = 256`).
    pub n: usize,

    /// Modulus `q` for `R_q = Z_q[X]/(X^n + 1)`.
    pub q: u32,

    /// Matrix dimensions for `\\bar A ∈ R_q^{k×l}`.
    pub k: usize,
    pub l: usize,

    /// Challenge weight `ω`.
    pub omega: usize,

    /// Secret distribution bound `η` for `χ_sk = U([-η,η])`.
    pub eta: i32,

    /// Bit dropping for the verification key (`ν_b`) and commitments (`ν_w`).
    pub nu_b: u32,
    pub nu_w: u32,

    /// Security parameter `κ` used by the paper’s RO / challenge-set sizing and “overwhelming” bounds.
    pub kappa: u32,

    /// Norm used for the signature bound check in verification.
    pub sig_norm: SignatureNorm,

    /// Signing distribution choice (Table 4 uniform / Table 3 gaussian).
    pub signing: SigningDistribution,
}

impl Params {
    pub const fn q_b(&self) -> u32 {
        q_rounded(self.q, self.nu_b)
    }

    pub const fn q_w(&self) -> u32 {
        q_rounded(self.q, self.nu_w)
    }
}

pub const UNIFORM_TABLE4: Params = Params {
    n: 256,
    // 30-bit NTT-friendly prime: `q = 2^30 - 2^18 + 1` (supports a 2^18 root-of-unity).
    q: 1_073_479_681,
    k: 6,
    l: 5,
    omega: 39,
    eta: 2,
    nu_b: 14,
    nu_w: 24,
    kappa: 128,
    sig_norm: SignatureNorm::Linf,
    signing: SigningDistribution::Uniform { gamma: 1 << 24 },
};

/// Table 3 (Gaussian) parameter set targeting `Q_s = 2^64` and `p_acc = 1/4` for `T≤8`.
///
/// Extracted from `Pino and Niot - 2025-872.pdf` page 28:
/// Classical 110 / Quantum 97 / `2^64` / `1/4` / `⌈log2 q⌉=22` / `k=4,l=4` / `ν_b=2,ν_w=13` / `log2 σ = 15.7`.
pub const GAUSSIAN_TABLE3_QS64: Params = Params {
    n: 256,
    // 22-bit prime `q ≡ 1 (mod 512)` suitable for length-256 negacyclic NTT.
    q: 4_191_233,
    k: 4,
    l: 4,
    // The paper does not restate `ω` in Table 3; use Dilithium-style sparse challenges (`ω = 60`).
    omega: 60,
    // Table 3 fixes `χ_sk = U(-1,1)`.
    eta: 1,
    nu_b: 2,
    nu_w: 13,
    kappa: 128,
    sig_norm: SignatureNorm::L2,
    signing: SigningDistribution::Gaussian {
        log_sigma: 15.7,
        p_acc: 0.25,
        q_s_bits: 64,
    },
};

/// Table 3 (Gaussian) parameter set targeting Dilithium-like signature sizes with `Q_s = 2^40`.
///
/// Extracted from `Pino and Niot - 2025-872.pdf` page 28:
/// Classical 118 / Quantum 104 / `2^40` / `1/16` / `⌈log2 q⌉=21` / `k=4,l=4` / `ν_b=6,ν_w=15` / `log2 σ = 14.3`.
pub const GAUSSIAN_TABLE3_QS40: Params = Params {
    n: 256,
    // 21-bit prime `q ≡ 1 (mod 512)` suitable for length-256 negacyclic NTT.
    q: 2_091_521,
    k: 4,
    l: 4,
    omega: 60,
    eta: 1,
    nu_b: 6,
    nu_w: 15,
    kappa: 128,
    sig_norm: SignatureNorm::L2,
    signing: SigningDistribution::Gaussian {
        log_sigma: 14.3,
        p_acc: 0.0625,
        q_s_bits: 40,
    },
};

pub const fn q_rounded(q: u32, nu: u32) -> u32 {
    if nu == 0 {
        return q;
    }
    // Round-to-nearest before shifting (matches the paper’s `t·s_ν` / `⌊·⌉_ν` style).
    let add = 1u32 << (nu - 1);
    (q + add) >> nu
}

pub const fn binom_u64(n: u64, k: u64) -> u64 {
    if k > n {
        return 0;
    }
    if k == 0 || k == n {
        return 1;
    }
    let k = if k > n - k { n - k } else { k };
    let mut num = 1u64;
    let mut den = 1u64;
    let mut i = 1u64;
    while i <= k {
        num *= n - (k - i);
        den *= i;
        i += 1;
    }
    num / den
}

pub const fn ceil_div_u64(a: u64, b: u64) -> u64 {
    (a + (b - 1)) / b
}

/// Worst-case bound β on the infinity-norm of `c * s_part` used by the uniform instantiation’s rejection sampling
/// (see Table 4 discussion: β is derived from the number of shares assigned per party and the challenge weight ω).
pub const fn beta_bound(omega: usize, eta: i32, n_parties: usize, threshold: usize) -> i32 {
    let shares = ceil_div_u64(
        binom_u64(n_parties as u64, (threshold - 1) as u64),
        threshold as u64,
    );
    omega as i32 * shares as i32 * eta
}
