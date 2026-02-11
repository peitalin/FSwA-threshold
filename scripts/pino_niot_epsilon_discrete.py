#!/usr/bin/env python3
"""
Pino & Niot (ePrint 2025/872) — ε computation helper (DISCRETE).

Paper (Section 4.1) defines (informally):
  ε = max_{‖v‖≤B_sc} Σ_x max( χ_z(x) - M·χ_r(x-v), 0 )

For the Table 3 instantiation, χ_r = χ_z = D_σ (discrete Gaussian) and the
acceptance test in Fig. 3 reduces to:
  accept with prob min(exp(-(‖z‖²-‖r‖²)/(2σ²)) / M, 1).

This script computes the *exact 1D discrete* quantity:
  ε_1d(v) = (1/Z) Σ_{x∈Z} max( ρσ(x) - M ρσ(x-v), 0 )
where
  ρσ(t) = exp(-t²/(2σ²)),  Z = Σ_{x∈Z} ρσ(x).

For integer v>0, the “positive region” is a half-line x ≤ ⌊t(v)⌋ where
  t(v) = v/2 - σ² ln M / v,
and ε_1d(v) can be computed via discrete Gaussian CDF values:
  ε_1d(v) = (F(k0) - M·F(k0-v)) / Z
where k0 = ⌊t(v)⌋ and F(t)=Σ_{x≤t} ρσ(x).

This is a 1D evaluation (not the full d=(k+ℓ)n dimensional sum), but it matches
the paper’s “high precision numerical computation” description once reduced to
an axis-aligned v (which is the natural worst-case direction for a product
distribution on Z^d).
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import mpmath as mp


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - (k - i)
        den *= i
    return num // den


def ceil_div(a: int, b: int) -> int:
    return (a + b - 1) // b


def shares_per_party_balanced(n_parties: int, threshold: int) -> int:
    # Table 3 footnote: balanced Recover ensures each party sums at most ceil(C(N,T-1)/T) secrets.
    return ceil_div(binom(n_parties, threshold - 1), threshold)


def phi(x: mp.mpf) -> mp.mpf:
    return mp.mpf("0.5") * (mp.mpf("1.0") + mp.erf(x / mp.sqrt(2)))


def epsilon_continuous(sigma: mp.mpf, m_rej: mp.mpf, v_norm: mp.mpf) -> mp.mpf:
    # Continuous closed-form for isotropic Gaussian (see scripts/pino_niot_epsilon.py).
    if v_norm == 0:
        return mp.mpf("0.0")
    a = v_norm / (2 * sigma)
    b = (sigma * mp.log(m_rej)) / v_norm
    eps = phi(a - b) - m_rej * phi(-a - b)
    return mp.mpf("0.0") if eps < 0 else eps


def gaussian_Z_discrete(sigma: mp.mpf) -> mp.mpf:
    # Z = Σ_{k∈Z} exp(-k²/(2σ²)).
    #
    # Use a Poisson/Jacobi transform for σ≥3 (fast), else direct summation.
    if sigma >= 3:
        q = mp.e ** (-2 * mp.pi * mp.pi * sigma * sigma)
        s = mp.mpf("1.0")
        k = 1
        while True:
            term = q ** (k * k)
            if term < mp.eps:
                break
            s += 2 * term
            k += 1
        return mp.sqrt(2 * mp.pi) * sigma * s

    s = mp.mpf("1.0")
    k = 1
    inv_two_sigma2 = mp.mpf("1.0") / (2 * sigma * sigma)
    while True:
        term = mp.e ** (-(k * k) * inv_two_sigma2)
        if term < mp.eps:
            break
        s += 2 * term
        k += 1
    return s


def gaussian_tail_sum(sigma: mp.mpf, start: int) -> mp.mpf:
    # T(A) = Σ_{k=A}∞ exp(-k²/(2σ²)) computed by recurrence.
    if start < 0:
        raise ValueError("start must be non-negative")

    inv_two_sigma2 = mp.mpf("1.0") / (2 * sigma * sigma)
    k = mp.mpf(start)

    term = mp.e ** (-(k * k) * inv_two_sigma2)
    ratio = mp.e ** (-(2 * k + 1) * inv_two_sigma2)  # term(k+1)/term(k)
    step = mp.e ** (-(mp.mpf("1.0") / (sigma * sigma)))  # ratio(k+1)/ratio(k)

    s = mp.mpf("0.0")
    # Stop once the remaining tail is below 1 ulp-ish of the partial sum at the current precision.
    for _ in range(10_000_000):
        s += term
        if term <= s * mp.eps:
            break
        term *= ratio
        ratio *= step
    return s


def gaussian_cdf_rho(sigma: mp.mpf, z: mp.mpf, t: int) -> mp.mpf:
    # F(t) = Σ_{x≤t} exp(-x²/(2σ²)).
    #
    # Use symmetry plus the one-sided tail sums we already compute:
    # - if t >= 0: F(t) = Z - Σ_{x=t+1}∞ ρσ(x)
    # - if t < 0:  F(t) = Σ_{x=-∞}^t ρσ(x) = Σ_{x=-t}∞ ρσ(x)
    if t >= 0:
        return z - gaussian_tail_sum(sigma, t + 1)
    return gaussian_tail_sum(sigma, -t)


def epsilon_discrete_1d(sigma: mp.mpf, m_rej: mp.mpf, v: int) -> mp.mpf:
    if v <= 0:
        return mp.mpf("0.0")

    # Positive region threshold t(v):
    t = (mp.mpf(v) / 2) - (sigma * sigma * mp.log(m_rej)) / mp.mpf(v)
    k0 = int(mp.floor(t))

    z = gaussian_Z_discrete(sigma)
    f_k0 = gaussian_cdf_rho(sigma, z, k0)
    f_k0v = gaussian_cdf_rho(sigma, z, k0 - v)
    num = f_k0 - m_rej * f_k0v
    if num < 0:
        num = mp.mpf("0.0")
    return num / z


def overwhelming_l2_bound(sigma: mp.mpf, dim: int, kappa: int) -> mp.mpf:
    # Laurent–Massart tail bound for χ² (Gaussian proxy), as used in our Rust verifier.
    d = mp.mpf(dim)
    t = mp.mpf(kappa) * mp.log(2)
    inside = d + 2 * mp.sqrt(d * t) + 2 * t
    return sigma * mp.sqrt(inside)


@dataclass(frozen=True)
class Table3Params:
    log_sigma: float
    p_acc: float
    q_s_bits: int
    n: int
    k: int
    l: int
    omega: int
    eta: int
    nu_b: int
    nu_w: int
    kappa: int


TABLE3 = {
    "qs64": Table3Params(
        log_sigma=15.7,
        p_acc=0.25,
        q_s_bits=64,
        n=256,
        k=4,
        l=4,
        omega=60,
        eta=1,
        nu_b=2,
        nu_w=13,
        kappa=128,
    ),
    "qs40": Table3Params(
        log_sigma=14.3,
        p_acc=0.0625,
        q_s_bits=40,
        n=256,
        k=4,
        l=4,
        omega=60,
        eta=1,
        nu_b=6,
        nu_w=15,
        kappa=128,
    ),
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-parties", type=int, default=8)
    ap.add_argument("--min-threshold", type=int, default=2)
    ap.add_argument("--max-threshold", type=int, default=8)
    ap.add_argument("--prec-bits", type=int, default=200)
    ap.add_argument("--out", type=Path, default=Path("docs/audit/table3_epsilon_discrete.json"))
    args = ap.parse_args()

    if args.n_parties < 1 or args.n_parties > 8:
        raise SystemExit("expected 1 <= N <= 8")
    if args.min_threshold < 1 or args.max_threshold < args.min_threshold:
        raise SystemExit("invalid threshold range")

    mp.mp.prec = int(args.prec_bits)

    out: dict[str, object] = {
        "meta": {
            "paper": "pino_and_niot_2025.pdf",
            "section": "4.1 (Gaussians) / Fig. 3 (Rej)",
            "method": "discrete_1d_exact_high_precision",
            "prec_bits": args.prec_bits,
            "n_parties": args.n_parties,
            "threshold_range": [args.min_threshold, args.max_threshold],
            "note": (
                "This script computes the exact 1D discrete ε_1d(v) for χ_r=χ_z=D_σ using "
                "high-precision arithmetic and tail recurrences. It is not a full d-dimensional "
                "evaluation (d=(k+ℓ)n), but it matches the paper’s Section 4.1 description once "
                "reduced to an axis-aligned v for a product distribution."
            ),
        }
    }

    for name, p in TABLE3.items():
        sigma = mp.power(2, mp.mpf(p.log_sigma))
        q_s = mp.power(2, mp.mpf(p.q_s_bits))
        entry: dict[str, object] = {"params": asdict(p), "thresholds": {}}

        d_secret = (p.k + p.l) * p.n
        for t in range(args.min_threshold, args.max_threshold + 1):
            if t > args.n_parties:
                continue

            m = mp.power(mp.mpf(1) / mp.mpf(p.p_acc), mp.mpf(1) / mp.mpf(t))
            shares = shares_per_party_balanced(args.n_parties, t)

            # χ_sk = U([-η,η]) ⇒ Var = η^2/3. Sum of `shares` secrets ⇒ Var = shares * η^2/3.
            sigma_s = mp.mpf(p.eta) * mp.sqrt(mp.mpf(shares) / 3)
            b_s = overwhelming_l2_bound(sigma_s, d_secret, p.kappa)

            # Table 3 note: for Gaussian instantiation they use a heuristic operator norm bound.
            b_c = mp.sqrt(mp.mpf(p.omega))
            b_sc = b_c * b_s

            v = int(mp.ceil(b_sc))
            eps_d = epsilon_discrete_1d(sigma, m, v)
            eps_c = epsilon_continuous(sigma, m, b_sc)

            entry["thresholds"][str(t)] = {
                "shares_per_party": int(shares),
                "M_per_party": str(m),
                "B_s": str(b_s),
                "B_c": str(b_c),
                "B_sc": str(b_sc),
                "v_used": int(v),
                "epsilon_discrete_1d": str(eps_d),
                "epsilon_continuous": str(eps_c),
                "one_over_Qs": str(mp.mpf(1) / q_s),
                "eps_discrete_leq_one_over_Qs": bool(eps_d <= (mp.mpf(1) / q_s)),
            }

        out[name] = entry

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
