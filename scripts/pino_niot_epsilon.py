#!/usr/bin/env python3
"""
Pino & Niot (ePrint 2025/872) — ε computation helper (Table 3 / Section 4.1).

The paper computes ε with high precision (mpmath, ~200 bits) and enforces ε ≤ 1/Q_s.

This script implements a *closed-form continuous Gaussian* analogue of the paper’s ε
definition for Fig. 3 (Rej) in the χ_r = χ_z = D_σ case:

  ε(v) = ∫_{A(v)} (f(x) - M f(x-v)) dx

where f is the (continuous) isotropic Gaussian density and
  A(v) = { x : f(x) > M f(x-v) }.

For isotropic Gaussians, A(v) is a half-space and ε depends only on ‖v‖. The integral
reduces to a 1D normal CDF difference:

  let a = ‖v‖/(2σ), b = (σ ln M)/‖v‖
  ε = Φ(a - b) - M Φ(-a - b)

This is *not* the exact discrete computation from the paper; it is an audit-oriented
sanity check that tends to be close in the large-σ regime of Table 3.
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
    # Paper (Table 3 footnote): a balanced Recover assignment yields at most
    # ceil(C(N, T-1)/T) shares per party (for |act|=T).
    return ceil_div(binom(n_parties, threshold - 1), threshold)


def phi(x: mp.mpf) -> mp.mpf:
    return mp.mpf("0.5") * (mp.mpf("1.0") + mp.erf(x / mp.sqrt(2)))


def epsilon_continuous(sigma: mp.mpf, m_rej: mp.mpf, v_norm: mp.mpf) -> mp.mpf:
    if v_norm == 0:
        return mp.mpf("0.0")
    a = v_norm / (2 * sigma)
    b = (sigma * mp.log(m_rej)) / v_norm
    eps = phi(a - b) - m_rej * phi(-a - b)
    if eps < 0:
        return mp.mpf("0.0")
    return eps


def overwhelming_l2_bound(sigma: mp.mpf, dim: int, kappa: int) -> mp.mpf:
    # Laurent–Massart tail bound for χ² (Gaussian proxy):
    # P(‖X‖₂ ≥ σ √(d + 2√(d t) + 2t)) ≤ exp(-t).
    # Choose t = κ ln 2 to target ≈ 2^{-κ}.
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
        omega=60,  # paper does not restate ω in Table 3; matches our Rust params.
        eta=1,  # χ_sk = U([-1,1])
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
    ap.add_argument("--out", type=Path, default=Path("docs/audit/table3_epsilon.json"))
    args = ap.parse_args()

    if args.min_threshold < 1 or args.max_threshold < args.min_threshold:
        raise SystemExit("invalid threshold range")
    if args.n_parties < 1 or args.n_parties > 8:
        raise SystemExit("expected 1 <= N <= 8 for this scheme")

    mp.mp.prec = int(args.prec_bits)

    out: dict[str, object] = {
        "meta": {
            "paper": "pino_and_niot_2025.pdf",
            "section": "4.1 (Gaussians) / Fig. 3 (Rej)",
            "method": "continuous_closed_form",
            "prec_bits": args.prec_bits,
            "n_parties": args.n_parties,
            "threshold_range": [args.min_threshold, args.max_threshold],
            "note": (
                "This script uses a continuous-Gaussian closed form; it is not the exact "
                "discrete sum that the paper computes with mpmath, but is a useful sanity check "
                "in the large-σ regime."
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

            # Paper notes a heuristic operator norm bound B_c ≈ √ω for Gaussian parameter selection.
            b_c = mp.sqrt(mp.mpf(p.omega))
            b_sc = b_c * b_s

            eps = epsilon_continuous(sigma, m, b_sc)
            entry["thresholds"][str(t)] = {
                "shares_per_party": int(shares),
                "M_per_party": str(m),
                "B_s": str(b_s),
                "B_c": str(b_c),
                "B_sc": str(b_sc),
                "epsilon": str(eps),
                "one_over_Qs": str(mp.mpf(1) / q_s),
                "epsilon_leq_one_over_Qs": bool(eps <= (mp.mpf(1) / q_s)),
            }

        out[name] = entry

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()

