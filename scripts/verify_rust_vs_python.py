#!/usr/bin/env python3
"""
Cross-check key Rust Gaussian components against an independent Python computation.

What this verifies:
1) The Gaussian sampler output (σ=8) has mean/variance close to the theoretical
   1D discrete Gaussian D_σ over Z (computed with mpmath).
2) The Gaussian rejection accept probability matches the formula and empirical
   acceptance rates (float exp and CT path).

Run:
  .venv/bin/python scripts/verify_rust_vs_python.py
"""

from __future__ import annotations

import json
import math
import subprocess
from dataclasses import dataclass
from pathlib import Path

import mpmath as mp


def run_rust_vectors() -> dict:
    cmd = [
        "cargo",
        "run",
        "-p",
        "fswa_threshold",
        "--example",
        "py_audit_vectors",
        "--features",
        "gaussian-ct",
        "-q",
    ]
    out = subprocess.check_output(cmd, cwd=Path(__file__).resolve().parents[1])
    return json.loads(out.decode("utf-8"))


def discrete_gaussian_stats(sigma: mp.mpf, prec_bits: int = 200) -> tuple[mp.mpf, mp.mpf]:
    mp.mp.prec = int(prec_bits)
    sigma = mp.mpf(sigma)
    inv_two_sigma2 = mp.mpf("1.0") / (2 * sigma * sigma)

    # Truncate at K where exp(-K^2/(2σ^2)) << eps.
    # For σ=8, K=256 is plenty.
    K = 256
    weights = [mp.e ** (-(k * k) * inv_two_sigma2) for k in range(-K, K + 1)]
    Z = mp.fsum(weights)
    mean = mp.fsum([mp.mpf(k) * w for k, w in zip(range(-K, K + 1), weights)]) / Z
    var = mp.fsum([(mp.mpf(k) - mean) ** 2 * w for k, w in zip(range(-K, K + 1), weights)]) / Z
    return mean, var


def main() -> None:
    data = run_rust_vectors()

    q = int(data["q"])
    sigma = float(data["gaussian_sigma"])
    hist = {int(k): int(v) for k, v in data["gaussian_hist"].items()}
    total = sum(hist.values())

    # Empirical stats.
    mean_emp = sum(k * c for k, c in hist.items()) / total
    var_emp = sum(((k - mean_emp) ** 2) * c for k, c in hist.items()) / total

    # Theoretical stats for 1D D_σ.
    mean_th, var_th = discrete_gaussian_stats(mp.mpf(sigma), prec_bits=200)
    mean_th_f = float(mean_th)
    var_th_f = float(var_th)

    print(f"[gaussian sampler] n={total} sigma={sigma}")
    print(f"  mean_emp={mean_emp:.6f} var_emp={var_emp:.4f}")
    print(f"  mean_th ={mean_th_f:.6f} var_th ={var_th_f:.4f}")

    # Loose but stable thresholds (avoid flakiness).
    assert abs(mean_emp - mean_th_f) < 0.05
    assert abs(var_emp - var_th_f) / var_th_f < 0.10

    rej = data["rej"]
    m_rej = float(rej["m_rej"])
    delta = int(rej["delta"])
    expected_rust = float(rej["expected_p"])
    trials = int(rej["trials"])
    accepts_ct = int(rej["accepts_ct"])
    accepts_float = int(rej["accepts_float"])

    # High-precision expected p.
    mp.mp.prec = 200
    sigma_mp = mp.mpf(sigma)
    expected_py = mp.e ** (-(mp.mpf(delta) / (2 * sigma_mp * sigma_mp))) / mp.mpf(m_rej)

    rate_ct = accepts_ct / trials
    rate_float = accepts_float / trials

    print("[rej accept]")
    print(f"  delta={delta} m_rej={m_rej}")
    print(f"  expected_rust={expected_rust:.8f} expected_py={float(expected_py):.8f}")
    print(f"  rate_ct={rate_ct:.6f} rate_float={rate_float:.6f} (trials={trials})")

    assert abs(expected_rust - float(expected_py)) < 1e-12
    assert abs(rate_float - float(expected_py)) < 0.01
    assert abs(rate_ct - float(expected_py)) < 0.01

    centered = data["uniform_centered_coeffs_first16"]
    assert len(centered) == 16
    assert all(-5 <= int(x) <= 5 for x in centered)
    assert q > 0

    print("OK")


if __name__ == "__main__":
    main()

