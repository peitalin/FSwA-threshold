use fswa_threshold::params::UNIFORM_TABLE4;
use fswa_threshold::rejection::accept_gaussian;
#[cfg(feature = "gaussian-ct")]
use fswa_threshold::rejection::accept_gaussian_ct;
use fswa_threshold::ring::{center_u32, mod_signed_i64, Poly};
#[cfg(not(feature = "gaussian-ct"))]
use fswa_threshold::sampling::sample_gaussian_poly;
#[cfg(feature = "gaussian-ct")]
use fswa_threshold::sampling::sample_gaussian_poly_ct;
use fswa_threshold::sampling::{sample_uniform_poly, SeededRng};

fn main() {
    let q = UNIFORM_TABLE4.q;

    // 1) Gaussian sampler histogram for σ=8 (moderate, testable by brute-force in Python).
    let sigma = 8.0f64;
    let mut rng = SeededRng::from_seed([7u8; 32]);
    let polys = 256usize; // 256 polys * 256 coeffs = 65,536 samples.
    let mut hist = std::collections::BTreeMap::<i32, u32>::new();
    for _ in 0..polys {
        let p = {
            #[cfg(feature = "gaussian-ct")]
            {
                sample_gaussian_poly_ct(&mut rng, q, sigma).expect("gaussian ct sample")
            }
            #[cfg(not(feature = "gaussian-ct"))]
            {
                sample_gaussian_poly(&mut rng, q, sigma).expect("gaussian sample")
            }
        };
        for &c in p.coeffs.iter() {
            let v = center_u32(c, q);
            *hist.entry(v).or_default() += 1;
        }
    }

    // 2) Gaussian Rej accept rate check (fixed r,z with known Δ).
    let m_rej = 2.0f64;
    let mut pr = Poly::zero();
    let mut pz = Poly::zero();
    pr.coeffs[0] = mod_signed_i64(10, q);
    pz.coeffs[0] = mod_signed_i64(13, q);
    let r = vec![pr];
    let z = vec![pz];
    let delta = (13i64 * 13i64) - (10i64 * 10i64);
    let expected_p = (-(delta as f64) / (2.0 * sigma * sigma)).exp() / m_rej;

    let trials = 50_000usize;
    let mut rng_ct = SeededRng::from_seed([9u8; 32]);
    let mut rng_float = SeededRng::from_seed([9u8; 32]);
    let mut accepts_ct = 0u32;
    let mut accepts_float = 0u32;
    for _ in 0..trials {
        #[cfg(feature = "gaussian-ct")]
        if accept_gaussian_ct(&r, &z, q, sigma, m_rej, &mut rng_ct) {
            accepts_ct += 1;
        }
        if accept_gaussian(&r, &z, q, sigma, m_rej, &mut rng_float) {
            accepts_float += 1;
        }
    }

    // 3) A tiny “mod q” sanity: ensure centered coefficients are round-trippable via sampling.
    let mut rng_u = SeededRng::from_seed([17u8; 32]);
    let u_poly = sample_uniform_poly(&mut rng_u, q, -5, 5).expect("uniform poly");
    let u_centered: Vec<i32> = u_poly.coeffs.iter().map(|&c| center_u32(c, q)).collect();

    let out = serde_json::json!({
        "q": q,
        "gaussian_sigma": sigma,
        "gaussian_hist": hist,
        "rej": {
            "m_rej": m_rej,
            "delta": delta,
            "expected_p": expected_p,
            "trials": trials,
            "accepts_ct": accepts_ct,
            "accepts_float": accepts_float,
        },
        "uniform_centered_coeffs_first16": &u_centered[..16],
    });

    println!("{}", serde_json::to_string_pretty(&out).expect("json"));
}
