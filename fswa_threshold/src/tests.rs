use crate::encoding::{
    decode_signature, decode_verification_key, encode_signature, encode_verification_key,
};
use crate::expand_a::expand_a;
use crate::linalg::{apply_a, round_vec};
use crate::params::{ceil_div_u64, UNIFORM_TABLE4};
#[cfg(feature = "gaussian")]
use crate::params::{GAUSSIAN_TABLE3_QS40, GAUSSIAN_TABLE3_QS64};
use crate::protocol::{sign_with_parallel_attempts_result, sign_with_retries_result};
use crate::rss::{all_share_ids, keygen, recover};
use crate::sampling::SeededRng;
use crate::verify::verify;
use crate::{ring::Poly, ring::PolyVec};

use std::collections::BTreeMap;

#[test]
fn expand_a_is_deterministic() {
    let params = UNIFORM_TABLE4;
    let seed = [42u8; 32];
    let a1 = expand_a(&seed, params).unwrap();
    let a2 = expand_a(&seed, params).unwrap();
    assert_eq!(a1, a2);
}

#[test]
fn keygen_vk_b_matches_rounded_a_times_secret() {
    let params = UNIFORM_TABLE4;
    let n_parties = 3usize;
    let threshold = 2usize;

    let mut rng = SeededRng::from_seed([7u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let bar_a = expand_a(&vk.seed, params).unwrap();

    let mut unique: BTreeMap<u8, PolyVec> = BTreeMap::new();
    for pk in party_keys.iter() {
        for (share_id, share_vec) in pk.shares.iter() {
            unique.entry(*share_id).or_insert_with(|| share_vec.clone());
        }
    }

    let expected_shares = all_share_ids(n_parties, threshold).len();
    assert_eq!(unique.len(), expected_shares);

    let mut s_total = vec![Poly::zero(); params.k + params.l];
    for share_vec in unique.values() {
        for i in 0..s_total.len() {
            s_total[i] = s_total[i].add_mod(&share_vec[i], params.q);
        }
    }

    let b_full = apply_a(&bar_a, &s_total, params.k, params.l, params.q);
    let b = round_vec(&b_full, params.q, params.nu_b);
    assert_eq!(b, vk.b);
}

#[test]
fn recover_assigns_each_share_exactly_once() {
    let n_parties = 5usize;
    let threshold = 3usize;
    let act = vec![0usize, 2usize, 4usize];

    let m = recover(&act, n_parties, threshold).unwrap();
    let share_ids = all_share_ids(n_parties, threshold);
    let mut seen = BTreeMap::<u8, usize>::new();
    for (party_id, ids) in m.iter().enumerate() {
        for &id in ids {
            if !act.contains(&party_id) {
                panic!("assigned share to non-active party");
            }
            *seen.entry(id).or_default() += 1;
        }
    }
    for share_id in share_ids {
        let count = *seen.get(&share_id).unwrap_or(&0);
        assert_eq!(count, 1);
    }
}

#[test]
fn recover_is_balanced_for_all_configs_up_to_8() {
    // The paper notes a balanced Recover assignment where each active party sums at most
    // ceil(C(N, T-1) / T) shares (for |act| = T).
    for n_parties in 1usize..=8 {
        for threshold in 1usize..=n_parties {
            let share_ids = all_share_ids(n_parties, threshold);
            let cap = ceil_div_u64(share_ids.len() as u64, threshold as u64) as usize;

            // Enumerate all act sets of size threshold.
            let mut act = Vec::with_capacity(threshold);
            fn rec(
                n: usize,
                k: usize,
                start: usize,
                act: &mut Vec<usize>,
                out: &mut Vec<Vec<usize>>,
            ) {
                if act.len() == k {
                    out.push(act.clone());
                    return;
                }
                for i in start..n {
                    act.push(i);
                    rec(n, k, i + 1, act, out);
                    act.pop();
                }
            }
            let mut acts = Vec::new();
            rec(n_parties, threshold, 0, &mut act, &mut acts);

            for act in acts {
                let m = recover(&act, n_parties, threshold).unwrap();
                for &party_id in act.iter() {
                    assert!(
                        m[party_id].len() <= cap,
                        "n={}, t={}, act={:?}, party={} got {} shares (cap={})",
                        n_parties,
                        threshold,
                        act,
                        party_id,
                        m[party_id].len(),
                        cap
                    );
                }
            }
        }
    }
}

#[test]
fn sign_and_verify_2p() {
    let params = UNIFORM_TABLE4;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([9u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let msg = b"hello threshold";
    let res = sign_with_retries_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        64,
    )
    .unwrap();

    assert!(res.attempts >= 1);
    assert!(verify(params, n_parties, threshold, &vk, msg, &res.signature).unwrap());
}

#[test]
fn sign_and_verify_3p_threshold2() {
    let params = UNIFORM_TABLE4;
    let n_parties = 3usize;
    let threshold = 2usize;
    let act = vec![0usize, 2usize];

    let mut rng = SeededRng::from_seed([11u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let msg = b"3p-threshold2";
    let res = sign_with_retries_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        128,
    )
    .unwrap();

    assert!(verify(params, n_parties, threshold, &vk, msg, &res.signature).unwrap());
}

#[test]
fn sign_and_verify_parallel_attempts_2p() {
    let params = UNIFORM_TABLE4;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([21u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let msg = b"parallel-attempts";
    let res = sign_with_parallel_attempts_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        64,
        8,
    )
    .unwrap();

    assert!(res.attempts >= 1);
    assert!(res.batches >= 1);
    assert_eq!(res.attempts_per_batch, 8);
    assert!(verify(params, n_parties, threshold, &vk, msg, &res.signature).unwrap());
}

#[cfg(feature = "gaussian")]
#[test]
fn sign_and_verify_2p_gaussian_table3_qs64() {
    let params = GAUSSIAN_TABLE3_QS64;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([41u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let msg = b"gaussian-qs64";
    let res = sign_with_retries_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        128,
    )
    .unwrap();

    assert!(res.attempts >= 1);
    assert!(verify(params, n_parties, threshold, &vk, msg, &res.signature).unwrap());
}

#[cfg(feature = "gaussian")]
#[test]
fn sign_and_verify_2p_gaussian_table3_qs40() {
    let params = GAUSSIAN_TABLE3_QS40;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([51u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let msg = b"gaussian-qs40";
    let res = sign_with_parallel_attempts_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        128,
        8,
    )
    .unwrap();

    assert!(res.attempts >= 1);
    assert!(verify(params, n_parties, threshold, &vk, msg, &res.signature).unwrap());
}

#[cfg(feature = "gaussian")]
#[test]
fn gaussian_sampler_sanity_mean_and_variance() {
    // Sanity-check the discrete Gaussian sampler used for Table 3:
    // (FACCT-style base-2 rejection + correction to target σ)
    // mean should be ~0 and variance should be close to σ² for moderate σ.
    let sigma = 8.0f64;
    let q = crate::params::UNIFORM_TABLE4.q;
    let mut rng = SeededRng::from_seed([99u8; 32]);

    let polys = 200usize;
    let mut sum = 0i64;
    let mut sum_sq = 0i128;
    let mut count = 0i64;
    for _ in 0..polys {
        let p = {
            #[cfg(feature = "gaussian-ct")]
            {
                crate::sampling::sample_gaussian_poly_ct(&mut rng, q, sigma).unwrap()
            }
            #[cfg(not(feature = "gaussian-ct"))]
            {
                crate::sampling::sample_gaussian_poly(&mut rng, q, sigma).unwrap()
            }
        };
        for &c in p.coeffs.iter() {
            let v = crate::ring::center_u32(c, q) as i64;
            sum += v;
            sum_sq += (v as i128) * (v as i128);
            count += 1;
        }
    }

    let mean = (sum as f64) / (count as f64);
    let var = (sum_sq as f64) / (count as f64) - mean * mean;
    let target = sigma * sigma;

    assert!(mean.abs() < 0.2, "mean={mean}");
    assert!(
        (var - target).abs() / target < 0.1,
        "var={var} target={target}"
    );
}

#[cfg(feature = "gaussian-ct")]
#[test]
fn gaussian_ct_accept_rate_matches_float_reference() {
    use crate::ring::mod_signed_i64;
    use crate::ring::Poly;

    // Construct small norm vectors so acceptance probability is neither ~0 nor ~1.
    let q = UNIFORM_TABLE4.q;
    let sigma = 8.0f64;
    let m_rej = 2.0f64;

    let mut pr = Poly::zero();
    let mut pz = Poly::zero();
    // r has one coefficient = 10
    pr.coeffs[0] = mod_signed_i64(10, q);
    // z has one coefficient = 13
    pz.coeffs[0] = mod_signed_i64(13, q);

    let r = vec![pr];
    let z = vec![pz];

    let delta = (13i64 * 13i64) - (10i64 * 10i64);
    let expected = (-(delta as f64) / (2.0 * sigma * sigma)).exp() / m_rej;

    let trials = 50_000usize;
    let mut rng = SeededRng::from_seed([123u8; 32]);
    let mut accepts = 0usize;
    for _ in 0..trials {
        if crate::rejection::accept_gaussian_ct(&r, &z, q, sigma, m_rej, &mut rng) {
            accepts += 1;
        }
    }
    let rate = (accepts as f64) / (trials as f64);

    // Binomial σ for p≈0.3 with 50k trials is ~0.002. Use a generous margin.
    assert!(
        (rate - expected).abs() < 0.01,
        "rate={rate} expected={expected}"
    );
}

#[test]
fn encoding_roundtrip_vk_and_sig() {
    let params = UNIFORM_TABLE4;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([31u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).unwrap();

    let vk_bytes = encode_verification_key(params, &vk);
    let vk2 = decode_verification_key(params, &vk_bytes).unwrap();
    assert_eq!(vk.seed, vk2.seed);
    assert_eq!(vk.b, vk2.b);

    let msg = b"encoding-roundtrip";
    let res = sign_with_parallel_attempts_result(
        params,
        n_parties,
        threshold,
        &vk2,
        &party_keys,
        &act,
        msg,
        &mut rng,
        64,
        8,
    )
    .unwrap();

    let sig_bytes = encode_signature(params, &res.signature);
    let sig2 = decode_signature(params, &sig_bytes).unwrap();
    assert!(verify(params, n_parties, threshold, &vk2, msg, &sig2).unwrap());
}

#[cfg(feature = "ntt-concrete")]
#[test]
fn ntt_mul_matches_naive() {
    // Ensure the concrete-ntt backend supports all parameter-set moduli we ship.
    use concrete_ntt::prime32::Plan;

    let param_sets = [
        UNIFORM_TABLE4,
        crate::params::GAUSSIAN_TABLE3_QS64,
        crate::params::GAUSSIAN_TABLE3_QS40,
    ];
    for (idx, params) in param_sets.into_iter().enumerate() {
        assert!(
            Plan::try_new(crate::ring::N, params.q).is_some(),
            "NTT plan unsupported for q={} (idx={})",
            params.q,
            idx
        );

        let mut seed = [13u8; 32];
        seed[0] = seed[0].wrapping_add(idx as u8);
        let mut rng = SeededRng::from_seed(seed);
        let a =
            crate::sampling::sample_uniform_poly(&mut rng, params.q, -(1 << 20), 1 << 20).unwrap();
        let b =
            crate::sampling::sample_uniform_poly(&mut rng, params.q, -(1 << 20), 1 << 20).unwrap();

        let prod_ntt = a.mul_mod(&b, params.q);
        let prod_naive = a.mul_naive(&b, params.q);
        assert_eq!(prod_ntt, prod_naive);
    }
}
