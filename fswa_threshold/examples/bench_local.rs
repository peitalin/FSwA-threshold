use fswa_threshold::params::UNIFORM_TABLE4;
use fswa_threshold::protocol::sign_with_parallel_attempts_result;
use fswa_threshold::rss::keygen;
use fswa_threshold::sampling::SeededRng;
use fswa_threshold::verify::verify;

use std::time::Instant;

fn main() {
    let params = UNIFORM_TABLE4;
    let iterations: usize = std::env::var("ITER")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(50);
    let attempts_per_batch: usize = std::env::var("BATCH")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(8);

    run_case(
        "2P (N=2,T=2)",
        params,
        2,
        2,
        vec![0, 1],
        iterations,
        attempts_per_batch,
    );
    run_case(
        "3P (N=3,T=2 act={0,2})",
        params,
        3,
        2,
        vec![0, 2],
        iterations,
        attempts_per_batch,
    );
}

fn run_case(
    label: &str,
    params: fswa_threshold::params::Params,
    n_parties: usize,
    threshold: usize,
    act: Vec<usize>,
    iterations: usize,
    attempts_per_batch: usize,
) {
    let mut rng = SeededRng::from_seed([9u8; 32]);
    let t0 = Instant::now();
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).expect("keygen");
    let keygen_dur = t0.elapsed();

    let mut total_attempts = 0usize;
    let mut total_batches = 0usize;
    let t1 = Instant::now();
    for i in 0..iterations {
        let msg = format!("{label}: msg {i}");
        let res = sign_with_parallel_attempts_result(
            params,
            n_parties,
            threshold,
            &vk,
            &party_keys,
            &act,
            msg.as_bytes(),
            &mut rng,
            256,
            attempts_per_batch,
        )
        .expect("sign");

        let ok = verify(
            params,
            n_parties,
            threshold,
            &vk,
            msg.as_bytes(),
            &res.signature,
        )
        .expect("verify");
        assert!(ok);

        total_attempts += res.attempts;
        total_batches += res.batches;
    }
    let sign_dur = t1.elapsed();

    let avg_attempts = total_attempts as f64 / iterations as f64;
    let avg_batches = total_batches as f64 / iterations as f64;
    let avg_ms = (sign_dur.as_secs_f64() * 1000.0) / iterations as f64;

    println!("{label}");
    println!("  keygen: {:.2} ms", keygen_dur.as_secs_f64() * 1000.0);
    println!(
        "  sign+verify: {:.2} ms/op (avg_attempts={:.2} avg_batches={:.2} batch_size={attempts_per_batch})",
        avg_ms, avg_attempts, avg_batches
    );
}
