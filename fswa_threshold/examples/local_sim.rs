use fswa_threshold::params::UNIFORM_TABLE4;
use fswa_threshold::protocol::sign_with_retries_result;
use fswa_threshold::rss::keygen;
use fswa_threshold::sampling::SeededRng;
use fswa_threshold::verify::verify;

fn main() {
    let params = UNIFORM_TABLE4;
    let n_parties = 2usize;
    let threshold = 2usize;
    let act = vec![0usize, 1usize];

    let mut rng = SeededRng::from_seed([1u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).expect("keygen");

    let msg = b"local-sim";
    let res = sign_with_retries_result(
        params,
        n_parties,
        threshold,
        &vk,
        &party_keys,
        &act,
        msg,
        &mut rng,
        256,
    )
    .expect("sign");

    let ok = verify(params, n_parties, threshold, &vk, msg, &res.signature).expect("verify");
    println!("ok={ok} attempts={} q={}", res.attempts, params.q);
}
