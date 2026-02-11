#![cfg(feature = "net-tokio")]

use fswa_threshold::net_tokio::{serve_2p_responder, sign_2p_initiator};
use fswa_threshold::params::UNIFORM_TABLE4;
use fswa_threshold::rss::keygen;
use fswa_threshold::sampling::SeededRng;
use fswa_threshold::verify::verify;

use tokio::net::{TcpListener, TcpStream};
use tokio::time::{timeout, Duration};

#[tokio::test(flavor = "current_thread")]
async fn e2e_tcp_2p_sign_and_verify() {
    let params = UNIFORM_TABLE4;
    let n_parties = 2usize;
    let threshold = 2usize;

    // setup: generating key shares (in production this is done once and the
    // resulting party shares are provisioned to the client/server)
    let mut rng = SeededRng::from_seed([9u8; 32]);
    let (vk, party_keys) = keygen(params, n_parties, threshold, &mut rng).expect("keygen");

    // server: listen for a single signing session
    let listener = TcpListener::bind("127.0.0.1:0").await.expect("bind");
    let addr = listener.local_addr().expect("local_addr");

    let params_srv = params;
    let vk_srv = vk.clone();
    let sk_srv = party_keys[1].clone();
    let server = tokio::spawn(async move {
        let (mut socket, _) = listener.accept().await.expect("accept");
        let mut rng_srv = SeededRng::from_seed([1u8; 32]);
        // server: participate in the 3-round threshold signing protocol as the responder
        serve_2p_responder(params_srv, vk_srv, sk_srv, &mut socket, &mut rng_srv)
            .await
            .expect("serve");
    });

    // client: connect and run the initiator side of signing
    let mut socket = timeout(Duration::from_secs(2), TcpStream::connect(addr))
        .await
        .expect("connect timeout")
        .expect("connect");
    let msg = b"e2e-tcp-2p";
    let mut rng_cli = SeededRng::from_seed([2u8; 32]);
    // client: run signing (may internally retry/restart until an attempt is accepted)
    let sig = timeout(
        Duration::from_secs(20),
        sign_2p_initiator(
            params,
            vk.clone(),
            party_keys[0].clone(),
            &mut socket,
            msg,
            &mut rng_cli,
            64,
            8,
        ),
    )
    .await
    .expect("sign timeout")
    .expect("sign");

    drop(socket);
    timeout(Duration::from_secs(5), server)
        .await
        .expect("server timeout")
        .expect("server task");

    // verifier: check the final combined signature
    assert!(verify(params, n_parties, threshold, &vk, msg, &sig).expect("verify"));
}
