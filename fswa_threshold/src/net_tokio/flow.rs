use super::codec::{
    decode_batch_start, decode_round1, decode_round2, decode_round3, encode_batch_start,
    encode_round1, encode_round2, encode_round3,
};
use super::frame::{read_frame, write_frame};
use crate::error::{PinoNiotError, Result};
use crate::params::Params;
use crate::protocol::{AttemptId, SessionId, Signer};
use crate::sampling::SeededRng;
use crate::types::{PartySecretKey, Signature, VerificationKey};
use crate::verify::combine;
use tokio::io::{AsyncRead, AsyncWrite};

pub async fn sign_2p_initiator<S: AsyncRead + AsyncWrite + Unpin>(
    params: Params,
    vk: VerificationKey,
    sk: PartySecretKey,
    io: &mut S,
    msg: &[u8],
    rng: &mut SeededRng,
    max_attempts: usize,
    attempts_per_batch: usize,
) -> Result<Signature> {
    // client: initiator side of the 2-party, 3-round signing protocol over an async transport.
    if sk.id > 1 {
        return Err(PinoNiotError::InvalidParameter(
            "2P requires party id 0 or 1",
        ));
    }
    if max_attempts == 0 {
        return Err(PinoNiotError::InvalidParameter(
            "max_attempts must be non-zero",
        ));
    }
    if attempts_per_batch == 0 {
        return Err(PinoNiotError::InvalidParameter(
            "attempts_per_batch must be non-zero",
        ));
    }

    let session_id = sample_session_id(rng);
    let act = [0usize, 1usize];
    let mut signer = Signer::new(params, 2, 2, vk.clone(), sk)?;

    let mut attempt_base = 0usize;
    while attempt_base < max_attempts {
        let batch_len = (max_attempts - attempt_base).min(attempts_per_batch);
        // client -> server: start a batch (session_id, attempt range, msg)
        write_frame(
            io,
            &encode_batch_start(session_id, attempt_base as u64, batch_len as u16, msg),
        )
        .await?;

        let mut pm1_local = Vec::with_capacity(batch_len);
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            // client: round 1 local commitment
            let m1 = signer.share_sign1(session_id, attempt_id, rng)?;
            // client -> server: round 1 commitment hash
            write_frame(io, &encode_round1(&m1)).await?;
            pm1_local.push(m1);
        }

        let mut pm1_remote = vec![None; batch_len];
        for _ in 0..batch_len {
            // client <- server: round 1 commitment hash
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let m1 = decode_round1(&frame)?;
            if m1.session_id != session_id {
                return Err(PinoNiotError::InvalidWire("session_id mismatch"));
            }
            let idx = (m1.attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
            pm1_remote[idx] = Some(m1);
        }

        let mut pm2_local = Vec::with_capacity(batch_len);
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            let pm1 = vec![
                pm1_local[i].clone(),
                pm1_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round1"))?,
            ];
            // client: round 2 local reveal (w_i share)
            let m2 = signer.share_sign2(session_id, attempt_id, &act, msg, &pm1)?;
            // client -> server: round 2 reveal (w_i share)
            write_frame(io, &encode_round2(params, &m2)).await?;
            pm2_local.push(m2);
        }

        let mut pm2_remote = vec![None; batch_len];
        for _ in 0..batch_len {
            // client <- server: round 2 reveal (w_i share)
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let m2 = decode_round2(params, &frame)?;
            if m2.session_id != session_id {
                return Err(PinoNiotError::InvalidWire("session_id mismatch"));
            }
            let idx = (m2.attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
            pm2_remote[idx] = Some(m2);
        }

        let mut pm3_local = Vec::with_capacity(batch_len);
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            let pm1 = vec![
                pm1_local[i].clone(),
                pm1_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round1"))?,
            ];
            let pm2 = vec![
                pm2_local[i].clone(),
                pm2_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round2"))?,
            ];
            // client: round 3 partial signature share (z1) and local reject/accept decision
            let m3 = signer.share_sign3(session_id, attempt_id, &pm1, &pm2, rng)?;
            // client -> server: round 3 partial signature share (or reject flag)
            write_frame(
                io,
                &encode_round3(params, session_id, attempt_id, signer.sk.id, &m3),
            )
            .await?;
            pm3_local.push(m3);
        }

        let mut pm3_remote = vec![None; batch_len];
        for _ in 0..batch_len {
            // client <- server: round 3 partial signature share (or reject flag)
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let (session_id2, attempt_id, party_id, z1) = decode_round3(params, &frame)?;
            if session_id2 != session_id {
                return Err(PinoNiotError::InvalidWire("session_id mismatch"));
            }
            let idx = (attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
            if party_id != (1usize.saturating_sub(signer.sk.id)) {
                return Err(PinoNiotError::InvalidWire("unexpected party id"));
            }
            pm3_remote[idx] = Some(z1);
        }

        for i in 0..batch_len {
            let z1_local = match pm3_local[i].as_ref() {
                Some(m) => m.z1.clone(),
                None => continue,
            };
            let z1_remote = match pm3_remote[i].as_ref() {
                Some(Some(z)) => z.clone(),
                _ => continue,
            };

            // client: reconstruct/verify attempt and output combined signature
            let w0 = if signer.sk.id == 0 {
                pm2_local[i].w_i.clone()
            } else {
                pm2_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round2"))?
                    .w_i
            };
            let w1 = if signer.sk.id == 0 {
                pm2_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round2"))?
                    .w_i
            } else {
                pm2_local[i].w_i.clone()
            };
            let z0 = if signer.sk.id == 0 {
                z1_local.clone()
            } else {
                z1_remote.clone()
            };
            let z1 = if signer.sk.id == 0 {
                z1_remote.clone()
            } else {
                z1_local.clone()
            };

            let w_shares = vec![(0usize, w0), (1usize, w1)];
            let z1_shares = vec![(0usize, z0), (1usize, z1)];
            signer.clear_attempts();
            return combine(params, &vk, &act, msg, &w_shares, &z1_shares);
        }

        signer.clear_attempts();
        attempt_base += batch_len;
    }

    Err(PinoNiotError::ProtocolInvariant(
        "exceeded max_attempts without acceptance",
    ))
}

pub async fn serve_2p_responder<S: AsyncRead + AsyncWrite + Unpin>(
    params: Params,
    vk: VerificationKey,
    sk: PartySecretKey,
    io: &mut S,
    rng: &mut SeededRng,
) -> Result<()> {
    // server: responder side of the 2-party, 3-round signing protocol over an async transport.
    if sk.id > 1 {
        return Err(PinoNiotError::InvalidParameter(
            "2P requires party id 0 or 1",
        ));
    }

    let act = [0usize, 1usize];
    let mut signer = Signer::new(params, 2, 2, vk, sk)?;

    loop {
        // server <- client: start a batch (session_id, attempt range, msg)
        let frame = match read_frame(io).await? {
            Some(f) => f,
            None => return Ok(()),
        };
        let (session_id, attempt_base, batch_len, msg) = decode_batch_start(&frame)?;
        let attempt_base = attempt_base as usize;
        let batch_len = batch_len as usize;

        let mut pm1_remote = vec![None; batch_len];
        let mut pm1_local = Vec::with_capacity(batch_len);
        for _ in 0..batch_len {
            // server <- client: round 1 commitment hash
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let m1 = decode_round1(&frame)?;
            let idx = (m1.attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
            pm1_remote[idx] = Some(m1);
        }
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            // server: round 1 local commitment
            let m1 = signer.share_sign1(session_id, attempt_id, rng)?;
            // server -> client: round 1 commitment hash
            write_frame(io, &encode_round1(&m1)).await?;
            pm1_local.push(m1);
        }

        let mut pm2_remote = vec![None; batch_len];
        let mut pm2_local = Vec::with_capacity(batch_len);
        for _ in 0..batch_len {
            // server <- client: round 2 reveal (w_i share)
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let m2 = decode_round2(params, &frame)?;
            let idx = (m2.attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
            pm2_remote[idx] = Some(m2);
        }
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            let pm1 = vec![
                pm1_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round1"))?,
                pm1_local[i].clone(),
            ];
            // server: round 2 local reveal (w_i share)
            let m2 = signer.share_sign2(session_id, attempt_id, &act, &msg, &pm1)?;
            // server -> client: round 2 reveal (w_i share)
            write_frame(io, &encode_round2(params, &m2)).await?;
            pm2_local.push(m2);
        }

        for _ in 0..batch_len {
            // server <- client: round 3 partial signature share (or reject flag)
            let frame = read_frame(io)
                .await?
                .ok_or(PinoNiotError::InvalidWire("unexpected EOF"))?;
            let (_session_id2, attempt_id, _party_id, _z1) = decode_round3(params, &frame)?;
            let idx = (attempt_id as usize)
                .checked_sub(attempt_base)
                .ok_or(PinoNiotError::InvalidWire("attempt_id out of range"))?;
            if idx >= batch_len {
                return Err(PinoNiotError::InvalidWire("attempt_id out of range"));
            }
        }
        for i in 0..batch_len {
            let attempt_id = (attempt_base + i) as AttemptId;
            let pm1 = vec![
                pm1_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round1"))?,
                pm1_local[i].clone(),
            ];
            let pm2 = vec![
                pm2_remote[i]
                    .clone()
                    .ok_or(PinoNiotError::InvalidWire("missing remote round2"))?,
                pm2_local[i].clone(),
            ];
            // server: round 3 partial signature share (z1) and local reject/accept decision
            let m3 = signer.share_sign3(session_id, attempt_id, &pm1, &pm2, rng)?;
            // server -> client: round 3 partial signature share (or reject flag)
            write_frame(
                io,
                &encode_round3(params, session_id, attempt_id, signer.sk.id, &m3),
            )
            .await?;
        }

        signer.clear_attempts();
    }
}

fn sample_session_id(rng: &mut SeededRng) -> SessionId {
    let mut id = [0u8; 16];
    for chunk in id.chunks_mut(4) {
        chunk.copy_from_slice(&rng.next_u32().to_le_bytes());
    }
    id
}
