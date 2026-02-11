use super::{AttemptId, SessionId, SignRound1, SignRound2, SignRound3, Signer};
use crate::error::{PinoNiotError, Result};
use crate::params::Params;
use crate::ring::PolyVec;
use crate::sampling::SeededRng;
use crate::types::{PartySecretKey, Signature, VerificationKey};
use crate::verify::combine;

pub fn sign_with_retries(
    params: Params,
    n_parties: usize,
    threshold: usize,
    vk: &VerificationKey,
    party_keys: &[PartySecretKey],
    act: &[usize],
    msg: &[u8],
    rng: &mut SeededRng,
    max_attempts: usize,
) -> Result<Signature> {
    Ok(sign_with_retries_result(
        params,
        n_parties,
        threshold,
        vk,
        party_keys,
        act,
        msg,
        rng,
        max_attempts,
    )?
    .signature)
}

#[derive(Clone, Debug)]
pub struct SignWithRetriesResult {
    pub signature: Signature,
    pub attempts: usize,
}

pub fn sign_with_retries_result(
    params: Params,
    n_parties: usize,
    threshold: usize,
    vk: &VerificationKey,
    party_keys: &[PartySecretKey],
    act: &[usize],
    msg: &[u8],
    rng: &mut SeededRng,
    max_attempts: usize,
) -> Result<SignWithRetriesResult> {
    if act.len() != threshold {
        return Err(PinoNiotError::InvalidParameter(
            "act must have exactly threshold parties",
        ));
    }
    for &i in act {
        if i >= n_parties {
            return Err(PinoNiotError::InvalidParameter(
                "act contains out-of-range party id",
            ));
        }
    }
    if max_attempts == 0 {
        return Err(PinoNiotError::InvalidParameter(
            "max_attempts must be non-zero",
        ));
    }

    let session_id = sample_session_id(rng);

    let mut signers: Vec<Signer> = act
        .iter()
        .map(|&party_id| {
            Signer::new(
                params,
                n_parties,
                threshold,
                vk.clone(),
                party_keys[party_id].clone(),
            )
        })
        .collect::<Result<_>>()?;

    for attempt_idx in 0..max_attempts {
        let attempt_id = attempt_idx as AttemptId;
        let pm1: Vec<SignRound1> = signers
            .iter_mut()
            .map(|s| s.share_sign1(session_id, attempt_id, rng))
            .collect::<Result<_>>()?;
        let pm2: Vec<SignRound2> = signers
            .iter_mut()
            .map(|s| s.share_sign2(session_id, attempt_id, act, msg, &pm1))
            .collect::<Result<_>>()?;

        let mut pm3: Vec<SignRound3> = Vec::with_capacity(signers.len());
        let mut rejected = false;
        for s in signers.iter_mut() {
            match s.share_sign3(session_id, attempt_id, &pm1, &pm2, rng)? {
                Some(m) => pm3.push(m),
                None => rejected = true,
            }
        }

        if rejected {
            continue;
        }

        let w_shares: Vec<(usize, PolyVec)> =
            pm2.into_iter().map(|m| (m.party_id, m.w_i)).collect();
        let z1_shares: Vec<(usize, PolyVec)> =
            pm3.into_iter().map(|m| (m.party_id, m.z1)).collect();
        let signature = combine(params, vk, act, msg, &w_shares, &z1_shares)?;
        return Ok(SignWithRetriesResult {
            signature,
            attempts: attempt_idx + 1,
        });
    }

    Err(PinoNiotError::ProtocolInvariant(
        "exceeded max_attempts without acceptance",
    ))
}

pub fn sign_with_parallel_attempts(
    params: Params,
    n_parties: usize,
    threshold: usize,
    vk: &VerificationKey,
    party_keys: &[PartySecretKey],
    act: &[usize],
    msg: &[u8],
    rng: &mut SeededRng,
    max_attempts: usize,
    attempts_per_batch: usize,
) -> Result<Signature> {
    Ok(sign_with_parallel_attempts_result(
        params,
        n_parties,
        threshold,
        vk,
        party_keys,
        act,
        msg,
        rng,
        max_attempts,
        attempts_per_batch,
    )?
    .signature)
}

#[derive(Clone, Debug)]
pub struct SignWithParallelAttemptsResult {
    pub signature: Signature,
    pub attempts: usize,
    pub batches: usize,
    pub attempts_per_batch: usize,
}

pub fn sign_with_parallel_attempts_result(
    params: Params,
    n_parties: usize,
    threshold: usize,
    vk: &VerificationKey,
    party_keys: &[PartySecretKey],
    act: &[usize],
    msg: &[u8],
    rng: &mut SeededRng,
    max_attempts: usize,
    attempts_per_batch: usize,
) -> Result<SignWithParallelAttemptsResult> {
    if act.len() != threshold {
        return Err(PinoNiotError::InvalidParameter(
            "act must have exactly threshold parties",
        ));
    }
    for &i in act {
        if i >= n_parties {
            return Err(PinoNiotError::InvalidParameter(
                "act contains out-of-range party id",
            ));
        }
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
    let mut signers: Vec<Signer> = act
        .iter()
        .map(|&party_id| {
            Signer::new(
                params,
                n_parties,
                threshold,
                vk.clone(),
                party_keys[party_id].clone(),
            )
        })
        .collect::<Result<_>>()?;

    let mut attempt_base = 0usize;
    let mut batches = 0usize;
    while attempt_base < max_attempts {
        batches += 1;
        let batch_len = (max_attempts - attempt_base).min(attempts_per_batch);
        let attempt_ids: Vec<AttemptId> = (attempt_base..attempt_base + batch_len)
            .map(|idx| idx as AttemptId)
            .collect();

        let mut pm1_all: Vec<Vec<SignRound1>> = Vec::with_capacity(batch_len);
        for &attempt_id in &attempt_ids {
            let pm1: Vec<SignRound1> = signers
                .iter_mut()
                .map(|s| s.share_sign1(session_id, attempt_id, rng))
                .collect::<Result<_>>()?;
            pm1_all.push(pm1);
        }

        let mut pm2_all: Vec<Vec<SignRound2>> = Vec::with_capacity(batch_len);
        for (idx, &attempt_id) in attempt_ids.iter().enumerate() {
            let pm2: Vec<SignRound2> = signers
                .iter_mut()
                .map(|s| s.share_sign2(session_id, attempt_id, act, msg, &pm1_all[idx]))
                .collect::<Result<_>>()?;
            pm2_all.push(pm2);
        }

        for (idx, &attempt_id) in attempt_ids.iter().enumerate() {
            let pm1 = &pm1_all[idx];
            let pm2 = &pm2_all[idx];

            let mut pm3: Vec<SignRound3> = Vec::with_capacity(signers.len());
            let mut rejected = false;
            for s in signers.iter_mut() {
                match s.share_sign3(session_id, attempt_id, pm1, pm2, rng)? {
                    Some(m) => pm3.push(m),
                    None => rejected = true,
                }
            }

            if rejected {
                continue;
            }

            let w_shares: Vec<(usize, PolyVec)> =
                pm2.iter().cloned().map(|m| (m.party_id, m.w_i)).collect();
            let z1_shares: Vec<(usize, PolyVec)> =
                pm3.into_iter().map(|m| (m.party_id, m.z1)).collect();
            let signature = combine(params, vk, act, msg, &w_shares, &z1_shares)?;
            for s in signers.iter_mut() {
                s.clear_attempts();
            }
            return Ok(SignWithParallelAttemptsResult {
                signature,
                attempts: attempt_base + idx + 1,
                batches,
                attempts_per_batch,
            });
        }

        for s in signers.iter_mut() {
            s.clear_attempts();
        }
        attempt_base += batch_len;
    }

    Err(PinoNiotError::ProtocolInvariant(
        "exceeded max_attempts without acceptance",
    ))
}

fn sample_session_id(rng: &mut SeededRng) -> SessionId {
    let mut id = [0u8; 16];
    for chunk in id.chunks_mut(4) {
        chunk.copy_from_slice(&rng.next_u32().to_le_bytes());
    }
    id
}
