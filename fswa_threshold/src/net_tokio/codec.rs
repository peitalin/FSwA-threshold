use crate::error::{PinoNiotError, Result};
use crate::params::Params;
use crate::protocol::{AttemptId, SessionId, SignRound1, SignRound2, SignRound3};
use crate::ring::{Poly, PolyVec, N};

const TAG_BATCH_START: u8 = 0x00;
const TAG_ROUND1: u8 = 0x01;
const TAG_ROUND2: u8 = 0x02;
const TAG_ROUND3: u8 = 0x03;

const MAX_BATCH_LEN: usize = 1024;
const MAX_MESSAGE_LEN: usize = 1 << 20;

pub(super) fn encode_batch_start(
    session_id: SessionId,
    attempt_base: u64,
    batch_len: u16,
    msg: &[u8],
) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + 16 + 8 + 2 + 4 + msg.len());
    out.push(TAG_BATCH_START);
    out.extend_from_slice(&session_id);
    out.extend_from_slice(&attempt_base.to_le_bytes());
    out.extend_from_slice(&batch_len.to_le_bytes());
    out.extend_from_slice(&(msg.len() as u32).to_le_bytes());
    out.extend_from_slice(msg);
    out
}

pub(super) fn decode_batch_start(input: &[u8]) -> Result<(SessionId, u64, u16, Vec<u8>)> {
    if input.len() < 1 + 16 + 8 + 2 + 4 {
        return Err(PinoNiotError::InvalidWire("batch_start too short"));
    }
    if input[0] != TAG_BATCH_START {
        return Err(PinoNiotError::InvalidWire("expected batch_start"));
    }
    let mut session_id = [0u8; 16];
    session_id.copy_from_slice(&input[1..17]);
    let attempt_base = u64::from_le_bytes(input[17..25].try_into().unwrap());
    let batch_len = u16::from_le_bytes(input[25..27].try_into().unwrap());
    if batch_len == 0 || (batch_len as usize) > MAX_BATCH_LEN {
        return Err(PinoNiotError::InvalidWire("batch_len exceeds limit"));
    }
    let msg_len = u32::from_le_bytes(input[27..31].try_into().unwrap()) as usize;
    if msg_len > MAX_MESSAGE_LEN {
        return Err(PinoNiotError::InvalidWire("msg too large"));
    }
    if input.len() != 31 + msg_len {
        return Err(PinoNiotError::InvalidWire("batch_start length mismatch"));
    }
    let msg = input[31..].to_vec();
    Ok((session_id, attempt_base, batch_len, msg))
}

pub(super) fn encode_round1(m: &SignRound1) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + 16 + 8 + 1 + 32);
    out.push(TAG_ROUND1);
    out.extend_from_slice(&m.session_id);
    out.extend_from_slice(&m.attempt_id.to_le_bytes());
    out.push(m.party_id as u8);
    out.extend_from_slice(&m.commitment);
    out
}

pub(super) fn decode_round1(input: &[u8]) -> Result<SignRound1> {
    if input.len() != 1 + 16 + 8 + 1 + 32 {
        return Err(PinoNiotError::InvalidWire("round1 length mismatch"));
    }
    if input[0] != TAG_ROUND1 {
        return Err(PinoNiotError::InvalidWire("expected round1"));
    }
    let mut session_id = [0u8; 16];
    session_id.copy_from_slice(&input[1..17]);
    let attempt_id = u64::from_le_bytes(input[17..25].try_into().unwrap());
    let party_id = input[25] as usize;
    if party_id > 1 {
        return Err(PinoNiotError::InvalidWire("party_id out of range"));
    }
    let mut commitment = [0u8; 32];
    commitment.copy_from_slice(&input[26..58]);
    Ok(SignRound1 {
        session_id,
        attempt_id,
        party_id,
        commitment,
    })
}

pub(super) fn encode_round2(params: Params, m: &SignRound2) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + 16 + 8 + 1 + params.k * N * 4);
    out.push(TAG_ROUND2);
    out.extend_from_slice(&m.session_id);
    out.extend_from_slice(&m.attempt_id.to_le_bytes());
    out.push(m.party_id as u8);
    encode_poly_vec(&m.w_i, params.q, params.k, &mut out);
    out
}

pub(super) fn decode_round2(params: Params, input: &[u8]) -> Result<SignRound2> {
    let expected = 1 + 16 + 8 + 1 + params.k * N * 4;
    if input.len() != expected {
        return Err(PinoNiotError::InvalidWire("round2 length mismatch"));
    }
    if input[0] != TAG_ROUND2 {
        return Err(PinoNiotError::InvalidWire("expected round2"));
    }
    let mut session_id = [0u8; 16];
    session_id.copy_from_slice(&input[1..17]);
    let attempt_id = u64::from_le_bytes(input[17..25].try_into().unwrap());
    let party_id = input[25] as usize;
    if party_id > 1 {
        return Err(PinoNiotError::InvalidWire("party_id out of range"));
    }
    let w_i = decode_poly_vec(params.q, params.k, &input[26..])?;
    Ok(SignRound2 {
        session_id,
        attempt_id,
        party_id,
        w_i,
    })
}

pub(super) fn encode_round3(
    params: Params,
    session_id: SessionId,
    attempt_id: AttemptId,
    party_id: usize,
    m: &Option<SignRound3>,
) -> Vec<u8> {
    let mut out = Vec::new();
    out.push(TAG_ROUND3);
    out.extend_from_slice(&session_id);
    out.extend_from_slice(&attempt_id.to_le_bytes());
    out.push(party_id as u8);
    match m {
        Some(m3) => {
            out.push(1u8);
            encode_poly_vec(&m3.z1, params.q, params.l, &mut out);
        }
        None => {
            out.push(0u8);
        }
    }
    out
}

pub(super) fn decode_round3(
    params: Params,
    input: &[u8],
) -> Result<(SessionId, AttemptId, usize, Option<PolyVec>)> {
    if input.len() < 1 + 16 + 8 + 1 + 1 {
        return Err(PinoNiotError::InvalidWire("round3 too short"));
    }
    if input[0] != TAG_ROUND3 {
        return Err(PinoNiotError::InvalidWire("expected round3"));
    }
    let mut session_id = [0u8; 16];
    session_id.copy_from_slice(&input[1..17]);
    let attempt_id = u64::from_le_bytes(input[17..25].try_into().unwrap());
    let party_id = input[25] as usize;
    if party_id > 1 {
        return Err(PinoNiotError::InvalidWire("party_id out of range"));
    }
    let accepted = input[26];
    if accepted == 0 {
        if input.len() != 27 {
            return Err(PinoNiotError::InvalidWire("round3 reject length mismatch"));
        }
        return Ok((session_id, attempt_id, party_id, None));
    }
    if accepted != 1 {
        return Err(PinoNiotError::InvalidWire("round3 invalid flag"));
    }
    let expected = 1 + 16 + 8 + 1 + 1 + params.l * N * 4;
    if input.len() != expected {
        return Err(PinoNiotError::InvalidWire("round3 accept length mismatch"));
    }
    let z1 = decode_poly_vec(params.q, params.l, &input[27..])?;
    Ok((session_id, attempt_id, party_id, Some(z1)))
}

fn encode_poly_vec(vec: &[Poly], q: u32, expected_len: usize, out: &mut Vec<u8>) {
    debug_assert_eq!(vec.len(), expected_len);
    for poly in vec {
        for &c in &poly.coeffs {
            debug_assert!(c < q);
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
}

fn decode_poly_vec(q: u32, expected_len: usize, input: &[u8]) -> Result<PolyVec> {
    let expected_bytes = expected_len * N * 4;
    if input.len() != expected_bytes {
        return Err(PinoNiotError::InvalidWire("poly_vec length mismatch"));
    }
    let mut out = Vec::with_capacity(expected_len);
    let mut offset = 0usize;
    for _ in 0..expected_len {
        let mut coeffs = [0u32; N];
        for c in &mut coeffs {
            let bytes: [u8; 4] = input[offset..offset + 4].try_into().unwrap();
            offset += 4;
            let v = u32::from_le_bytes(bytes);
            if v >= q {
                return Err(PinoNiotError::InvalidWire("coefficient out of range"));
            }
            *c = v;
        }
        out.push(Poly { coeffs });
    }
    Ok(out)
}
