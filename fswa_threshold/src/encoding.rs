use blake3::Hasher;

use crate::error::{PinoNiotError, Result};
use crate::params::Params;
use crate::ring::{Poly, PolyVec, RoundedPoly, RoundedPolyVec};
use crate::types::{Signature, VerificationKey};

pub const DST_ENCODING_VK: &[u8] = b"pino-niot-2025-872:encoding:vk:v1";
pub const DST_ENCODING_W: &[u8] = b"pino-niot-2025-872:encoding:w:v1";

pub const MAGIC: [u8; 4] = *b"FSWA";
pub const TYPE_VK: u8 = 0x01;
pub const TYPE_SIG: u8 = 0x02;
pub const VERSION_V1: u8 = 0x01;

pub fn hasher_update_u32(hasher: &mut Hasher, v: u32) {
    hasher.update(&v.to_le_bytes());
}

pub fn hasher_update_usize(hasher: &mut Hasher, v: usize) {
    // Stable 64-bit encoding regardless of platform.
    hasher.update(&(v as u64).to_le_bytes());
}

pub fn hasher_update_poly(hasher: &mut Hasher, poly: &Poly) {
    for &c in poly.coeffs.iter() {
        hasher_update_u32(hasher, c);
    }
}

pub fn hasher_update_poly_vec(hasher: &mut Hasher, vec: &PolyVec) {
    for poly in vec {
        hasher_update_poly(hasher, poly);
    }
}

pub fn hasher_update_rounded_poly(hasher: &mut Hasher, poly: &RoundedPoly) {
    for &c in poly.coeffs.iter() {
        hasher_update_u32(hasher, c);
    }
}

pub fn hasher_update_rounded_poly_vec(hasher: &mut Hasher, vec: &RoundedPolyVec) {
    for poly in vec {
        hasher_update_rounded_poly(hasher, poly);
    }
}

pub fn encode_verification_key(params: Params, vk: &VerificationKey) -> Vec<u8> {
    let mut out = Vec::with_capacity(4 + 1 + 1 + 32 + params.k * crate::ring::N * 4);
    out.extend_from_slice(&MAGIC);
    out.push(TYPE_VK);
    out.push(VERSION_V1);
    out.extend_from_slice(&vk.seed);
    encode_rounded_poly_vec(params.q_b(), params.k, &vk.b, &mut out);
    out
}

pub fn decode_verification_key(params: Params, input: &[u8]) -> Result<VerificationKey> {
    let expected = 4 + 1 + 1 + 32 + params.k * crate::ring::N * 4;
    if input.len() != expected {
        return Err(PinoNiotError::InvalidEncoding("vk length mismatch"));
    }
    if input[..4] != MAGIC {
        return Err(PinoNiotError::InvalidEncoding("vk magic mismatch"));
    }
    if input[4] != TYPE_VK || input[5] != VERSION_V1 {
        return Err(PinoNiotError::InvalidEncoding("vk version/type mismatch"));
    }
    let mut seed = [0u8; 32];
    seed.copy_from_slice(&input[6..38]);
    let (b, offset) = decode_rounded_poly_vec(params.q_b(), params.k, input, 38)?;
    if offset != input.len() {
        return Err(PinoNiotError::InvalidEncoding("vk trailing bytes"));
    }
    Ok(VerificationKey { seed, b })
}

pub fn encode_signature(params: Params, sig: &Signature) -> Vec<u8> {
    let mut out = Vec::with_capacity(
        4 + 1
            + 1
            + crate::ring::N * 4
            + params.l * crate::ring::N * 4
            + params.k * crate::ring::N * 4,
    );
    out.extend_from_slice(&MAGIC);
    out.push(TYPE_SIG);
    out.push(VERSION_V1);
    encode_poly(params.q, &sig.c, &mut out);
    encode_poly_vec(params.q, params.l, &sig.z, &mut out);
    encode_rounded_poly_vec(params.q_w(), params.k, &sig.h, &mut out);
    out
}

pub fn decode_signature(params: Params, input: &[u8]) -> Result<Signature> {
    let expected = 4
        + 1
        + 1
        + crate::ring::N * 4
        + params.l * crate::ring::N * 4
        + params.k * crate::ring::N * 4;
    if input.len() != expected {
        return Err(PinoNiotError::InvalidEncoding("sig length mismatch"));
    }
    if input[..4] != MAGIC {
        return Err(PinoNiotError::InvalidEncoding("sig magic mismatch"));
    }
    if input[4] != TYPE_SIG || input[5] != VERSION_V1 {
        return Err(PinoNiotError::InvalidEncoding("sig version/type mismatch"));
    }
    let mut offset = 6usize;
    let (c, offset2) = decode_poly(params.q, input, offset)?;
    offset = offset2;
    let (z, offset3) = decode_poly_vec(params.q, params.l, input, offset)?;
    offset = offset3;
    let (h, offset4) = decode_rounded_poly_vec(params.q_w(), params.k, input, offset)?;
    offset = offset4;
    if offset != input.len() {
        return Err(PinoNiotError::InvalidEncoding("sig trailing bytes"));
    }
    Ok(Signature { c, z, h })
}

fn encode_poly(q: u32, poly: &Poly, out: &mut Vec<u8>) {
    for &c in poly.coeffs.iter() {
        debug_assert!(c < q);
        out.extend_from_slice(&c.to_le_bytes());
    }
}

fn encode_poly_vec(q: u32, expected_len: usize, vec: &PolyVec, out: &mut Vec<u8>) {
    debug_assert_eq!(vec.len(), expected_len);
    for poly in vec {
        encode_poly(q, poly, out);
    }
}

fn encode_rounded_poly_vec(q: u32, expected_len: usize, vec: &RoundedPolyVec, out: &mut Vec<u8>) {
    debug_assert_eq!(vec.len(), expected_len);
    for poly in vec {
        for &c in poly.coeffs.iter() {
            debug_assert!(c < q);
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
}

fn decode_poly(q: u32, input: &[u8], offset: usize) -> Result<(Poly, usize)> {
    let need = crate::ring::N * 4;
    if input.len().saturating_sub(offset) < need {
        return Err(PinoNiotError::InvalidEncoding("poly truncated"));
    }
    let mut coeffs = [0u32; crate::ring::N];
    let mut off = offset;
    for c in coeffs.iter_mut() {
        let bytes: [u8; 4] = input[off..off + 4].try_into().unwrap();
        off += 4;
        let v = u32::from_le_bytes(bytes);
        if v >= q {
            return Err(PinoNiotError::InvalidEncoding(
                "poly coefficient out of range",
            ));
        }
        *c = v;
    }
    Ok((Poly { coeffs }, off))
}

fn decode_poly_vec(
    q: u32,
    expected_len: usize,
    input: &[u8],
    offset: usize,
) -> Result<(PolyVec, usize)> {
    let need = expected_len * crate::ring::N * 4;
    if input.len().saturating_sub(offset) < need {
        return Err(PinoNiotError::InvalidEncoding("poly_vec truncated"));
    }
    let mut out = Vec::with_capacity(expected_len);
    let mut off = offset;
    for _ in 0..expected_len {
        let (p, next) = decode_poly(q, input, off)?;
        out.push(p);
        off = next;
    }
    Ok((out, off))
}

fn decode_rounded_poly_vec(
    q: u32,
    expected_len: usize,
    input: &[u8],
    offset: usize,
) -> Result<(RoundedPolyVec, usize)> {
    let need = expected_len * crate::ring::N * 4;
    if input.len().saturating_sub(offset) < need {
        return Err(PinoNiotError::InvalidEncoding("rounded_poly_vec truncated"));
    }
    let mut out = Vec::with_capacity(expected_len);
    let mut off = offset;
    for _ in 0..expected_len {
        let mut coeffs = [0u32; crate::ring::N];
        for c in coeffs.iter_mut() {
            let bytes: [u8; 4] = input[off..off + 4].try_into().unwrap();
            off += 4;
            let v = u32::from_le_bytes(bytes);
            if v >= q {
                return Err(PinoNiotError::InvalidEncoding(
                    "rounded coefficient out of range",
                ));
            }
            *c = v;
        }
        out.push(RoundedPoly { coeffs });
    }
    Ok((out, off))
}
