use crate::ring::PolyVec;

pub type SessionId = [u8; 16];
pub type AttemptId = u64;

#[derive(Clone, Debug)]
pub struct SignRound1 {
    pub session_id: SessionId,
    pub attempt_id: AttemptId,
    pub party_id: usize,
    pub commitment: [u8; 32],
}

#[derive(Clone, Debug)]
pub struct SignRound2 {
    pub session_id: SessionId,
    pub attempt_id: AttemptId,
    pub party_id: usize,
    pub w_i: PolyVec,
}

#[derive(Clone, Debug)]
pub struct SignRound3 {
    pub session_id: SessionId,
    pub attempt_id: AttemptId,
    pub party_id: usize,
    pub z1: PolyVec,
}
