use super::{AttemptId, SessionId, SignRound1, SignRound2, SignRound3};
use crate::error::{PinoNiotError, Result};
use crate::hash::{h_c, h_cmt};
use crate::linalg::{apply_a, round_vec, vec_add_mod, vec_sum_mod};
use crate::params::{beta_bound, Params, SigningDistribution};
use crate::rejection::accept_uniform;
use crate::ring::{Poly, PolyVec};
use crate::rss::{recover, ShareId};
use crate::sampling::{sample_uniform_vec, SeededRng};
use crate::types::{PartySecretKey, VerificationKey};
use constant_time_eq::constant_time_eq;
use std::collections::BTreeMap;
use zeroize::Zeroize;

#[cfg(feature = "gaussian")]
#[cfg(not(feature = "gaussian-ct"))]
use crate::sampling::sample_gaussian_vec;
#[cfg(feature = "gaussian-ct")]
use crate::sampling::sample_gaussian_vec_ct;

#[derive(Clone, Debug)]
struct AttemptState {
    session_id: SessionId,
    attempt_id: AttemptId,
    cmt: [u8; 32],
    r: PolyVec,
    w_i: PolyVec,
    act: Option<Vec<usize>>,
    msg: Option<Vec<u8>>,
    revealed: bool,
}

impl Drop for AttemptState {
    fn drop(&mut self) {
        self.session_id.zeroize();
        self.attempt_id.zeroize();
        self.cmt.zeroize();
        for poly in self.r.iter_mut() {
            poly.zeroize();
        }
        for poly in self.w_i.iter_mut() {
            poly.zeroize();
        }
        if let Some(msg) = self.msg.as_mut() {
            msg.zeroize();
        }
    }
}

#[derive(Clone, Debug)]
pub struct Signer {
    pub params: Params,
    pub n_parties: usize,
    pub threshold: usize,
    pub vk: VerificationKey,
    pub sk: PartySecretKey,
    bar_a: crate::ring::PolyMatrix,
    attempts: BTreeMap<AttemptId, AttemptState>,
}

impl Signer {
    pub fn new(
        params: Params,
        n_parties: usize,
        threshold: usize,
        vk: VerificationKey,
        sk: PartySecretKey,
    ) -> Result<Self> {
        if n_parties == 0 || n_parties > 8 {
            return Err(PinoNiotError::InvalidParameter(
                "n_parties must be in 1..=8",
            ));
        }
        if threshold == 0 || threshold > n_parties {
            return Err(PinoNiotError::InvalidParameter(
                "threshold must be in 1..=n_parties",
            ));
        }
        if sk.id >= n_parties {
            return Err(PinoNiotError::InvalidParameter("sk.id out of range"));
        }

        let bar_a = crate::expand_a::expand_a(&vk.seed, params)?;
        Ok(Self {
            params,
            n_parties,
            threshold,
            vk,
            sk,
            bar_a,
            attempts: BTreeMap::new(),
        })
    }

    pub fn clear_attempts(&mut self) {
        self.attempts.clear();
    }

    pub fn share_sign1(
        &mut self,
        session_id: SessionId,
        attempt_id: AttemptId,
        rng: &mut SeededRng,
    ) -> Result<SignRound1> {
        if self.attempts.contains_key(&attempt_id) {
            return Err(PinoNiotError::ProtocolInvariant(
                "attempt id already exists",
            ));
        }
        let r = match self.params.signing {
            SigningDistribution::Uniform { gamma } => sample_uniform_vec(
                rng,
                self.params.q,
                self.params.l + self.params.k,
                -gamma,
                gamma,
            )?,
            SigningDistribution::Gaussian { log_sigma, .. } => {
                #[cfg(feature = "gaussian")]
                {
                    let sigma = 2f64.powf(log_sigma);
                    #[cfg(feature = "gaussian-ct")]
                    {
                        sample_gaussian_vec_ct(
                            rng,
                            self.params.q,
                            self.params.l + self.params.k,
                            sigma,
                        )?
                    }
                    #[cfg(not(feature = "gaussian-ct"))]
                    {
                        sample_gaussian_vec(
                            rng,
                            self.params.q,
                            self.params.l + self.params.k,
                            sigma,
                        )?
                    }
                }
                #[cfg(not(feature = "gaussian"))]
                {
                    let _ = log_sigma;
                    return Err(PinoNiotError::NotImplemented(
                        "gaussian signing requires feature \"gaussian\"",
                    ));
                }
            }
        };
        let w_i = apply_a(&self.bar_a, &r, self.params.k, self.params.l, self.params.q);
        let cmt = h_cmt(
            &self.vk.seed,
            &self.vk.b,
            &session_id,
            attempt_id,
            self.sk.id,
            &w_i,
        );
        self.attempts.insert(
            attempt_id,
            AttemptState {
                session_id,
                attempt_id,
                cmt,
                r,
                w_i: w_i.clone(),
                act: None,
                msg: None,
                revealed: false,
            },
        );
        Ok(SignRound1 {
            session_id,
            attempt_id,
            party_id: self.sk.id,
            commitment: cmt,
        })
    }

    pub fn share_sign2(
        &mut self,
        session_id: SessionId,
        attempt_id: AttemptId,
        act: &[usize],
        msg: &[u8],
        pm1: &[SignRound1],
    ) -> Result<SignRound2> {
        if !act.iter().any(|&i| i == self.sk.id) {
            return Err(PinoNiotError::InvalidParameter("party id not in act"));
        }
        let attempt = self
            .attempts
            .get_mut(&attempt_id)
            .ok_or(PinoNiotError::ProtocolInvariant("missing attempt state"))?;
        if attempt.session_id != session_id || attempt.attempt_id != attempt_id {
            return Err(PinoNiotError::ProtocolInvariant("session/attempt mismatch"));
        }
        if attempt.revealed {
            return Err(PinoNiotError::ProtocolInvariant(
                "already revealed w_i for this attempt",
            ));
        }
        if attempt.act.is_some() || attempt.msg.is_some() {
            return Err(PinoNiotError::ProtocolInvariant(
                "attempt already bound to (act,msg)",
            ));
        }
        let own_cmt = pm1
            .iter()
            .find(|m| {
                m.session_id == session_id && m.attempt_id == attempt_id && m.party_id == self.sk.id
            })
            .ok_or(PinoNiotError::MissingMessage(self.sk.id))?
            .commitment;
        if !constant_time_eq(&own_cmt, &attempt.cmt) {
            return Err(PinoNiotError::ProtocolInvariant("own commitment mismatch"));
        }

        attempt.act = Some(act.to_vec());
        attempt.msg = Some(msg.to_vec());
        attempt.revealed = true;
        Ok(SignRound2 {
            session_id,
            attempt_id,
            party_id: self.sk.id,
            w_i: attempt.w_i.clone(),
        })
    }

    pub fn share_sign3(
        &mut self,
        session_id: SessionId,
        attempt_id: AttemptId,
        pm1: &[SignRound1],
        pm2: &[SignRound2],
        rng: &mut SeededRng,
    ) -> Result<Option<SignRound3>> {
        let attempt = self
            .attempts
            .remove(&attempt_id)
            .ok_or(PinoNiotError::ProtocolInvariant("missing attempt state"))?;
        if attempt.session_id != session_id || attempt.attempt_id != attempt_id {
            return Err(PinoNiotError::ProtocolInvariant("session/attempt mismatch"));
        }
        let session_id = attempt.session_id;
        let attempt_id = attempt.attempt_id;
        let act = attempt
            .act
            .as_ref()
            .ok_or(PinoNiotError::ProtocolInvariant("missing act binding"))?;
        let msg = attempt
            .msg
            .as_ref()
            .ok_or(PinoNiotError::ProtocolInvariant("missing msg binding"))?;

        let mut w_vecs = Vec::with_capacity(act.len());
        for &party_id in act {
            let w_j = pm2
                .iter()
                .find(|m| {
                    m.session_id == session_id
                        && m.attempt_id == attempt_id
                        && m.party_id == party_id
                })
                .ok_or(PinoNiotError::MissingMessage(party_id))?
                .w_i
                .clone();
            let cmt_j = pm1
                .iter()
                .find(|m| {
                    m.session_id == session_id
                        && m.attempt_id == attempt_id
                        && m.party_id == party_id
                })
                .ok_or(PinoNiotError::MissingMessage(party_id))?
                .commitment;
            let expected_cmt = h_cmt(
                &self.vk.seed,
                &self.vk.b,
                &session_id,
                attempt_id,
                party_id,
                &w_j,
            );
            if !constant_time_eq(&cmt_j, &expected_cmt) {
                return Err(PinoNiotError::CommitmentMismatch(party_id));
            }
            w_vecs.push(w_j);
        }

        let w_sum = vec_sum_mod(&w_vecs, self.params.q);
        let w = round_vec(&w_sum, self.params.q, self.params.nu_w);
        let c = h_c(
            &self.vk.seed,
            &self.vk.b,
            msg,
            &w,
            self.params.omega,
            self.params.q,
        );

        let m = recover(act, self.n_parties, self.threshold)?;
        let mut spart = partial_signing_key(
            &self.sk,
            &m[self.sk.id],
            self.params.q,
            self.params.k + self.params.l,
        )?;
        let v = mul_vec_by_poly(&c, &spart, self.params.q);
        for poly in spart.iter_mut() {
            poly.zeroize();
        }
        let z = vec_add_mod(&v, &attempt.r, self.params.q);

        match self.params.signing {
            SigningDistribution::Uniform { gamma } => {
                let beta = beta_bound(
                    self.params.omega,
                    self.params.eta,
                    self.n_parties,
                    self.threshold,
                );
                if beta >= gamma {
                    return Err(PinoNiotError::InvalidParameter("beta must be < gamma"));
                }
                let bound = gamma - beta;
                if !accept_uniform(&z, self.params.q, bound) {
                    return Ok(None);
                }
            }
            SigningDistribution::Gaussian {
                log_sigma, p_acc, ..
            } => {
                #[cfg(feature = "gaussian")]
                {
                    if !(p_acc.is_finite() && p_acc > 0.0 && p_acc <= 1.0) {
                        return Err(PinoNiotError::InvalidParameter(
                            "gaussian p_acc must be finite and in (0,1]",
                        ));
                    }
                    let sigma = 2f64.powf(log_sigma);
                    if !(sigma.is_finite() && sigma > 0.0) {
                        return Err(PinoNiotError::InvalidParameter(
                            "gaussian sigma must be finite and > 0",
                        ));
                    }
                    // Table 2: total acceptance probability is `p_acc = (1/M)^T` for threshold `T`.
                    // Derive per-party `M` for the deployed threshold.
                    let m_rej = (1.0 / p_acc).powf(1.0 / (self.threshold as f64));
                    if !(m_rej.is_finite() && m_rej >= 1.0) {
                        return Err(PinoNiotError::InvalidParameter(
                            "derived gaussian M must be finite and >= 1",
                        ));
                    }
                    let accepted = {
                        #[cfg(feature = "gaussian-ct")]
                        {
                            crate::rejection::accept_gaussian_ct(
                                &attempt.r,
                                &z,
                                self.params.q,
                                sigma,
                                m_rej,
                                rng,
                            )
                        }
                        #[cfg(not(feature = "gaussian-ct"))]
                        {
                            crate::rejection::accept_gaussian(
                                &attempt.r,
                                &z,
                                self.params.q,
                                sigma,
                                m_rej,
                                rng,
                            )
                        }
                    };
                    if !accepted {
                        return Ok(None);
                    }
                }
                #[cfg(not(feature = "gaussian"))]
                {
                    let _ = (log_sigma, p_acc, rng);
                    return Err(PinoNiotError::NotImplemented(
                        "gaussian signing requires feature \"gaussian\"",
                    ));
                }
            }
        }

        let z1 = z[..self.params.l].to_vec();
        Ok(Some(SignRound3 {
            session_id,
            attempt_id,
            party_id: self.sk.id,
            z1,
        }))
    }
}

fn mul_vec_by_poly(c: &Poly, vec: &[Poly], q: u32) -> PolyVec {
    vec.iter().map(|p| c.mul_mod(p, q)).collect()
}

fn partial_signing_key(
    sk: &PartySecretKey,
    share_ids: &[ShareId],
    q: u32,
    len: usize,
) -> Result<PolyVec> {
    let mut acc = vec![Poly::zero(); len];
    for &share_id in share_ids {
        let share_vec = sk
            .shares
            .iter()
            .find(|(id, _)| *id == share_id)
            .ok_or(PinoNiotError::MissingShare {
                party_id: sk.id,
                share_id,
            })?
            .1
            .clone();
        if share_vec.len() != len {
            return Err(PinoNiotError::ProtocolInvariant(
                "share vector length mismatch",
            ));
        }
        for i in 0..len {
            acc[i] = acc[i].add_mod(&share_vec[i], q);
        }
    }
    Ok(acc)
}
