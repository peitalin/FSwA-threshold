use crate::error::{PinoNiotError, Result};
use crate::expand_a::expand_a;
use crate::linalg::{apply_a, round_vec};
use crate::params::{ceil_div_u64, Params};
use crate::ring::Poly;
use crate::sampling::{sample_uniform_vec, SeededRng};
use crate::types::{PartySecretKey, VerificationKey};
use std::collections::VecDeque;

pub type ShareId = u8; // bitmask over parties (n_parties <= 8)

pub fn keygen(
    params: Params,
    n_parties: usize,
    threshold: usize,
    rng: &mut SeededRng,
) -> Result<(VerificationKey, Vec<PartySecretKey>)> {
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

    let seed = sample_seed(rng);
    let bar_a = expand_a(&seed, params)?;

    let mut party_keys: Vec<PartySecretKey> = (0..n_parties)
        .map(|id| PartySecretKey {
            id,
            shares: Vec::new(),
        })
        .collect();

    // RSS: sample one share per subset I of size (N - T + 1), distribute to parties in I.
    let share_ids = all_share_ids(n_parties, threshold);
    let mut s_total = vec![Poly::zero(); params.k + params.l];

    for share_id in share_ids.iter().copied() {
        let share_vec =
            sample_uniform_vec(rng, params.q, params.k + params.l, -params.eta, params.eta)?;

        // Accumulate global secret `s = Σ_I s_I`.
        for i in 0..s_total.len() {
            s_total[i] = s_total[i].add_mod(&share_vec[i], params.q);
        }

        // Distribute to all parties in I.
        for party_id in 0..n_parties {
            if (share_id & (1u8 << party_id)) != 0 {
                party_keys[party_id]
                    .shares
                    .push((share_id, share_vec.clone()));
            }
        }
    }

    // b := ⌊A*s⌉_{ν_b}
    let b_full = apply_a(&bar_a, &s_total, params.k, params.l, params.q);
    let b = round_vec(&b_full, params.q, params.nu_b);

    Ok((VerificationKey { seed, b }, party_keys))
}

pub fn all_share_ids(n_parties: usize, threshold: usize) -> Vec<ShareId> {
    let subset_size = n_parties - threshold + 1;
    let mut out = Vec::new();
    for mask in 1u16..(1u16 << n_parties) {
        if (mask.count_ones() as usize) == subset_size {
            out.push(mask as u8);
        }
    }
    out.sort_unstable();
    out
}

/// Deterministic share assignment `Recover(act)` (Fig. 6).
///
/// Returns a vector `m` indexed by party id (`0..n_parties`), where `m[i]` is the list of share ids assigned to party `i`.
pub fn recover(act: &[usize], n_parties: usize, threshold: usize) -> Result<Vec<Vec<ShareId>>> {
    if act.len() < threshold {
        return Err(PinoNiotError::InvalidParameter(
            "act must have at least threshold parties",
        ));
    }
    let mut act_mask = 0u8;
    for &i in act {
        if i >= n_parties {
            return Err(PinoNiotError::InvalidParameter(
                "act contains out-of-range party id",
            ));
        }
        act_mask |= 1u8 << i;
    }

    if n_parties == 2 && threshold == 2 {
        if act_mask != 0b11 {
            return Err(PinoNiotError::InvalidParameter(
                "act must include both parties for 2P",
            ));
        }
        return Ok(vec![vec![0b01], vec![0b10]]);
    }

    let share_ids = all_share_ids(n_parties, threshold);
    let mut m: Vec<Vec<ShareId>> = (0..n_parties).map(|_| Vec::new()).collect();

    let n_shares = share_ids.len();
    let per_party_cap =
        ceil_div_u64(n_shares as u64, threshold as u64).min(u64::from(u8::MAX)) as usize;
    let act_parties: Vec<usize> = (0..n_parties)
        .filter(|&i| (act_mask & (1u8 << i)) != 0)
        .collect();

    if let Some(assign) =
        recover_balanced(&share_ids, act_mask, &act_parties, per_party_cap, n_parties)
    {
        return Ok(assign);
    }

    // Fallback: Fig. 6 Recover(act) assigns each share to `max(I ∩ act)`.
    for share_id in share_ids {
        let intersection = share_id & act_mask;
        if intersection == 0 {
            return Err(PinoNiotError::ProtocolInvariant(
                "act does not cover all shares",
            ));
        }
        let i0 = max_set_bit(intersection);
        m[i0].push(share_id);
    }

    Ok(m)
}

fn recover_balanced(
    share_ids: &[ShareId],
    act_mask: u8,
    act_parties: &[usize],
    per_party_cap: usize,
    n_parties: usize,
) -> Option<Vec<Vec<ShareId>>> {
    if act_parties.is_empty() {
        return None;
    }
    if share_ids.is_empty() {
        return Some(vec![Vec::new(); n_parties]);
    }

    // Balanced assignment via a small max-flow instance (N <= 8, #shares <= 70).
    // Ensures every share is assigned to an active party in its subset, with a per-party capacity.
    let src = 0usize;
    let share_base = 1usize;
    let party_base = share_base + share_ids.len();
    let sink = party_base + act_parties.len();
    let mut g = FlowGraph::new(sink + 1);

    for (idx, &share_id) in share_ids.iter().enumerate() {
        let share_node = share_base + idx;
        g.add_edge(src, share_node, 1);

        let elig = share_id & act_mask;
        if elig == 0 {
            return None;
        }
        for (p_pos, &party_id) in act_parties.iter().enumerate() {
            if (elig & (1u8 << party_id)) != 0 {
                g.add_edge(share_node, party_base + p_pos, 1);
            }
        }
    }

    for p_pos in 0..act_parties.len() {
        g.add_edge(party_base + p_pos, sink, per_party_cap);
    }

    let flow = g.max_flow(src, sink);
    if flow != share_ids.len() {
        return None;
    }

    let mut m: Vec<Vec<ShareId>> = (0..n_parties).map(|_| Vec::new()).collect();
    for (idx, &share_id) in share_ids.iter().enumerate() {
        let share_node = share_base + idx;
        let mut assigned = None;
        for e in g.adj[share_node].iter() {
            if e.to >= party_base && e.to < sink && e.cap == 0 {
                assigned = Some(act_parties[e.to - party_base]);
                break;
            }
        }
        let party_id = assigned?;
        m[party_id].push(share_id);
    }

    Some(m)
}

fn max_set_bit(mask: u8) -> usize {
    7usize.saturating_sub(mask.leading_zeros() as usize)
}

fn sample_seed(rng: &mut SeededRng) -> [u8; 32] {
    let mut seed = [0u8; 32];
    for chunk in seed.chunks_mut(4) {
        chunk.copy_from_slice(&rng.next_u32().to_le_bytes());
    }
    seed
}

#[derive(Clone, Debug)]
struct Edge {
    to: usize,
    rev: usize,
    cap: usize,
}

#[derive(Clone, Debug)]
struct FlowGraph {
    adj: Vec<Vec<Edge>>,
}

impl FlowGraph {
    fn new(n: usize) -> Self {
        Self {
            adj: vec![Vec::new(); n],
        }
    }

    fn add_edge(&mut self, from: usize, to: usize, cap: usize) {
        let rev_to = self.adj[to].len();
        let rev_from = self.adj[from].len();
        self.adj[from].push(Edge {
            to,
            rev: rev_to,
            cap,
        });
        self.adj[to].push(Edge {
            to: from,
            rev: rev_from,
            cap: 0,
        });
    }

    fn max_flow(&mut self, src: usize, sink: usize) -> usize {
        let mut flow = 0usize;
        loop {
            let mut prev: Vec<Option<(usize, usize)>> = vec![None; self.adj.len()];
            let mut q = VecDeque::new();
            q.push_back(src);
            prev[src] = Some((src, usize::MAX));

            while let Some(v) = q.pop_front() {
                for (ei, e) in self.adj[v].iter().enumerate() {
                    if e.cap == 0 {
                        continue;
                    }
                    if prev[e.to].is_some() {
                        continue;
                    }
                    prev[e.to] = Some((v, ei));
                    if e.to == sink {
                        break;
                    }
                    q.push_back(e.to);
                }
                if prev[sink].is_some() {
                    break;
                }
            }

            if prev[sink].is_none() {
                break;
            }

            // Find bottleneck.
            let mut aug = usize::MAX;
            let mut v = sink;
            while v != src {
                let (pv, ei) = prev[v].expect("path exists");
                aug = aug.min(self.adj[pv][ei].cap);
                v = pv;
            }
            debug_assert!(aug > 0 && aug < usize::MAX);

            // Augment.
            let mut v = sink;
            while v != src {
                let (pv, ei) = prev[v].expect("path exists");
                let to = self.adj[pv][ei].to;
                let rev = self.adj[pv][ei].rev;
                self.adj[pv][ei].cap -= aug;
                self.adj[to][rev].cap += aug;
                v = pv;
            }

            flow += aug;
        }
        flow
    }
}
