use crate::state::State;
use std::collections::{HashSet, VecDeque};

/// One right coset of Sp(6, F2) modulo (Local^3 x S_3) — there are exactly 1,120 of them!
/// Pattern index `pat` in 0..64 encodes 3-qubit Pauli (p0, p1, p2) with 2 bits per qubit:
///   0 = I (0,0), 1 = X (1,0), 2 = Z (0,1), 3 = Y (1,1)
///   pat = p0 | (p1 << 2) | (p2 << 4)
#[derive(Clone)]
pub struct Sp6Coset {
    pub wt: [u8; 64],
    /// Exact sequence of 2-qubit Clifford gates (i, j, p, q) on local qubits i,j in 0..3
    /// (with p, q in {0=X, 1=Y, 2=Z}) to realize this coset!
    pub gates: Vec<(u8, u8, u8, u8)>,
}

pub struct Sp6Table {
    pub cosets: Vec<Sp6Coset>,
}

#[inline]
fn apply_gate_to_pat(pat: u8, i: u8, j: u8, p: u8, q: u8) -> u8 {
    let pi = (pat >> (2 * i)) & 3;
    let pj = (pat >> (2 * j)) & 3;
    let xi = pi & 1;
    let zi = (pi >> 1) & 1;
    let xj = pj & 1;
    let zj = (pj >> 1) & 1;

    let (pax, paz) = match p {
        0 => (1u8, 0u8),
        1 => (1u8, 1u8),
        _ => (0u8, 1u8),
    };
    let (qbx, qbz) = match q {
        0 => (1u8, 0u8),
        1 => (1u8, 1u8),
        _ => (0u8, 1u8),
    };

    let anti_i = (xi & paz) ^ (zi & pax);
    let anti_j = (xj & qbz) ^ (zj & qbx);

    let nxi = xi ^ (anti_j & pax);
    let nzi = zi ^ (anti_j & paz);
    let nxj = xj ^ (anti_i & qbx);
    let nzj = zj ^ (anti_i & qbz);

    let npi = nxi | (nzi << 1);
    let npj = nxj | (nzj << 1);

    let mask_clear = !((3u8 << (2 * i)) | (3u8 << (2 * j)));
    (pat & mask_clear) | (npi << (2 * i)) | (npj << (2 * j))
}

#[inline]
fn pat_weight(pat: u8) -> u8 {
    let mut w = 0u8;
    if (pat & 3) != 0 { w += 1; }
    if ((pat >> 2) & 3) != 0 { w += 1; }
    if ((pat >> 4) & 3) != 0 { w += 1; }
    w
}

impl Sp6Table {
    /// Generate all 1,120 right cosets of Sp(6, F2) / (Local^3 x S_3) by BFS over 2-qubit Cliffords.
    pub fn build() -> Self {
        let mut seen: HashSet<[u8; 64]> = HashSet::with_capacity(2048);
        let mut cosets: Vec<Sp6Coset> = Vec::with_capacity(1120);
        // Queue stores (perm[64] mapping input pat -> output pat, gate sequence)
        let mut queue: VecDeque<([u8; 64], Vec<(u8, u8, u8, u8)>)> = VecDeque::new();

        let mut id_perm = [0u8; 64];
        let mut id_wt = [0u8; 64];
        for pat in 0..64u8 {
            id_perm[pat as usize] = pat;
            id_wt[pat as usize] = pat_weight(pat);
        }
        seen.insert(id_wt);
        cosets.push(Sp6Coset { wt: id_wt, gates: Vec::new() });
        queue.push_back((id_perm, Vec::new()));

        let pairs = [(0u8, 1u8), (0u8, 2u8), (1u8, 2u8)];

        while let Some((perm, gates)) = queue.pop_front() {
            if cosets.len() == 1120 {
                break;
            }
            for &(i, j) in &pairs {
                for p in 0..3u8 {
                    for q in 0..3u8 {
                        let mut nperm = [0u8; 64];
                        let mut nwt = [0u8; 64];
                        for pat in 0..64usize {
                            let out = apply_gate_to_pat(perm[pat], i, j, p, q);
                            nperm[pat] = out;
                            nwt[pat] = pat_weight(out);
                        }
                        if seen.insert(nwt) {
                            let mut ngates = gates.clone();
                            ngates.push((i, j, p, q));
                            cosets.push(Sp6Coset { wt: nwt, gates: ngates.clone() });
                            if cosets.len() == 1120 {
                                break;
                            }
                            queue.push_back((nperm, ngates));
                        }
                    }
                    if cosets.len() == 1120 {
                        break;
                    }
                }
                if cosets.len() == 1120 {
                    break;
                }
            }
        }
        assert_eq!(cosets.len(), 1120, "Expected exactly 1120 Sp(6, F2) cosets!");
        Self { cosets }
    }

    /// Build 64-entry 3-qubit Pauli pattern histogram for qubits (a, b, c) and evaluate ALL 1,120 cosets!
    /// Returns (best_delta, best_coset_idx).
    #[inline]
    pub fn eval_triple_all<const NW: usize, const TW: usize, const MW: usize>(
        &self,
        st: &State<NW, TW, MW>,
        a: usize,
        b: usize,
        c: usize,
    ) -> (i32, usize) {
        let mut active = st.q_wmask[a] | st.q_wmask[b] | st.q_wmask[c];
        if active == 0 {
            return (0, 0);
        }
        let mut hist = [0u16; 64];
        while active != 0 {
            let w = active.trailing_zeros() as usize;
            active &= active - 1;
            let xa = st.qx[a][w];
            let za = st.qz[a][w];
            let xb = st.qx[b][w];
            let zb = st.qz[b][w];
            let xc = st.qx[c][w];
            let zc = st.qz[c][w];

            let mut nz = xa | za | xb | zb | xc | zc;
            while nz != 0 {
                let bit = nz.trailing_zeros() as usize;
                nz &= nz - 1;
                let pa = ((xa >> bit) & 1) | (((za >> bit) & 1) << 1);
                let pb = ((xb >> bit) & 1) | (((zb >> bit) & 1) << 1);
                let pc = ((xc >> bit) & 1) | (((zc >> bit) & 1) << 1);
                let pat = (pa | (pb << 2) | (pc << 4)) as usize;
                hist[pat] += 1;
            }
        }

        // Compact nonzero entries (typically 10-25 out of 63!)
        let mut nz_pats = [(0usize, 0i32); 64];
        let mut n_nz = 0usize;
        let mut cur_wt = 0i32;
        for pat in 1..64usize {
            let cnt = hist[pat] as i32;
            if cnt != 0 {
                nz_pats[n_nz] = (pat, cnt);
                n_nz += 1;
                cur_wt += cnt * (self.cosets[0].wt[pat] as i32);
            }
        }

        let mut best_wt = cur_wt;
        let mut best_idx = 0usize;
        // Skip coset 0 (identity)
        for (idx, coset) in self.cosets.iter().enumerate().skip(1) {
            let mut wt = 0i32;
            for k in 0..n_nz {
                let (pat, cnt) = nz_pats[k];
                wt += cnt * (coset.wt[pat] as i32);
            }
            if wt < best_wt {
                best_wt = wt;
                best_idx = idx;
            }
        }
        (best_wt - cur_wt, best_idx)
    }

    /// Audit ALL 1,119 non-trivial right cosets of Sp(6, F2) / (Local^3 x S_3) on triple `(a, b, c)`.
    /// Returns `(min_delta_all, neg_all, zero_all, pos_all, min_delta_3q, neg_3q, zero_3q, pos_3q)`,
    /// where `*_3q` restricts to the 1,092 genuine 3-qubit cosets (`gates.len() >= 2`),
    /// excluding the 27 embedded 2-qubit cosets (`gates.len() == 1`).
    #[inline]
    pub fn audit_triple_all<const NW: usize, const TW: usize, const MW: usize>(
        &self,
        st: &State<NW, TW, MW>,
        a: usize,
        b: usize,
        c: usize,
    ) -> (i32, u64, u64, u64, i32, u64, u64, u64) {
        let mut active = st.q_wmask[a] | st.q_wmask[b] | st.q_wmask[c];
        if active == 0 {
            let n_all = (self.cosets.len() - 1) as u64;
            let n_3q = self.cosets.iter().skip(1).filter(|cs| cs.gates.len() >= 2).count() as u64;
            return (0, 0, n_all, 0, 0, 0, n_3q, 0);
        }
        let mut hist = [0u16; 64];
        while active != 0 {
            let w = active.trailing_zeros() as usize;
            active &= active - 1;
            let xa = st.qx[a][w];
            let za = st.qz[a][w];
            let xb = st.qx[b][w];
            let zb = st.qz[b][w];
            let xc = st.qx[c][w];
            let zc = st.qz[c][w];

            let mut nz = xa | za | xb | zb | xc | zc;
            while nz != 0 {
                let bit = nz.trailing_zeros() as usize;
                nz &= nz - 1;
                let pa = ((xa >> bit) & 1) | (((za >> bit) & 1) << 1);
                let pb = ((xb >> bit) & 1) | (((zb >> bit) & 1) << 1);
                let pc = ((xc >> bit) & 1) | (((zc >> bit) & 1) << 1);
                let pat = (pa | (pb << 2) | (pc << 4)) as usize;
                hist[pat] += 1;
            }
        }

        let mut nz_pats = [(0usize, 0i32); 64];
        let mut n_nz = 0usize;
        let mut cur_wt = 0i32;
        for pat in 1..64usize {
            let cnt = hist[pat] as i32;
            if cnt != 0 {
                nz_pats[n_nz] = (pat, cnt);
                n_nz += 1;
                cur_wt += cnt * (self.cosets[0].wt[pat] as i32);
            }
        }

        let mut min_all = i32::MAX;
        let mut neg_all = 0u64;
        let mut zero_all = 0u64;
        let mut pos_all = 0u64;

        let mut min_3q = i32::MAX;
        let mut neg_3q = 0u64;
        let mut zero_3q = 0u64;
        let mut pos_3q = 0u64;

        for coset in self.cosets.iter().skip(1) {
            let mut wt = 0i32;
            for k in 0..n_nz {
                let (pat, cnt) = nz_pats[k];
                wt += cnt * (coset.wt[pat] as i32);
            }
            let d = wt - cur_wt;
            if d < min_all {
                min_all = d;
            }
            if d < 0 {
                neg_all += 1;
            } else if d == 0 {
                zero_all += 1;
            } else {
                pos_all += 1;
            }
            if coset.gates.len() >= 2 {
                if d < min_3q {
                    min_3q = d;
                }
                if d < 0 {
                    neg_3q += 1;
                } else if d == 0 {
                    zero_3q += 1;
                } else {
                    pos_3q += 1;
                }
            }
        }
        (
            min_all, neg_all, zero_all, pos_all, min_3q, neg_3q, zero_3q, pos_3q,
        )
    }

    /// Find a random (reservoir-sampled) non-trivial Sp(6, F2) coset on `(a, b, c)` with:
    /// - `delta < 0` (always preferred if any exists), OR
    /// - `gates.len() >= min_gates` and `delta <= max_delta` (steps cleanly off ternary trees!).
    pub fn sample_triple_move<const NW: usize, const TW: usize, const MW: usize>(
        &self,
        st: &State<NW, TW, MW>,
        a: usize,
        b: usize,
        c: usize,
        min_gates: usize,
        max_delta: i32,
        rng: &mut crate::rng::Rng,
    ) -> Option<(i32, usize)> {
        let mut active = st.q_wmask[a] | st.q_wmask[b] | st.q_wmask[c];
        if active == 0 {
            return None;
        }
        let mut hist = [0u16; 64];
        while active != 0 {
            let w = active.trailing_zeros() as usize;
            active &= active - 1;
            let xa = st.qx[a][w];
            let za = st.qz[a][w];
            let xb = st.qx[b][w];
            let zb = st.qz[b][w];
            let xc = st.qx[c][w];
            let zc = st.qz[c][w];

            let mut nz = xa | za | xb | zb | xc | zc;
            while nz != 0 {
                let bit = nz.trailing_zeros() as usize;
                nz &= nz - 1;
                let pa = ((xa >> bit) & 1) | (((za >> bit) & 1) << 1);
                let pb = ((xb >> bit) & 1) | (((zb >> bit) & 1) << 1);
                let pc = ((xc >> bit) & 1) | (((zc >> bit) & 1) << 1);
                let pat = (pa | (pb << 2) | (pc << 4)) as usize;
                hist[pat] += 1;
            }
        }

        let mut nz_pats = [(0usize, 0i32); 64];
        let mut n_nz = 0usize;
        let mut cur_wt = 0i32;
        for pat in 1..64usize {
            let cnt = hist[pat] as i32;
            if cnt != 0 {
                nz_pats[n_nz] = (pat, cnt);
                n_nz += 1;
                cur_wt += cnt * (self.cosets[0].wt[pat] as i32);
            }
        }

        let mut best_neg = (0i32, 0usize);
        let mut best_cand_d = i32::MAX;
        let mut cand_idx = 0usize;
        let mut tie_cnt = 0usize;

        for (idx, coset) in self.cosets.iter().enumerate().skip(1) {
            let mut wt = 0i32;
            for k in 0..n_nz {
                let (pat, cnt) = nz_pats[k];
                wt += cnt * (coset.wt[pat] as i32);
            }
            let d = wt - cur_wt;
            if d < best_neg.0 {
                best_neg = (d, idx);
            } else if best_neg.0 == 0 && coset.gates.len() >= min_gates && d <= max_delta {
                if d < best_cand_d {
                    best_cand_d = d;
                    cand_idx = idx;
                    tie_cnt = 1;
                } else if d == best_cand_d {
                    tie_cnt += 1;
                    if rng.usize(tie_cnt) == 0 {
                        cand_idx = idx;
                    }
                }
            }
        }

        if best_neg.0 < 0 {
            Some(best_neg)
        } else if cand_idx != 0 {
            Some((best_cand_d, cand_idx))
        } else {
            None
        }
    }

    /// Apply coset `idx` to triple `(a, b, c)` using its exact 2-qubit gate sequence.
    #[inline]
    pub fn apply_coset<const NW: usize, const TW: usize, const MW: usize>(
        &self,
        st: &mut State<NW, TW, MW>,
        a: usize,
        b: usize,
        c: usize,
        idx: usize,
    ) {
        let qs = [a, b, c];
        for &(i, j, p, q) in &self.cosets[idx].gates {
            st.apply_clifford_2q(qs[i as usize], qs[j as usize], p, q);
        }
    }
}
