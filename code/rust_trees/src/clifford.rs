use std::sync::{
    Arc, Mutex,
    atomic::{AtomicI64, Ordering},
};
use std::time::{Duration, Instant};

use crate::problem::{PauliEncoding, SingleSpinProblem, Term, full_hamiltonian_terms};
use crate::rng::Rng;

/// Ultra-fast qubit-major bitset Clifford + Symplectic-Transvection + Majorana-Orbit Engine!
/// Supports:
/// 1. All 9 two-qubit Clifford transvections T_{P_a Q_b}
/// 2. All 27 three-qubit Clifford transvections T_{P_a Q_b R_c} (escapes 2-qubit local minima!)
/// 3. Exact 4-Majorana symplectic transvections T_{G_a G_b G_c G_d} (jumps OUT of ternary-tree class!)
/// 4. Exact Majorana pair swaps & site swaps
/// All moves are algebraically guaranteed to preserve exact pairwise anticommutation!
#[derive(Clone)]
pub struct CliffordEngine {
    pub n_qubits: usize,
    pub n_maj: usize,
    pub words: usize, // (n_terms + 63) / 64
    /// Qubit-major term bitsets: tx[q * words + w], tz[q * words + w]
    pub tx: Vec<u64>,
    pub tz: Vec<u64>,
    /// Optional weight-2 mask (for single-spin number terms, which count 2x!)
    pub w2_mask: Vec<u64>,
    pub has_w2: bool,
    /// Per-qubit weight contribution cache
    pub q_weight: Vec<i64>,
    pub total_cost: i64,
    /// Underlying Majorana representation (kept in exact sync!)
    pub enc: PauliEncoding,
    /// Single-spin term lookup (for O(1) Majorana swaps & 4-Majorana transvections)
    pub single_edges: Vec<(usize, usize, i32)>,
    pub maj_to_terms: Vec<Vec<usize>>,
}

/// The 9 non-trivial 2-qubit Pauli pairs (sxa, sza, sxb, szb) as 0/!0 masks.
const CLIFFORD_9: [(u64, u64, u64, u64); 9] = [
    (!0, 0, !0, 0),   // X_a X_b
    (!0, 0, 0, !0),   // X_a Z_b
    (!0, 0, !0, !0),  // X_a Y_b
    (0, !0, !0, 0),   // Z_a X_b
    (0, !0, 0, !0),   // Z_a Z_b
    (0, !0, !0, !0),  // Z_a Y_b
    (!0, !0, !0, 0),  // Y_a X_b
    (!0, !0, 0, !0),  // Y_a Z_b
    (!0, !0, !0, !0), // Y_a Y_b
];

/// Pauli mask helper: p in 0..3 -> (sx, sz) where 0=X, 1=Z, 2=Y
#[inline(always)]
fn pauli_mask(p: usize) -> (u64, u64) {
    match p {
        0 => (!0, 0),
        1 => (0, !0),
        _ => (!0, !0),
    }
}

#[inline(always)]
fn pauli_u8(p: usize) -> u8 {
    match p {
        0 => 1, // X
        1 => 2, // Z
        _ => 3, // Y
    }
}

impl CliffordEngine {
    pub fn new_single_spin(enc: PauliEncoding, prob: &SingleSpinProblem) -> Self {
        let n_qubits = enc.n_qubits;
        let n_maj = enc.n_maj;
        let n_terms = prob.edges.len();
        let words = (n_terms + 63) / 64;
        let mut tx = vec![0u64; n_qubits * words];
        let mut tz = vec![0u64; n_qubits * words];
        let mut w2_mask = vec![0u64; words];
        let mut maj_to_terms = vec![Vec::new(); n_maj];

        for (t_idx, &(m1, m2, w)) in prob.edges.iter().enumerate() {
            maj_to_terms[m1].push(t_idx);
            maj_to_terms[m2].push(t_idx);
            let tw = t_idx >> 6;
            let tbit = 1u64 << (t_idx & 63);
            if w == 2 {
                w2_mask[tw] |= tbit;
            }
            for q in 0..n_qubits {
                let p = enc.get_pauli(m1, q) ^ enc.get_pauli(m2, q);
                if (p & 1) != 0 {
                    tx[q * words + tw] |= tbit;
                }
                if (p & 2) != 0 {
                    tz[q * words + tw] |= tbit;
                }
            }
        }

        let mut eng = Self {
            n_qubits,
            n_maj,
            words,
            tx,
            tz,
            w2_mask,
            has_w2: true,
            q_weight: vec![0; n_qubits],
            total_cost: 0,
            enc,
            single_edges: prob.edges.clone(),
            maj_to_terms,
        };
        eng.recompute_weights();
        eng
    }

    pub fn new_full_spinful(enc: PauliEncoding, l: usize) -> Self {
        let n_qubits = enc.n_qubits;
        let n_maj = enc.n_maj;
        let terms = full_hamiltonian_terms(l);
        let n_terms = terms.len();
        let words = (n_terms + 63) / 64;
        let mut tx = vec![0u64; n_qubits * words];
        let mut tz = vec![0u64; n_qubits * words];

        for (t_idx, term) in terms.iter().enumerate() {
            let tw = t_idx >> 6;
            let tbit = 1u64 << (t_idx & 63);
            for q in 0..n_qubits {
                let p = match *term {
                    Term::Two(a, b) => enc.get_pauli(a, q) ^ enc.get_pauli(b, q),
                    Term::Four(a, b, c, d) => {
                        enc.get_pauli(a, q)
                            ^ enc.get_pauli(b, q)
                            ^ enc.get_pauli(c, q)
                            ^ enc.get_pauli(d, q)
                    }
                };
                if (p & 1) != 0 {
                    tx[q * words + tw] |= tbit;
                }
                if (p & 2) != 0 {
                    tz[q * words + tw] |= tbit;
                }
            }
        }

        let mut eng = Self {
            n_qubits,
            n_maj,
            words,
            tx,
            tz,
            w2_mask: vec![0u64; words],
            has_w2: false,
            q_weight: vec![0; n_qubits],
            total_cost: 0,
            enc,
            single_edges: Vec::new(),
            maj_to_terms: Vec::new(),
        };
        eng.recompute_weights();
        eng
    }

    fn recompute_weights(&mut self) {
        let w = self.words;
        let mut tot = 0i64;
        for q in 0..self.n_qubits {
            let mut qw = 0i64;
            let off = q * w;
            if self.has_w2 {
                for k in 0..w {
                    let act = self.tx[off + k] | self.tz[off + k];
                    qw += act.count_ones() as i64 + (act & self.w2_mask[k]).count_ones() as i64;
                }
            } else {
                for k in 0..w {
                    qw += (self.tx[off + k] | self.tz[off + k]).count_ones() as i64;
                }
            }
            self.q_weight[q] = qw;
            tot += qw;
        }
        self.total_cost = tot;
    }

    /// Evaluate exact delta cost for applying 2-qubit Clifford transvection `gate_idx` (0..9) on qubits (a, b).
    #[inline(always)]
    pub fn eval_2q(&self, a: usize, b: usize, gate_idx: usize) -> i64 {
        let (sxa, sza, sxb, szb) = CLIFFORD_9[gate_idx];
        let w = self.words;
        let oa = a * w;
        let ob = b * w;
        let mut new_ab = 0i64;

        if self.has_w2 {
            for k in 0..w {
                let xa = self.tx[oa + k];
                let za = self.tz[oa + k];
                let xb = self.tx[ob + k];
                let zb = self.tz[ob + k];
                let anti = ((xa & sza) ^ (za & sxa)) ^ ((xb & szb) ^ (zb & sxb));
                let nxa = xa ^ (anti & sxa);
                let nza = za ^ (anti & sza);
                let nxb = xb ^ (anti & sxb);
                let nzb = zb ^ (anti & szb);
                let acta = nxa | nza;
                let actb = nxb | nzb;
                let wm = self.w2_mask[k];
                new_ab += acta.count_ones() as i64
                    + actb.count_ones() as i64
                    + (acta & wm).count_ones() as i64
                    + (actb & wm).count_ones() as i64;
            }
        } else {
            for k in 0..w {
                let xa = self.tx[oa + k];
                let za = self.tz[oa + k];
                let xb = self.tx[ob + k];
                let zb = self.tz[ob + k];
                let anti = ((xa & sza) ^ (za & sxa)) ^ ((xb & szb) ^ (zb & sxb));
                let nxa = xa ^ (anti & sxa);
                let nza = za ^ (anti & sza);
                let nxb = xb ^ (anti & sxb);
                let nzb = zb ^ (anti & szb);
                new_ab += (nxa | nza).count_ones() as i64 + (nxb | nzb).count_ones() as i64;
            }
        }

        new_ab - (self.q_weight[a] + self.q_weight[b])
    }

    /// Apply 2-qubit Clifford transvection `gate_idx` (0..9) to BOTH term bitsets AND Majorana encoding!
    pub fn apply_2q(&mut self, a: usize, b: usize, gate_idx: usize) {
        let (sxa, sza, sxb, szb) = CLIFFORD_9[gate_idx];
        let w = self.words;
        let oa = a * w;
        let ob = b * w;
        let mut wa = 0i64;
        let mut wb = 0i64;

        for k in 0..w {
            let xa = self.tx[oa + k];
            let za = self.tz[oa + k];
            let xb = self.tx[ob + k];
            let zb = self.tz[ob + k];
            let anti = ((xa & sza) ^ (za & sxa)) ^ ((xb & szb) ^ (zb & sxb));
            let nxa = xa ^ (anti & sxa);
            let nza = za ^ (anti & sza);
            let nxb = xb ^ (anti & sxb);
            let nzb = zb ^ (anti & szb);
            self.tx[oa + k] = nxa;
            self.tz[oa + k] = nza;
            self.tx[ob + k] = nxb;
            self.tz[ob + k] = nzb;
            let acta = nxa | nza;
            let actb = nxb | nzb;
            wa += acta.count_ones() as i64;
            wb += actb.count_ones() as i64;
            if self.has_w2 {
                let wm = self.w2_mask[k];
                wa += (acta & wm).count_ones() as i64;
                wb += (actb & wm).count_ones() as i64;
            }
        }
        self.total_cost += (wa + wb) - (self.q_weight[a] + self.q_weight[b]);
        self.q_weight[a] = wa;
        self.q_weight[b] = wb;

        let pa_s = ((sxa != 0) as u8) | (((sza != 0) as u8) << 1);
        let pb_s = ((sxb != 0) as u8) | (((szb != 0) as u8) << 1);
        for m in 0..self.n_maj {
            let pa = self.enc.get_pauli(m, a);
            let pb = self.enc.get_pauli(m, b);
            let anti_a = ((pa & 1) & ((pa_s >> 1) & 1)) ^ (((pa >> 1) & 1) & (pa_s & 1));
            let anti_b = ((pb & 1) & ((pb_s >> 1) & 1)) ^ (((pb >> 1) & 1) & (pb_s & 1));
            if (anti_a ^ anti_b) != 0 {
                self.enc.set_pauli(m, a, pa ^ pa_s);
                self.enc.set_pauli(m, b, pb ^ pb_s);
            }
        }
    }

    /// Evaluate exact delta cost for 3-qubit Clifford transvection T_{P_a Q_b R_c} (pa, pb, pc in 0..3).
    #[inline(always)]
    pub fn eval_3q(&self, a: usize, b: usize, c: usize, pa: usize, pb: usize, pc: usize) -> i64 {
        let (sxa, sza) = pauli_mask(pa);
        let (sxb, szb) = pauli_mask(pb);
        let (sxc, szc) = pauli_mask(pc);
        let w = self.words;
        let oa = a * w;
        let ob = b * w;
        let oc = c * w;
        let mut new_abc = 0i64;

        if self.has_w2 {
            for k in 0..w {
                let xa = self.tx[oa + k];
                let za = self.tz[oa + k];
                let xb = self.tx[ob + k];
                let zb = self.tz[ob + k];
                let xc = self.tx[oc + k];
                let zc = self.tz[oc + k];
                let anti = ((xa & sza) ^ (za & sxa))
                    ^ ((xb & szb) ^ (zb & sxb))
                    ^ ((xc & szc) ^ (zc & sxc));
                let acta = (xa ^ (anti & sxa)) | (za ^ (anti & sza));
                let actb = (xb ^ (anti & sxb)) | (zb ^ (anti & szb));
                let actc = (xc ^ (anti & sxc)) | (zc ^ (anti & szc));
                let wm = self.w2_mask[k];
                new_abc += acta.count_ones() as i64
                    + actb.count_ones() as i64
                    + actc.count_ones() as i64
                    + (acta & wm).count_ones() as i64
                    + (actb & wm).count_ones() as i64
                    + (actc & wm).count_ones() as i64;
            }
        } else {
            for k in 0..w {
                let xa = self.tx[oa + k];
                let za = self.tz[oa + k];
                let xb = self.tx[ob + k];
                let zb = self.tz[ob + k];
                let xc = self.tx[oc + k];
                let zc = self.tz[oc + k];
                let anti = ((xa & sza) ^ (za & sxa))
                    ^ ((xb & szb) ^ (zb & sxb))
                    ^ ((xc & szc) ^ (zc & sxc));
                new_abc += ((xa ^ (anti & sxa)) | (za ^ (anti & sza))).count_ones() as i64
                    + ((xb ^ (anti & sxb)) | (zb ^ (anti & szb))).count_ones() as i64
                    + ((xc ^ (anti & sxc)) | (zc ^ (anti & szc))).count_ones() as i64;
            }
        }

        new_abc - (self.q_weight[a] + self.q_weight[b] + self.q_weight[c])
    }

    pub fn apply_3q(&mut self, a: usize, b: usize, c: usize, pa: usize, pb: usize, pc: usize) {
        let (sxa, sza) = pauli_mask(pa);
        let (sxb, szb) = pauli_mask(pb);
        let (sxc, szc) = pauli_mask(pc);
        let w = self.words;
        let oa = a * w;
        let ob = b * w;
        let oc = c * w;
        let (mut wa, mut wb, mut wc) = (0i64, 0i64, 0i64);

        for k in 0..w {
            let xa = self.tx[oa + k];
            let za = self.tz[oa + k];
            let xb = self.tx[ob + k];
            let zb = self.tz[ob + k];
            let xc = self.tx[oc + k];
            let zc = self.tz[oc + k];
            let anti = ((xa & sza) ^ (za & sxa))
                ^ ((xb & szb) ^ (zb & sxb))
                ^ ((xc & szc) ^ (zc & sxc));
            let nxa = xa ^ (anti & sxa);
            let nza = za ^ (anti & sza);
            let nxb = xb ^ (anti & sxb);
            let nzb = zb ^ (anti & szb);
            let nxc = xc ^ (anti & sxc);
            let nzc = zc ^ (anti & szc);
            self.tx[oa + k] = nxa;
            self.tz[oa + k] = nza;
            self.tx[ob + k] = nxb;
            self.tz[ob + k] = nzb;
            self.tx[oc + k] = nxc;
            self.tz[oc + k] = nzc;
            let acta = nxa | nza;
            let actb = nxb | nzb;
            let actc = nxc | nzc;
            wa += acta.count_ones() as i64;
            wb += actb.count_ones() as i64;
            wc += actc.count_ones() as i64;
            if self.has_w2 {
                let wm = self.w2_mask[k];
                wa += (acta & wm).count_ones() as i64;
                wb += (actb & wm).count_ones() as i64;
                wc += (actc & wm).count_ones() as i64;
            }
        }
        self.total_cost += (wa + wb + wc) - (self.q_weight[a] + self.q_weight[b] + self.q_weight[c]);
        self.q_weight[a] = wa;
        self.q_weight[b] = wb;
        self.q_weight[c] = wc;

        let pa_s = pauli_u8(pa);
        let pb_s = pauli_u8(pb);
        let pc_s = pauli_u8(pc);
        for m in 0..self.n_maj {
            let qa = self.enc.get_pauli(m, a);
            let qb = self.enc.get_pauli(m, b);
            let qc = self.enc.get_pauli(m, c);
            let aa = ((qa & 1) & ((pa_s >> 1) & 1)) ^ (((qa >> 1) & 1) & (pa_s & 1));
            let ab = ((qb & 1) & ((pb_s >> 1) & 1)) ^ (((qb >> 1) & 1) & (pb_s & 1));
            let ac = ((qc & 1) & ((pc_s >> 1) & 1)) ^ (((qc >> 1) & 1) & (pc_s & 1));
            if (aa ^ ab ^ ac) != 0 {
                self.enc.set_pauli(m, a, qa ^ pa_s);
                self.enc.set_pauli(m, b, qb ^ pb_s);
                self.enc.set_pauli(m, c, qc ^ pc_s);
            }
        }
    }

    /// Helper: update a single term `t_idx` in qubit-major bitsets (tx, tz, q_weight, total_cost)
    /// to match the current `self.enc` values of its Majoranas (single-spin mode).
    #[inline]
    fn refresh_single_term(&mut self, t_idx: usize) {
        let (m1, m2, weight) = self.single_edges[t_idx];
        let wi = weight as i64;
        let tw = t_idx >> 6;
        let tbit = 1u64 << (t_idx & 63);
        let nbit = !tbit;
        let w = self.words;

        for q in 0..self.n_qubits {
            let off = q * w + tw;
            let old_act = ((self.tx[off] | self.tz[off]) & tbit) != 0;
            let p = self.enc.get_pauli(m1, q) ^ self.enc.get_pauli(m2, q);
            let new_act = p != 0;
            if (p & 1) != 0 {
                self.tx[off] |= tbit;
            } else {
                self.tx[off] &= nbit;
            }
            if (p & 2) != 0 {
                self.tz[off] |= tbit;
            } else {
                self.tz[off] &= nbit;
            }
            if new_act != old_act {
                let delta = if new_act { wi } else { -wi };
                self.q_weight[q] += delta;
                self.total_cost += delta;
            }
        }
    }

    /// Fast O(1) exact delta for swapping Majoranas m1 and m2 (single-spin mode).
    pub fn eval_swap_maj_single(&self, m1: usize, m2: usize) -> i64 {
        if m1 == m2 {
            return 0;
        }
        let ew = self.enc.words;
        let mut delta = 0i64;
        for &t_idx in &self.maj_to_terms[m1] {
            let (a, b, w) = self.single_edges[t_idx];
            let other = if a == m1 { b } else { a };
            if other == m2 {
                continue;
            }
            let mut old_wt = 0i64;
            let mut new_wt = 0i64;
            for k in 0..ew {
                let xo = self.enc.x[other * ew + k];
                let zo = self.enc.z[other * ew + k];
                old_wt += ((self.enc.x[m1 * ew + k] ^ xo) | (self.enc.z[m1 * ew + k] ^ zo)).count_ones() as i64;
                new_wt += ((self.enc.x[m2 * ew + k] ^ xo) | (self.enc.z[m2 * ew + k] ^ zo)).count_ones() as i64;
            }
            delta += (w as i64) * (new_wt - old_wt);
        }
        for &t_idx in &self.maj_to_terms[m2] {
            let (a, b, w) = self.single_edges[t_idx];
            let other = if a == m2 { b } else { a };
            if other == m1 {
                continue;
            }
            let mut old_wt = 0i64;
            let mut new_wt = 0i64;
            for k in 0..ew {
                let xo = self.enc.x[other * ew + k];
                let zo = self.enc.z[other * ew + k];
                old_wt += ((self.enc.x[m2 * ew + k] ^ xo) | (self.enc.z[m2 * ew + k] ^ zo)).count_ones() as i64;
                new_wt += ((self.enc.x[m1 * ew + k] ^ xo) | (self.enc.z[m1 * ew + k] ^ zo)).count_ones() as i64;
            }
            delta += (w as i64) * (new_wt - old_wt);
        }
        delta
    }

    pub fn apply_swap_maj_single(&mut self, m1: usize, m2: usize) {
        if m1 == m2 {
            return;
        }
        let ew = self.enc.words;
        for k in 0..ew {
            self.enc.x.swap(m1 * ew + k, m2 * ew + k);
            self.enc.z.swap(m1 * ew + k, m2 * ew + k);
        }
        let t1 = self.maj_to_terms[m1].clone();
        let t2 = self.maj_to_terms[m2].clone();
        for t in t1 {
            self.refresh_single_term(t);
        }
        for t in t2 {
            self.refresh_single_term(t);
        }
    }

    /// Exact 4-Majorana symplectic transvection T_{u_S} where S = [a, b, c, d] (all distinct).
    /// Maps G_i -> G_i ^ u_S for i in S (fixes all other Majoranas!).
    /// Only changes terms with EXACTLY ONE endpoint in S!
    pub fn eval_4maj_single(&self, s: [usize; 4]) -> i64 {
        let ew = self.enc.words;
        let mut ux = [0u64; 8]; // supports up to 512 qubits (8*64)
        let mut uz = [0u64; 8];
        for k in 0..ew {
            ux[k] = self.enc.x[s[0] * ew + k]
                ^ self.enc.x[s[1] * ew + k]
                ^ self.enc.x[s[2] * ew + k]
                ^ self.enc.x[s[3] * ew + k];
            uz[k] = self.enc.z[s[0] * ew + k]
                ^ self.enc.z[s[1] * ew + k]
                ^ self.enc.z[s[2] * ew + k]
                ^ self.enc.z[s[3] * ew + k];
        }
        let mut delta = 0i64;
        for &m in &s {
            for &t_idx in &self.maj_to_terms[m] {
                let (e1, e2, w) = self.single_edges[t_idx];
                let other = if e1 == m { e2 } else { e1 };
                if other == s[0] || other == s[1] || other == s[2] || other == s[3] {
                    continue; // Both endpoints in S -> u_S cancels!
                }
                let mut old_wt = 0i64;
                let mut new_wt = 0i64;
                for k in 0..ew {
                    let tx = self.enc.x[m * ew + k] ^ self.enc.x[other * ew + k];
                    let tz = self.enc.z[m * ew + k] ^ self.enc.z[other * ew + k];
                    old_wt += (tx | tz).count_ones() as i64;
                    new_wt += ((tx ^ ux[k]) | (tz ^ uz[k])).count_ones() as i64;
                }
                delta += (w as i64) * (new_wt - old_wt);
            }
        }
        delta
    }

    pub fn apply_4maj_single(&mut self, s: [usize; 4]) {
        let ew = self.enc.words;
        let mut ux = [0u64; 8];
        let mut uz = [0u64; 8];
        for k in 0..ew {
            ux[k] = self.enc.x[s[0] * ew + k]
                ^ self.enc.x[s[1] * ew + k]
                ^ self.enc.x[s[2] * ew + k]
                ^ self.enc.x[s[3] * ew + k];
            uz[k] = self.enc.z[s[0] * ew + k]
                ^ self.enc.z[s[1] * ew + k]
                ^ self.enc.z[s[2] * ew + k]
                ^ self.enc.z[s[3] * ew + k];
        }
        for &m in &s {
            for k in 0..ew {
                self.enc.x[m * ew + k] ^= ux[k];
                self.enc.z[m * ew + k] ^= uz[k];
            }
        }
        let mut affected = Vec::with_capacity(24);
        for &m in &s {
            for &t_idx in &self.maj_to_terms[m] {
                let (e1, e2, _) = self.single_edges[t_idx];
                let other = if e1 == m { e2 } else { e1 };
                if other != s[0] && other != s[1] && other != s[2] && other != s[3] {
                    affected.push(t_idx);
                }
            }
        }
        for t in affected {
            self.refresh_single_term(t);
        }
    }

    /// Exhaustive steepest-descent over ALL 2-qubit Cliffords (+ Majorana swaps & local 4-Maj transvections in single-spin)!
    pub fn greedy_2q_descent(&mut self) -> i64 {
        let n = self.n_qubits;
        loop {
            let mut best_d = 0i64;
            let mut best_abg = (0usize, 0usize, 0usize);
            for a in 0..n {
                for b in (a + 1)..n {
                    for g in 0..9 {
                        let d = self.eval_2q(a, b, g);
                        if d < best_d {
                            best_d = d;
                            best_abg = (a, b, g);
                        }
                    }
                }
            }
            if best_d < 0 {
                self.apply_2q(best_abg.0, best_abg.1, best_abg.2);
                continue;
            }

            // In single-spin mode, also sweep all-pairs Majorana swaps and adjacent-site 4-Majorana transvections!
            if !self.single_edges.is_empty() {
                let mut m_imp = false;
                for m1 in 0..self.n_maj {
                    let mut bd = 0i64;
                    let mut bm2 = 0;
                    for m2 in (m1 + 1)..self.n_maj {
                        let d = self.eval_swap_maj_single(m1, m2);
                        if d < bd {
                            bd = d;
                            bm2 = m2;
                        }
                    }
                    if bd < 0 {
                        self.apply_swap_maj_single(m1, bm2);
                        m_imp = true;
                    }
                }
                if m_imp {
                    continue;
                }

                // Sweep all adjacent-bond 4-Majorana transvections (the 4 Majoranas of bond <u,v>)!
                let mut f_imp = false;
                for &(e1, e2, w) in &self.single_edges.clone() {
                    if w == 1 && (e1 & 1) == 0 {
                        let u = e1 >> 1;
                        let v = e2 >> 1;
                        let quad = [2 * u, 2 * u + 1, 2 * v, 2 * v + 1];
                        let d = self.eval_4maj_single(quad);
                        if d < 0 {
                            self.apply_4maj_single(quad);
                            f_imp = true;
                        }
                    }
                }
                if f_imp {
                    continue;
                }
            }
            break;
        }
        self.total_cost
    }

    /// Deep Non-Tree Escape Parallel Tempering (2q Cliffords + 3q Cliffords + 4-Majorana transvections + Majorana swaps)!
    pub fn deep_nontree_pt_single(
        base_encs: Vec<PauliEncoding>,
        prob: &SingleSpinProblem,
        threads: usize,
        duration_secs: u64,
        seed: u64,
    ) -> (i64, PauliEncoding) {
        let start = Instant::now();
        let deadline = start + Duration::from_secs(duration_secs);
        let n_rep = threads.max(2);
        let t_min = 0.20f64;
        let t_max = if prob.l <= 8 { 3.2f64 } else { 2.4f64 };
        let temps: Vec<f64> = (0..n_rep)
            .map(|i| t_min * (t_max / t_min).powf(i as f64 / (n_rep - 1) as f64))
            .collect();

        let g_best_cost = Arc::new(AtomicI64::new(i64::MAX));
        let g_best_enc: Arc<Mutex<Option<PauliEncoding>>> = Arc::new(Mutex::new(None));

        let mut replicas: Vec<(CliffordEngine, Rng)> = Vec::with_capacity(n_rep);
        for tid in 0..n_rep {
            let rng = Rng::new(seed ^ ((tid as u64 + 31).wrapping_mul(0x9e3779b97f4a7c15)));
            let mut eng = CliffordEngine::new_single_spin(base_encs[tid % base_encs.len()].clone(), prob);
            let c = eng.greedy_2q_descent();
            if c < g_best_cost.load(Ordering::Relaxed) {
                g_best_cost.store(c, Ordering::Relaxed);
                *g_best_enc.lock().unwrap() = Some(eng.enc.clone());
            }
            replicas.push((eng, rng));
        }

        // Precompute lattice bond quads and 2x2 plaquette quads for structured 4-Majorana transvections!
        let l = prob.l;
        let mut bond_quads: Vec<[usize; 4]> = Vec::new();
        for r in 0..l {
            for c in 0..l {
                let u = r * l + c;
                if c + 1 < l {
                    let v = r * l + c + 1;
                    bond_quads.push([2 * u, 2 * u + 1, 2 * v, 2 * v + 1]);
                }
                if r + 1 < l {
                    let v = (r + 1) * l + c;
                    bond_quads.push([2 * u, 2 * u + 1, 2 * v, 2 * v + 1]);
                }
            }
        }
        let mut plaq_quads: Vec<[usize; 4]> = Vec::new();
        for r in 0..(l - 1) {
            for c in 0..(l - 1) {
                let a = r * l + c;
                let b = r * l + c + 1;
                let d = (r + 1) * l + c;
                let e = (r + 1) * l + c + 1;
                plaq_quads.push([2 * a, 2 * b + 1, 2 * d, 2 * e + 1]);
                plaq_quads.push([2 * a + 1, 2 * b, 2 * d + 1, 2 * e]);
                plaq_quads.push([2 * a, 2 * b, 2 * d, 2 * e]);
                plaq_quads.push([2 * a + 1, 2 * b + 1, 2 * d + 1, 2 * e + 1]);
            }
        }

        let steps_per_round = if l <= 8 { 25_000 } else { 15_000 };
        let mut master_rng = Rng::new(seed ^ 0xabcdef1234567890);
        let mut round = 0usize;

        while Instant::now() < deadline {
            round += 1;
            std::thread::scope(|s| {
                for (tid, (eng, rng)) in replicas.iter_mut().enumerate() {
                    let temp = temps[tid];
                    let inv_t = 1.0 / temp;
                    let g_c = Arc::clone(&g_best_cost);
                    let g_e = Arc::clone(&g_best_enc);
                    let bq = &bond_quads;
                    let pq = &plaq_quads;
                    s.spawn(move || {
                        let n = eng.n_qubits;
                        let n_maj = eng.n_maj;
                        let mut bc = eng.total_cost;
                        let mut be: Option<PauliEncoding> = None;

                        for _ in 0..steps_per_round {
                            let r = rng.gen_usize(1000);
                            if r < 480 {
                                // 2-qubit Clifford transvection
                                let a = rng.gen_usize(n);
                                let mut b = rng.gen_usize(n - 1);
                                if b >= a {
                                    b += 1;
                                }
                                let (a, b) = if a < b { (a, b) } else { (b, a) };
                                let g = rng.gen_usize(9);
                                let d = eng.eval_2q(a, b, g);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    eng.apply_2q(a, b, g);
                                }
                            } else if r < 680 {
                                // 3-qubit Clifford transvection!
                                let a = rng.gen_usize(n);
                                let mut b = rng.gen_usize(n - 1);
                                if b >= a {
                                    b += 1;
                                }
                                let mut c = rng.gen_usize(n - 2);
                                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                                if c >= lo {
                                    c += 1;
                                }
                                if c >= hi {
                                    c += 1;
                                }
                                let pa = rng.gen_usize(3);
                                let pb = rng.gen_usize(3);
                                let pc = rng.gen_usize(3);
                                let d = eng.eval_3q(a, b, c, pa, pb, pc);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    eng.apply_3q(a, b, c, pa, pb, pc);
                                }
                            } else if r < 860 {
                                // 4-Majorana symplectic transvection (structured bond/plaquette OR random quad!)
                                let quad = if r < 750 {
                                    bq[rng.gen_usize(bq.len())]
                                } else if r < 820 {
                                    pq[rng.gen_usize(pq.len())]
                                } else {
                                    let a = rng.gen_usize(n_maj);
                                    let mut b = rng.gen_usize(n_maj - 1);
                                    if b >= a {
                                        b += 1;
                                    }
                                    let mut c = rng.gen_usize(n_maj - 2);
                                    let mut d_m = rng.gen_usize(n_maj - 3);
                                    let mut arr = [a, b];
                                    arr.sort_unstable();
                                    if c >= arr[0] {
                                        c += 1;
                                    }
                                    if c >= arr[1] {
                                        c += 1;
                                    }
                                    let mut arr3 = [arr[0], arr[1], c];
                                    arr3.sort_unstable();
                                    if d_m >= arr3[0] {
                                        d_m += 1;
                                    }
                                    if d_m >= arr3[1] {
                                        d_m += 1;
                                    }
                                    if d_m >= arr3[2] {
                                        d_m += 1;
                                    }
                                    [arr3[0], arr3[1], arr3[2], d_m]
                                };
                                let d = eng.eval_4maj_single(quad);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    eng.apply_4maj_single(quad);
                                }
                            } else {
                                // Majorana pair swap
                                let m1 = rng.gen_usize(n_maj);
                                let m2 = rng.gen_usize(n_maj);
                                if m1 != m2 {
                                    let d = eng.eval_swap_maj_single(m1, m2);
                                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                        eng.apply_swap_maj_single(m1, m2);
                                    }
                                }
                            }

                            if eng.total_cost < bc {
                                bc = eng.total_cost;
                                be = Some(eng.enc.clone());
                            }
                        }

                        if (round % 4 == 0 && tid < 4) || bc < g_c.load(Ordering::Relaxed) + 3 {
                            let pc = eng.greedy_2q_descent();
                            if pc < bc {
                                bc = pc;
                                be = Some(eng.enc.clone());
                            }
                        }

                        if bc < g_c.load(Ordering::Relaxed) {
                            let mut guard = g_e.lock().unwrap();
                            if bc < g_c.load(Ordering::Relaxed) {
                                g_c.store(bc, Ordering::Relaxed);
                                *guard = Some(be.unwrap_or_else(|| eng.enc.clone()));
                                println!(
                                    "[nontree-PT L={} t={:.1}s rd={} rep={} T={:.2}] NEW BEST single={} (2x={})",
                                    prob.l,
                                    start.elapsed().as_secs_f64(),
                                    round,
                                    tid,
                                    temp,
                                    bc,
                                    2 * bc
                                );
                            }
                        }
                    });
                }
            });

            // Replica exchange
            let offset = round & 1;
            let mut i = offset;
            while i + 1 < n_rep {
                let c1 = replicas[i].0.total_cost as f64;
                let c2 = replicas[i + 1].0.total_cost as f64;
                let log_acc = (1.0 / temps[i] - 1.0 / temps[i + 1]) * (c1 - c2);
                if log_acc >= 0.0 || master_rng.gen_f64() < log_acc.exp() {
                    let (left, right) = replicas.split_at_mut(i + 1);
                    std::mem::swap(&mut left[i].0, &mut right[0].0);
                }
                i += 2;
            }
        }

        let best_enc = g_best_enc.lock().unwrap().take().unwrap();
        best_enc.verify_valid().expect("nontree-PT valid");
        let exact = best_enc.single_spin_cost(prob);
        println!(
            "[nontree-PT summary L={}] rounds={}, final single={} (2x={})",
            prob.l, round, exact, 2 * exact
        );
        (exact, best_enc)
    }

    /// Targeted Co-Occurring 3-Qubit Greedy Descent:
    /// Finds all heavy Hamiltonian terms (wt >= min_wt), extracts qubit triples co-occurring in them,
    /// and sweeps all 27 3-qubit Clifford transvections T_{P_a Q_b R_c} on those triples!
    pub fn greedy_targeted_3q_descent(&mut self, min_wt: usize, max_triples: usize, rng: &mut Rng) -> i64 {
        let mut triples: Vec<(usize, usize, usize)> = Vec::new();
        for &(m1, m2, _) in &self.single_edges {
            let mut active = Vec::with_capacity(16);
            for q in 0..self.n_qubits {
                if (self.enc.get_pauli(m1, q) ^ self.enc.get_pauli(m2, q)) != 0 {
                    active.push(q);
                }
            }
            if active.len() >= min_wt && active.len() <= 12 {
                let k = active.len();
                for i in 0..k {
                    for j in (i + 1)..k {
                        for h in (j + 1)..k {
                            triples.push((active[i], active[j], active[h]));
                        }
                    }
                }
            }
        }
        triples.sort_unstable();
        triples.dedup();
        if triples.len() > max_triples {
            rng.shuffle(&mut triples);
            triples.truncate(max_triples);
        }
        for &(a, b, c) in &triples {
            let mut best_d = 0i64;
            let mut best_p = (0, 0, 0);
            for pa in 0..3 {
                for pb in 0..3 {
                    for pc in 0..3 {
                        let d = self.eval_3q(a, b, c, pa, pb, pc);
                        if d < best_d {
                            best_d = d;
                            best_p = (pa, pb, pc);
                        }
                    }
                }
            }
            if best_d < 0 {
                self.apply_3q(a, b, c, best_p.0, best_p.1, best_p.2);
            }
        }
        self.total_cost
    }

    /// High-Barrier Non-Tree Ruin-and-Polish ILS (explicitly breaks out of ternary trees by applying
    /// 2..8 targeted 4-Majorana transvections + co-occurring 3-qubit transvections allowing +4..+20 barrier
    /// jumps, then deeply polishing with 2q + targeted-3q + Majorana swaps + 4-Maj!).
    pub fn nontree_barrier_ils_single(
        base_enc: PauliEncoding,
        prob: &SingleSpinProblem,
        threads: usize,
        duration_secs: u64,
        seed: u64,
    ) -> (i64, PauliEncoding) {
        let start = Instant::now();
        let deadline = start + Duration::from_secs(duration_secs);
        let g_best_cost = Arc::new(AtomicI64::new(base_enc.single_spin_cost(prob)));
        let g_best_enc: Arc<Mutex<PauliEncoding>> = Arc::new(Mutex::new(base_enc.clone()));
        let l = prob.l;

        // Precompute structured quads: bond quads, plaquette quads, and adjacent-3-site quads
        let mut quads: Vec<[usize; 4]> = Vec::new();
        for r in 0..l {
            for c in 0..l {
                let u = r * l + c;
                if c + 1 < l {
                    let v = r * l + c + 1;
                    quads.push([2 * u, 2 * u + 1, 2 * v, 2 * v + 1]);
                }
                if r + 1 < l {
                    let v = (r + 1) * l + c;
                    quads.push([2 * u, 2 * u + 1, 2 * v, 2 * v + 1]);
                }
            }
        }
        for r in 0..(l - 1) {
            for c in 0..(l - 1) {
                let a = r * l + c;
                let b = r * l + c + 1;
                let d = (r + 1) * l + c;
                let e = (r + 1) * l + c + 1;
                quads.push([2 * a, 2 * b + 1, 2 * d, 2 * e + 1]);
                quads.push([2 * a + 1, 2 * b, 2 * d + 1, 2 * e]);
                quads.push([2 * a, 2 * b, 2 * d, 2 * e]);
                quads.push([2 * a + 1, 2 * b + 1, 2 * d + 1, 2 * e + 1]);
            }
        }

        std::thread::scope(|s| {
            for tid in 0..threads {
                let g_c = Arc::clone(&g_best_cost);
                let g_e = Arc::clone(&g_best_enc);
                let quads_ref = &quads;
                s.spawn(move || {
                    let mut rng = Rng::new(seed ^ ((tid as u64 + 73).wrapping_mul(0x9e3779b97f4a7c15)));
                    let mut iter = 0usize;
                    while Instant::now() < deadline {
                        iter += 1;
                        let cur_enc = g_e.lock().unwrap().clone();
                        let mut eng = CliffordEngine::new_single_spin(cur_enc, prob);

                        // Targeted kick OUT of the ternary-tree basin:
                        // Apply 1..5 structured 4-Maj transvections + 1..4 co-occurring 3q transvections!
                        let n_4m = 1 + (iter + tid) % 4;
                        for _ in 0..n_4m {
                            let q = quads_ref[rng.gen_usize(quads_ref.len())];
                            eng.apply_4maj_single(q);
                        }
                        let n_3q = 1 + (iter / 2 + tid) % 4;
                        for _ in 0..n_3q {
                            // Pick a heavy edge and 3 qubits on its support!
                            let e_idx = rng.gen_usize(eng.single_edges.len());
                            let (m1, m2, _) = eng.single_edges[e_idx];
                            let mut act = Vec::new();
                            for q in 0..eng.n_qubits {
                                if (eng.enc.get_pauli(m1, q) ^ eng.enc.get_pauli(m2, q)) != 0 {
                                    act.push(q);
                                }
                            }
                            if act.len() >= 3 {
                                rng.shuffle(&mut act);
                                eng.apply_3q(
                                    act[0],
                                    act[1],
                                    act[2],
                                    rng.gen_usize(3),
                                    rng.gen_usize(3),
                                    rng.gen_usize(3),
                                );
                            }
                        }

                        // Medium-T short SA burst (allowing +4..+12 barrier crossings!)
                        let burst_steps = if l <= 8 { 15_000 } else { 8_000 };
                        let t0 = 5.5f64;
                        let t1 = 0.25f64;
                        let ratio = (t1 / t0).powf(1.0 / burst_steps as f64);
                        let mut temp = t0;
                        let n = eng.n_qubits;
                        let n_maj = eng.n_maj;
                        for _ in 0..burst_steps {
                            let r = rng.gen_usize(100);
                            if r < 55 {
                                let a = rng.gen_usize(n);
                                let mut b = rng.gen_usize(n - 1);
                                if b >= a {
                                    b += 1;
                                }
                                let (a, b) = if a < b { (a, b) } else { (b, a) };
                                let g = rng.gen_usize(9);
                                let d = eng.eval_2q(a, b, g);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) / temp).exp() {
                                    eng.apply_2q(a, b, g);
                                }
                            } else if r < 80 {
                                let q = quads_ref[rng.gen_usize(quads_ref.len())];
                                let d = eng.eval_4maj_single(q);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) / temp).exp() {
                                    eng.apply_4maj_single(q);
                                }
                            } else {
                                let m1 = rng.gen_usize(n_maj);
                                let m2 = rng.gen_usize(n_maj);
                                if m1 != m2 {
                                    let d = eng.eval_swap_maj_single(m1, m2);
                                    if d <= 0 || rng.gen_f64() < (-(d as f64) / temp).exp() {
                                        eng.apply_swap_maj_single(m1, m2);
                                    }
                                }
                            }
                            temp *= ratio;
                        }

                        // Deep polish: alternate exhaustive 2q+swap+4maj AND targeted co-occurring 3q!
                        loop {
                            let c_before = eng.total_cost;
                            eng.greedy_2q_descent();
                            eng.greedy_targeted_3q_descent(if l <= 8 { 4 } else { 5 }, 1500, &mut rng);
                            if eng.total_cost >= c_before {
                                break;
                            }
                        }

                        if eng.total_cost < g_c.load(Ordering::Relaxed) {
                            let mut guard = g_e.lock().unwrap();
                            if eng.total_cost < g_c.load(Ordering::Relaxed) {
                                g_c.store(eng.total_cost, Ordering::Relaxed);
                                *guard = eng.enc.clone();
                                println!(
                                    "[barrier-ILS L={} t={:.1}s tid={} iter={}] NEW BEST single={} (2x={})",
                                    l,
                                    start.elapsed().as_secs_f64(),
                                    tid,
                                    iter,
                                    eng.total_cost,
                                    2 * eng.total_cost
                                );
                            }
                        }
                    }
                });
            }
        });

        let best = g_best_enc.lock().unwrap().clone();
        best.verify_valid().expect("barrier-ILS valid");
        let exact = best.single_spin_cost(prob);
        println!("[barrier-ILS summary L={}] final single={} (2x={})", l, exact, 2 * exact);
        (exact, best)
    }

    pub fn clifford_sa_polish(&mut self, steps: usize, t_start: f64, t_end: f64, rng: &mut Rng) -> i64 {
        self.greedy_2q_descent();
        let mut best_cost = self.total_cost;
        let mut best_enc = self.enc.clone();
        let mut best_tx = self.tx.clone();
        let mut best_tz = self.tz.clone();
        let mut best_qw = self.q_weight.clone();

        let n = self.n_qubits;
        let ratio = (t_end / t_start).powf(1.0 / (steps.max(1) as f64));
        let mut temp = t_start;

        for step in 0..steps {
            let a = rng.gen_usize(n);
            let mut b = rng.gen_usize(n - 1);
            if b >= a {
                b += 1;
            }
            let (a, b) = if a < b { (a, b) } else { (b, a) };
            let g = rng.gen_usize(9);
            let d = self.eval_2q(a, b, g);
            if d <= 0 || rng.gen_f64() < (-(d as f64) / temp).exp() {
                self.apply_2q(a, b, g);
                if self.total_cost < best_cost {
                    best_cost = self.total_cost;
                    best_enc = self.enc.clone();
                    best_tx = self.tx.clone();
                    best_tz = self.tz.clone();
                    best_qw = self.q_weight.clone();
                }
            }
            temp *= ratio;
            if (step + 1) % 25_000 == 0 {
                let c = self.greedy_2q_descent();
                if c < best_cost {
                    best_cost = c;
                    best_enc = self.enc.clone();
                    best_tx = self.tx.clone();
                    best_tz = self.tz.clone();
                    best_qw = self.q_weight.clone();
                }
            }
        }

        self.enc = best_enc;
        self.tx = best_tx;
        self.tz = best_tz;
        self.q_weight = best_qw;
        self.total_cost = best_cost;
        self.greedy_2q_descent()
    }
}
