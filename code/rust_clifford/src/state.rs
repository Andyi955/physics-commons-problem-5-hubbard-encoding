use crate::problem::{Mode, Problem};
use std::fs;
use std::io::Write;
use std::path::Path;

/// Pauli encoding for 2-qubit Clifford gates C(P_a, Q_b):
/// 0 => X (x=1, z=0)
/// 1 => Y (x=1, z=1)
/// 2 => Z (x=0, z=1)
#[inline(always)]
fn pauli_masks(p: u8) -> (u64, u64) {
    match p {
        0 => (!0u64, 0u64),
        1 => (!0u64, !0u64),
        _ => (0u64, !0u64),
    }
}

#[derive(Clone)]
pub struct State<const NW: usize, const TW: usize, const MW: usize> {
    pub n_qubits: usize,
    pub n_majs: usize,
    pub n_terms: usize,
    pub cost: i32,

    // Qubit-major view (fast for 2-qubit Clifford moves)
    pub qx: Vec<[u64; TW]>,
    pub qz: Vec<[u64; TW]>,
    pub q_wmask: Vec<u64>,
    pub q_cnt: Vec<[i32; 3]>, // [X, Y, Z] counts per qubit
    pub qm_x: Vec<[u64; MW]>,
    pub qm_z: Vec<[u64; MW]>,

    // Majorana-major & Term-major view (fast for Majorana swaps / reflections)
    pub mx: Vec<[u64; NW]>,
    pub mz: Vec<[u64; NW]>,
    pub tx: Vec<[u64; NW]>,
    pub tz: Vec<[u64; NW]>,
    pub twt: Vec<i32>,
}

impl<const NW: usize, const TW: usize, const MW: usize> State<NW, TW, MW> {
    pub fn from_majoranas(prob: &Problem, mx: Vec<[u64; NW]>, mz: Vec<[u64; NW]>) -> Self {
        assert_eq!(mx.len(), prob.n_majs);
        assert_eq!(mz.len(), prob.n_majs);
        assert!(prob.n_qubits <= NW * 64);
        assert!(prob.terms.len() <= TW * 64);
        assert!(TW <= 64);
        assert!(prob.n_majs <= MW * 64);

        let n_qubits = prob.n_qubits;
        let n_majs = prob.n_majs;
        let n_terms = prob.terms.len();

        let mut st = Self {
            n_qubits,
            n_majs,
            n_terms,
            cost: 0,
            qx: vec![[0u64; TW]; n_qubits],
            qz: vec![[0u64; TW]; n_qubits],
            q_wmask: vec![0u64; n_qubits],
            q_cnt: vec![[0i32; 3]; n_qubits],
            qm_x: vec![[0u64; MW]; n_qubits],
            qm_z: vec![[0u64; MW]; n_qubits],
            mx,
            mz,
            tx: vec![[0u64; NW]; n_terms],
            tz: vec![[0u64; NW]; n_terms],
            twt: vec![0i32; n_terms],
        };
        st.rebuild_terms_from_majs(prob);
        st.sync_to_qubit_view();
        st
    }

    pub fn rebuild_terms_from_majs(&mut self, prob: &Problem) {
        let mut total = 0i32;
        for (ti, term) in prob.terms.iter().enumerate() {
            let mut x = [0u64; NW];
            let mut z = [0u64; NW];
            for idx in 0..term.len as usize {
                let m = term.majs[idx] as usize;
                for w in 0..NW {
                    x[w] ^= self.mx[m][w];
                    z[w] ^= self.mz[m][w];
                }
            }
            let mut wt = 0i32;
            for w in 0..NW {
                wt += (x[w] | z[w]).count_ones() as i32;
            }
            self.tx[ti] = x;
            self.tz[ti] = z;
            self.twt[ti] = wt;
            total += wt;
        }
        self.cost = total;
    }

    /// Build qubit-major (qx, qz, q_wmask, q_cnt, qm_x, qm_z) from (mx, mz, tx, tz).
    pub fn sync_to_qubit_view(&mut self) {
        for q in 0..self.n_qubits {
            self.qx[q] = [0u64; TW];
            self.qz[q] = [0u64; TW];
            self.qm_x[q] = [0u64; MW];
            self.qm_z[q] = [0u64; MW];
        }

        // Transpose tx, tz -> qx, qz
        for t in 0..self.n_terms {
            let tw = t >> 6;
            let tbit = 1u64 << (t & 63);
            for nw in 0..NW {
                let mut xw = self.tx[t][nw];
                while xw != 0 {
                    let b = xw.trailing_zeros() as usize;
                    xw &= xw - 1;
                    self.qx[(nw << 6) + b][tw] |= tbit;
                }
                let mut zw = self.tz[t][nw];
                while zw != 0 {
                    let b = zw.trailing_zeros() as usize;
                    zw &= zw - 1;
                    self.qz[(nw << 6) + b][tw] |= tbit;
                }
            }
        }

        // Transpose mx, mz -> qm_x, qm_z
        for m in 0..self.n_majs {
            let mw = m >> 6;
            let mbit = 1u64 << (m & 63);
            for nw in 0..NW {
                let mut xw = self.mx[m][nw];
                while xw != 0 {
                    let b = xw.trailing_zeros() as usize;
                    xw &= xw - 1;
                    self.qm_x[(nw << 6) + b][mw] |= mbit;
                }
                let mut zw = self.mz[m][nw];
                while zw != 0 {
                    let b = zw.trailing_zeros() as usize;
                    zw &= zw - 1;
                    self.qm_z[(nw << 6) + b][mw] |= mbit;
                }
            }
        }

        // Recompute q_wmask, q_cnt, cost
        let mut total = 0i32;
        for q in 0..self.n_qubits {
            let mut wm = 0u64;
            let mut cx = 0i32;
            let mut cy = 0i32;
            let mut cz = 0i32;
            for w in 0..TW {
                let x = self.qx[q][w];
                let z = self.qz[q][w];
                if (x | z) != 0 {
                    wm |= 1u64 << w;
                    cx += (x & !z).count_ones() as i32;
                    cy += (x & z).count_ones() as i32;
                    cz += (!x & z).count_ones() as i32;
                }
            }
            self.q_wmask[q] = wm;
            self.q_cnt[q] = [cx, cy, cz];
            total += cx + cy + cz;
        }
        self.cost = total;
    }

    /// Build Majorana-major (mx, mz) and term-major (tx, tz, twt) from qubit-major (qm_x, qm_z).
    pub fn sync_to_maj_view(&mut self, prob: &Problem) {
        for m in 0..self.n_majs {
            self.mx[m] = [0u64; NW];
            self.mz[m] = [0u64; NW];
        }
        for q in 0..self.n_qubits {
            let nw = q >> 6;
            let qbit = 1u64 << (q & 63);
            for mw in 0..MW {
                let mut xw = self.qm_x[q][mw];
                while xw != 0 {
                    let b = xw.trailing_zeros() as usize;
                    xw &= xw - 1;
                    self.mx[(mw << 6) + b][nw] |= qbit;
                }
                let mut zw = self.qm_z[q][mw];
                while zw != 0 {
                    let b = zw.trailing_zeros() as usize;
                    zw &= zw - 1;
                    self.mz[(mw << 6) + b][nw] |= qbit;
                }
            }
        }
        self.rebuild_terms_from_majs(prob);
    }

    /// Exact delta C for all 9 two-qubit Clifford gates C(P_a, Q_b), p,q in {0=X,1=Y,2=Z}.
    #[inline(always)]
    pub fn eval_pair_9(&self, a: usize, b: usize) -> [[i32; 3]; 3] {
        let mut mask = self.q_wmask[a] & self.q_wmask[b];
        let mut m = [[0i32; 3]; 3];
        if mask != 0 {
            let qxa = &self.qx[a];
            let qza = &self.qz[a];
            let qxb = &self.qx[b];
            let qzb = &self.qz[b];
            while mask != 0 {
                let w = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let xa = qxa[w];
                let za = qza[w];
                let xb = qxb[w];
                let zb = qzb[w];
                let ax = xa & !za;
                let ay = xa & za;
                let az = !xa & za;
                let bx = xb & !zb;
                let by = xb & zb;
                let bz = !xb & zb;
                m[0][0] += (ax & bx).count_ones() as i32;
                m[0][1] += (ax & by).count_ones() as i32;
                m[0][2] += (ax & bz).count_ones() as i32;
                m[1][0] += (ay & bx).count_ones() as i32;
                m[1][1] += (ay & by).count_ones() as i32;
                m[1][2] += (ay & bz).count_ones() as i32;
                m[2][0] += (az & bx).count_ones() as i32;
                m[2][1] += (az & by).count_ones() as i32;
                m[2][2] += (az & bz).count_ones() as i32;
            }
        }

        let ca = self.q_cnt[a];
        let cb = self.q_cnt[b];
        let row = [
            m[0][0] + m[0][1] + m[0][2],
            m[1][0] + m[1][1] + m[1][2],
            m[2][0] + m[2][1] + m[2][2],
        ];
        let col = [
            m[0][0] + m[1][0] + m[2][0],
            m[0][1] + m[1][1] + m[2][1],
            m[0][2] + m[1][2] + m[2][2],
        ];
        let ni_b = [cb[0] - col[0], cb[1] - col[1], cb[2] - col[2]];
        let np_i = [ca[0] - row[0], ca[1] - row[1], ca[2] - row[2]];
        let sum_ni_b = ni_b[0] + ni_b[1] + ni_b[2];
        let sum_np_i = np_i[0] + np_i[1] + np_i[2];

        let mut delta = [[0i32; 3]; 3];
        for p in 0..3 {
            let base_b = sum_np_i - np_i[p];
            let rp = row[p];
            for q in 0..3 {
                let dw_a = (sum_ni_b - ni_b[q]) - (rp - m[p][q]);
                let dw_b = base_b - (col[q] - m[p][q]);
                delta[p][q] = dw_a + dw_b;
            }
        }
        delta
    }

    /// Fast best (delta, p, q) over the 9 gates on (a, b).
    /// Returns (i32::MAX, 0, 0) immediately if qubits a and b share no active terms.
    #[inline(always)]
    pub fn eval_pair_best_overlap(&self, a: usize, b: usize) -> (i32, u8, u8) {
        if (self.q_wmask[a] & self.q_wmask[b]) == 0 {
            return (i32::MAX, 0, 0);
        }
        let d = self.eval_pair_9(a, b);
        let mut best_d = d[0][0];
        let mut bp = 0u8;
        let mut bq = 0u8;
        for p in 0..3 {
            for q in 0..3 {
                if d[p][q] < best_d {
                    best_d = d[p][q];
                    bp = p as u8;
                    bq = q as u8;
                }
            }
        }
        (best_d, bp, bq)
    }

    /// Apply 2-qubit Clifford C(P_a, Q_b) in-place to qubit-major term & Majorana bitsets.
    #[inline]
    pub fn apply_clifford_2q(&mut self, a: usize, b: usize, p: u8, q: u8) {
        debug_assert_ne!(a, b);
        let (pax, paz) = pauli_masks(p);
        let (qbx, qbz) = pauli_masks(q);

        let old_wt = (self.q_cnt[a][0] + self.q_cnt[a][1] + self.q_cnt[a][2])
            + (self.q_cnt[b][0] + self.q_cnt[b][1] + self.q_cnt[b][2]);

        let mut wma = 0u64;
        let mut wmb = 0u64;
        let mut cax = 0i32;
        let mut cay = 0i32;
        let mut caz = 0i32;
        let mut cbx = 0i32;
        let mut cby = 0i32;
        let mut cbz = 0i32;

        // Only words where a or b is nonzero can be nonzero after the gate.
        let mut active = self.q_wmask[a] | self.q_wmask[b];
        while active != 0 {
            let w = active.trailing_zeros() as usize;
            active &= active - 1;

            let xa = self.qx[a][w];
            let za = self.qz[a][w];
            let xb = self.qx[b][w];
            let zb = self.qz[b][w];

            let anti_a = (xa & paz) ^ (za & pax);
            let anti_b = (xb & qbz) ^ (zb & qbx);

            let nxa = xa ^ (anti_b & pax);
            let nza = za ^ (anti_b & paz);
            let nxb = xb ^ (anti_a & qbx);
            let nzb = zb ^ (anti_a & qbz);

            self.qx[a][w] = nxa;
            self.qz[a][w] = nza;
            self.qx[b][w] = nxb;
            self.qz[b][w] = nzb;

            if (nxa | nza) != 0 {
                wma |= 1u64 << w;
                cax += (nxa & !nza).count_ones() as i32;
                cay += (nxa & nza).count_ones() as i32;
                caz += (!nxa & nza).count_ones() as i32;
            }
            if (nxb | nzb) != 0 {
                wmb |= 1u64 << w;
                cbx += (nxb & !nzb).count_ones() as i32;
                cby += (nxb & nzb).count_ones() as i32;
                cbz += (!nxb & nzb).count_ones() as i32;
            }
        }

        self.q_wmask[a] = wma;
        self.q_wmask[b] = wmb;
        self.q_cnt[a] = [cax, cay, caz];
        self.q_cnt[b] = [cbx, cby, cbz];
        let new_wt = (cax + cay + caz) + (cbx + cby + cbz);
        self.cost += new_wt - old_wt;

        // Update qubit-major Majorana bitsets identically
        for w in 0..MW {
            let xa = self.qm_x[a][w];
            let za = self.qm_z[a][w];
            let xb = self.qm_x[b][w];
            let zb = self.qm_z[b][w];

            let anti_a = (xa & paz) ^ (za & pax);
            let anti_b = (xb & qbz) ^ (zb & qbx);

            self.qm_x[a][w] = xa ^ (anti_b & pax);
            self.qm_z[a][w] = za ^ (anti_b & paz);
            self.qm_x[b][w] = xb ^ (anti_a & qbx);
            self.qm_z[b][w] = zb ^ (anti_a & qbz);
        }
    }

    /// Exact delta C for a k-qubit symplectic transvection T_V with V = tensor_{r} P_r on distinct `qubits`.
    /// T_V(A) = A * V^{<A, V>}, an exact global Clifford involution for any k >= 1!
    #[inline]
    pub fn eval_transvection_k(&self, qubits: &[usize], paulis: &[u8]) -> i32 {
        let k = qubits.len();
        debug_assert!(k >= 2 && k <= 16 && k == paulis.len());
        let mut active = 0u64;
        let mut pm = [(0u64, 0u64); 16];
        for r in 0..k {
            active |= self.q_wmask[qubits[r]];
            pm[r] = pauli_masks(paulis[r]);
        }
        let mut delta = 0i32;
        while active != 0 {
            let w = active.trailing_zeros() as usize;
            active &= active - 1;
            let mut anti = 0u64;
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                anti ^= (self.qx[q][w] & pz) ^ (self.qz[q][w] & px);
            }
            if anti == 0 {
                continue;
            }
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                let x = self.qx[q][w];
                let z = self.qz[q][w];
                let nx = x ^ (anti & px);
                let nz = z ^ (anti & pz);
                delta += (nx | nz).count_ones() as i32 - (x | z).count_ones() as i32;
            }
        }
        delta
    }

    /// Apply k-qubit symplectic transvection T_V in-place to qubit-major term & Majorana bitsets.
    pub fn apply_transvection_k(&mut self, qubits: &[usize], paulis: &[u8]) -> i32 {
        let k = qubits.len();
        debug_assert!(k >= 2 && k <= 16 && k == paulis.len());
        let mut active = 0u64;
        let mut pm = [(0u64, 0u64); 16];
        let mut old_wt = 0i32;
        for r in 0..k {
            let q = qubits[r];
            active |= self.q_wmask[q];
            pm[r] = pauli_masks(paulis[r]);
            old_wt += self.q_cnt[q][0] + self.q_cnt[q][1] + self.q_cnt[q][2];
        }

        let mut new_wm = [0u64; 16];
        let mut new_cnt = [[0i32; 3]; 16];

        let mut scan = active;
        while scan != 0 {
            let w = scan.trailing_zeros() as usize;
            scan &= scan - 1;
            let mut anti = 0u64;
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                anti ^= (self.qx[q][w] & pz) ^ (self.qz[q][w] & px);
            }
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                let nx = self.qx[q][w] ^ (anti & px);
                let nz = self.qz[q][w] ^ (anti & pz);
                self.qx[q][w] = nx;
                self.qz[q][w] = nz;
                if (nx | nz) != 0 {
                    new_wm[r] |= 1u64 << w;
                    new_cnt[r][0] += (nx & !nz).count_ones() as i32;
                    new_cnt[r][1] += (nx & nz).count_ones() as i32;
                    new_cnt[r][2] += (!nx & nz).count_ones() as i32;
                }
            }
        }

        let mut new_wt = 0i32;
        for r in 0..k {
            let q = qubits[r];
            self.q_wmask[q] = new_wm[r];
            self.q_cnt[q] = new_cnt[r];
            new_wt += new_cnt[r][0] + new_cnt[r][1] + new_cnt[r][2];
        }
        let delta = new_wt - old_wt;
        self.cost += delta;

        // Update qubit-major Majorana bitsets identically
        for w in 0..MW {
            let mut anti = 0u64;
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                anti ^= (self.qm_x[q][w] & pz) ^ (self.qm_z[q][w] & px);
            }
            if anti == 0 {
                continue;
            }
            for r in 0..k {
                let q = qubits[r];
                let (px, pz) = pm[r];
                self.qm_x[q][w] ^= anti & px;
                self.qm_z[q][w] ^= anti & pz;
            }
        }
        delta
    }

    /// Extract (qubit, pauli) support of term `t` directly from qubit-major view.
    /// Pauli encoding: 0=X, 1=Y, 2=Z.
    pub fn term_support_qview(&self, t: usize, out_q: &mut Vec<usize>, out_p: &mut Vec<u8>) {
        out_q.clear();
        out_p.clear();
        let tw = t >> 6;
        let tbit = 1u64 << (t & 63);
        let wm_bit = 1u64 << tw;
        for q in 0..self.n_qubits {
            if (self.q_wmask[q] & wm_bit) == 0 {
                continue;
            }
            let x = (self.qx[q][tw] & tbit) != 0;
            let z = (self.qz[q][tw] & tbit) != 0;
            if x || z {
                out_q.push(q);
                out_p.push(match (x, z) {
                    (true, false) => 0,
                    (true, true) => 1,
                    _ => 2,
                });
            }
        }
    }

    /// Evaluate exact delta C for an even-sized Majorana reflection on `subset` (len must be even, all distinct).
    /// - len == 2: exact Majorana pair swap G_a <-> G_b!
    /// - len == 4: exact 4-Majorana Clifford reflection G_i -> (G_a G_b G_c G_d) G_i for i in {a,b,c,d}!
    /// - len == 6, 8, ...: general even-cluster Majorana reflection!
    pub fn eval_even_reflection(&self, prob: &Problem, subset: &[usize]) -> i32 {
        debug_assert!(subset.len() % 2 == 0 && !subset.is_empty());
        let mut rx = [0u64; NW];
        let mut rz = [0u64; NW];
        let mut affected = [0u16; 64];
        let mut n_aff = 0usize;

        for &m in subset {
            for w in 0..NW {
                rx[w] ^= self.mx[m][w];
                rz[w] ^= self.mz[m][w];
            }
            for &t in &prob.maj_terms[m] {
                affected[n_aff] = t;
                n_aff += 1;
            }
        }
        let slice = &mut affected[..n_aff];
        slice.sort_unstable();

        let mut delta = 0i32;
        let mut i = 0;
        while i < n_aff {
            let t = slice[i];
            let mut j = i + 1;
            while j < n_aff && slice[j] == t {
                j += 1;
            }
            if ((j - i) & 1) == 1 {
                let ti = t as usize;
                let mut nw_wt = 0i32;
                for w in 0..NW {
                    nw_wt += ((self.tx[ti][w] ^ rx[w]) | (self.tz[ti][w] ^ rz[w])).count_ones() as i32;
                }
                delta += nw_wt - self.twt[ti];
            }
            i = j;
        }
        delta
    }

    /// Apply even-sized Majorana reflection in-place on Majorana/Term view.
    pub fn apply_even_reflection(&mut self, prob: &Problem, subset: &[usize]) -> i32 {
        debug_assert!(subset.len() % 2 == 0 && !subset.is_empty());
        let mut rx = [0u64; NW];
        let mut rz = [0u64; NW];
        let mut affected = [0u16; 64];
        let mut n_aff = 0usize;

        for &m in subset {
            for w in 0..NW {
                rx[w] ^= self.mx[m][w];
                rz[w] ^= self.mz[m][w];
            }
            for &t in &prob.maj_terms[m] {
                affected[n_aff] = t;
                n_aff += 1;
            }
        }
        for &m in subset {
            for w in 0..NW {
                self.mx[m][w] ^= rx[w];
                self.mz[m][w] ^= rz[w];
            }
        }

        let slice = &mut affected[..n_aff];
        slice.sort_unstable();

        let mut delta = 0i32;
        let mut i = 0;
        while i < n_aff {
            let t = slice[i];
            let mut j = i + 1;
            while j < n_aff && slice[j] == t {
                j += 1;
            }
            if ((j - i) & 1) == 1 {
                let ti = t as usize;
                let mut nw_wt = 0i32;
                for w in 0..NW {
                    self.tx[ti][w] ^= rx[w];
                    self.tz[ti][w] ^= rz[w];
                    nw_wt += (self.tx[ti][w] | self.tz[ti][w]).count_ones() as i32;
                }
                delta += nw_wt - self.twt[ti];
                self.twt[ti] = nw_wt;
            }
            i = j;
        }
        self.cost += delta;
        delta
    }

    /// Evaluate and optionally apply a mode swap: (2*u <-> 2*v, 2*u+1 <-> 2*v+1), or twisted (2*u <-> 2*v+1, 2*u+1 <-> 2*v).
    pub fn try_mode_swap(
        &mut self,
        prob: &Problem,
        u_mode: usize,
        v_mode: usize,
        twist: bool,
        accept_threshold: i32,
    ) -> Option<i32> {
        if u_mode == v_mode {
            return None;
        }
        let (a0, a1) = (2 * u_mode, 2 * u_mode + 1);
        let (b0, b1) = if twist {
            (2 * v_mode + 1, 2 * v_mode)
        } else {
            (2 * v_mode, 2 * v_mode + 1)
        };
        let d1 = self.apply_even_reflection(prob, &[a0, b0]);
        let d2 = self.apply_even_reflection(prob, &[a1, b1]);
        let total = d1 + d2;
        if total <= accept_threshold {
            Some(total)
        } else {
            // Revert in reverse order
            self.apply_even_reflection(prob, &[a1, b1]);
            self.apply_even_reflection(prob, &[a0, b0]);
            None
        }
    }

    /// Exact verification of all validity requirements (non-identity, pairwise anticommutation, GF(2) rank 2n, exact cost).
    pub fn verify_exact(&self, prob: &Problem) -> Result<i32, String> {
        let m = self.n_majs;
        // 1. No identity
        for i in 0..m {
            let mut nonzero = false;
            for w in 0..NW {
                if (self.mx[i][w] | self.mz[i][w]) != 0 {
                    nonzero = true;
                    break;
                }
            }
            if !nonzero {
                return Err(format!("Majorana {i} is identity"));
            }
        }
        // 2. Pairwise anticommutation
        for i in 0..m {
            for j in (i + 1)..m {
                let mut parity = 0u32;
                for w in 0..NW {
                    parity ^= ((self.mx[i][w] & self.mz[j][w]) ^ (self.mz[i][w] & self.mx[j][w]))
                        .count_ones();
                }
                if (parity & 1) == 0 {
                    return Err(format!("Majoranas {i} and {j} commute"));
                }
            }
        }
        // 3. Symplectic rank 2n over GF(2)^(2n) using Gaussian elimination on 2*NW words
        let total_words = 2 * NW;
        let mut pivots: Vec<Option<Vec<u64>>> = vec![None; total_words * 64];
        for i in 0..m {
            let mut v = vec![0u64; total_words];
            for w in 0..NW {
                v[w] = self.mx[i][w];
                v[NW + w] = self.mz[i][w];
            }
            loop {
                let mut lead = None;
                for w in (0..total_words).rev() {
                    if v[w] != 0 {
                        let bit = 63 - v[w].leading_zeros() as usize;
                        lead = Some(w * 64 + bit);
                        break;
                    }
                }
                match lead {
                    None => return Err(format!("Majorana {i} is linearly dependent (rank < 2n)")),
                    Some(h) => {
                        if let Some(ref pv) = pivots[h] {
                            for w in 0..total_words {
                                v[w] ^= pv[w];
                            }
                        } else {
                            pivots[h] = Some(v);
                            break;
                        }
                    }
                }
            }
        }
        // 4. Exact cost recomputation
        let mut exact_cost = 0i32;
        for term in &prob.terms {
            let mut x = [0u64; NW];
            let mut z = [0u64; NW];
            for idx in 0..term.len as usize {
                let mi = term.majs[idx] as usize;
                for w in 0..NW {
                    x[w] ^= self.mx[mi][w];
                    z[w] ^= self.mz[mi][w];
                }
            }
            for w in 0..NW {
                exact_cost += (x[w] | z[w]).count_ones() as i32;
            }
        }
        if exact_cost != self.cost {
            return Err(format!(
                "Cost mismatch: state.cost={} vs recomputed={}",
                self.cost, exact_cost
            ));
        }
        Ok(exact_cost)
    }

    pub fn save_to_file(&self, path: &Path) -> Result<(), String> {
        let mut out = String::with_capacity(self.n_majs * (self.n_qubits + 2));
        for m in 0..self.n_majs {
            for q in 0..self.n_qubits {
                let w = q >> 6;
                let b = q & 63;
                let x = (self.mx[m][w] >> b) & 1;
                let z = (self.mz[m][w] >> b) & 1;
                let ch = match (x, z) {
                    (0, 0) => 'I',
                    (1, 0) => 'X',
                    (0, 1) => 'Z',
                    _ => 'Y',
                };
                out.push(ch);
            }
            out.push('\n');
        }
        let mut f = fs::File::create(path).map_err(|e| format!("create {:?}: {e}", path))?;
        f.write_all(out.as_bytes())
            .map_err(|e| format!("write {:?}: {e}", path))?;
        Ok(())
    }

    pub fn load_from_file(prob: &Problem, path: &Path) -> Result<Self, String> {
        let raw = fs::read_to_string(path).map_err(|e| format!("read {:?}: {e}", path))?;
        let text = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
        let mut mx = Vec::with_capacity(prob.n_majs);
        let mut mz = Vec::with_capacity(prob.n_majs);
        for (lineno, line) in text.lines().enumerate() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let s = s.strip_prefix('+').or_else(|| s.strip_prefix('-')).unwrap_or(s);
            if s.len() != prob.n_qubits {
                return Err(format!(
                    "line {}: len {} != expected {}",
                    lineno + 1,
                    s.len(),
                    prob.n_qubits
                ));
            }
            let mut x = [0u64; NW];
            let mut z = [0u64; NW];
            for (q, ch) in s.bytes().enumerate() {
                let w = q >> 6;
                let bit = 1u64 << (q & 63);
                match ch {
                    b'I' => {}
                    b'X' => x[w] |= bit,
                    b'Z' => z[w] |= bit,
                    b'Y' => {
                        x[w] |= bit;
                        z[w] |= bit;
                    }
                    _ => return Err(format!("line {}: invalid char {}", lineno + 1, ch as char)),
                }
            }
            mx.push(x);
            mz.push(z);
        }
        if mx.len() != prob.n_majs {
            return Err(format!("found {} lines, expected {}", mx.len(), prob.n_majs));
        }
        Ok(Self::from_majoranas(prob, mx, mz))
    }

    /// Extract the spin-0 (n1 = L^2 qubits) single-spin encoding from any spin-separated FullSpin file!
    /// Automatically detects the exact n1 qubits touched by spin-0 Majoranas regardless of qubit ordering.
    pub fn load_spin0_from_full_file(single_prob: &Problem, path: &Path) -> Result<Self, String> {
        assert_eq!(single_prob.mode, Mode::SingleSpin);
        let l = single_prob.l;
        let n1 = l * l;
        let n_full = 2 * n1;
        let m_full = 2 * n_full;

        let raw = fs::read_to_string(path).map_err(|e| format!("read {:?}: {e}", path))?;
        let text = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
        let mut lines: Vec<&str> = Vec::with_capacity(m_full);
        for line in text.lines() {
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let s = s.strip_prefix('+').or_else(|| s.strip_prefix('-')).unwrap_or(s);
            if s.len() != n_full {
                return Err(format!("line len {} != expected {}", s.len(), n_full));
            }
            lines.push(s);
        }
        if lines.len() != m_full {
            return Err(format!("found {} lines, expected {}", lines.len(), m_full));
        }

        // Identify all qubits touched by spin-0 Majoranas: m = ((site*2 + 0)*2 + k)
        let mut touched = vec![false; n_full];
        for site in 0..n1 {
            for k in 0..2 {
                let mf = (site * 2) * 2 + k;
                for (q, ch) in lines[mf].bytes().enumerate() {
                    if ch != b'I' {
                        touched[q] = true;
                    }
                }
            }
        }
        let active_qs: Vec<usize> = (0..n_full).filter(|&q| touched[q]).collect();
        if active_qs.len() != n1 {
            return Err(format!(
                "spin-0 touches {} qubits (expected {} for spin-separated file)",
                active_qs.len(),
                n1
            ));
        }

        let mut mx = vec![[0u64; NW]; single_prob.n_majs];
        let mut mz = vec![[0u64; NW]; single_prob.n_majs];
        for site in 0..n1 {
            for k in 0..2 {
                let mf = (site * 2) * 2 + k;
                let ms = site * 2 + k;
                let bytes = lines[mf].as_bytes();
                for (new_q, &old_q) in active_qs.iter().enumerate() {
                    let w = new_q >> 6;
                    let bit = 1u64 << (new_q & 63);
                    match bytes[old_q] {
                        b'I' => {}
                        b'X' => mx[ms][w] |= bit,
                        b'Z' => mz[ms][w] |= bit,
                        b'Y' => {
                            mx[ms][w] |= bit;
                            mz[ms][w] |= bit;
                        }
                        c => return Err(format!("invalid char {}", c as char)),
                    }
                }
            }
        }
        let st = Self::from_majoranas(single_prob, mx, mz);
        st.verify_exact(single_prob)?;
        Ok(st)
    }
}

/// Lift a valid SingleSpin(L) state (n1 = L^2 qubits) into a valid FullSpin(L) state (n2 = 2*L^2 qubits)
/// with exact cost = 2 * single.cost!
/// Spin 0 (up):   g_{u,k} \otimes I
/// Spin 1 (down): P \otimes g_{u,k}, where P = XOR_{m} g_m anticommutes with all g_m.
pub fn lift_single_to_full<
    const NW1: usize,
    const TW1: usize,
    const MW1: usize,
    const NW2: usize,
    const TW2: usize,
    const MW2: usize,
>(
    single: &State<NW1, TW1, MW1>,
    full_prob: &Problem,
) -> State<NW2, TW2, MW2> {
    assert_eq!(full_prob.mode, Mode::FullSpin);
    let n1 = single.n_qubits;
    assert!(2 * n1 <= NW2 * 64);

    // Total parity P = XOR of all 2*n1 single-spin Majoranas
    let mut px = [0u64; NW1];
    let mut pz = [0u64; NW1];
    for m in 0..single.n_majs {
        for w in 0..NW1 {
            px[w] ^= single.mx[m][w];
            pz[w] ^= single.mz[m][w];
        }
    }

    let l = full_prob.l;
    let mut mx = vec![[0u64; NW2]; full_prob.n_majs];
    let mut mz = vec![[0u64; NW2]; full_prob.n_majs];

    for r in 0..l {
        for c in 0..l {
            let site = r * l + c;
            for k in 0..2 {
                let ms = site * 2 + k;
                let mf0 = ((site * 2) + 0) * 2 + k;
                let mf1 = ((site * 2) + 1) * 2 + k;
                for q in 0..n1 {
                    let w1 = q >> 6;
                    let b1 = 1u64 << (q & 63);
                    // Spin 0 on qubits 0..n1
                    if (single.mx[ms][w1] & b1) != 0 {
                        mx[mf0][w1] |= b1;
                    }
                    if (single.mz[ms][w1] & b1) != 0 {
                        mz[mf0][w1] |= b1;
                    }
                    // Spin 1: P on qubits 0..n1
                    if (px[w1] & b1) != 0 {
                        mx[mf1][w1] |= b1;
                    }
                    if (pz[w1] & b1) != 0 {
                        mz[mf1][w1] |= b1;
                    }
                    // Spin 1: g_{u,k} on qubits n1..2*n1
                    let q2 = n1 + q;
                    let w2 = q2 >> 6;
                    let b2 = 1u64 << (q2 & 63);
                    if (single.mx[ms][w1] & b1) != 0 {
                        mx[mf1][w2] |= b2;
                    }
                    if (single.mz[ms][w1] & b1) != 0 {
                        mz[mf1][w2] |= b2;
                    }
                }
            }
        }
    }

    State::from_majoranas(full_prob, mx, mz)
}
