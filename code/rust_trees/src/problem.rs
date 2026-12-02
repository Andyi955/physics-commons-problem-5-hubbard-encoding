use std::fs;
use std::io::Write;
use std::path::Path;

/// Exact Majorana index matching task.md and check.py:
/// m = ((r * L + c) * 2 + s) * 2 + k
#[inline(always)]
pub fn maj_index(l: usize, r: usize, c: usize, s: usize, k: usize) -> usize {
    ((r * l + c) * 2 + s) * 2 + k
}

/// Single-spin Majorana index: m1 = (r * L + c) * 2 + k in 0..2*L*L
#[inline(always)]
pub fn single_maj_index(l: usize, r: usize, c: usize, k: usize) -> usize {
    (r * l + c) * 2 + k
}

#[derive(Clone, Debug)]
pub struct SingleSpinProblem {
    pub l: usize,
    pub n_sites: usize,       // L*L = qubits for single spin
    pub n_maj: usize,         // 2*L*L
    /// Weighted 2-body edges (m1, m2, weight):
    /// - hopping: (gamma_u, gamma'_v, 1) and (gamma'_u, gamma_v, 1)
    /// - number + Hubbard: (gamma_u, gamma'_u, 2)
    pub edges: Vec<(usize, usize, i32)>,
    /// Adjacency list per Majorana: (other_maj, weight)
    pub adj: Vec<Vec<(usize, i32)>>,
    pub total_edge_weight: i64,
}

impl SingleSpinProblem {
    pub fn new(l: usize) -> Self {
        let n_sites = l * l;
        let n_maj = 2 * n_sites;
        let mut edges = Vec::new();
        let mut adj = vec![Vec::new(); n_maj];

        for r in 0..l {
            for c in 0..l {
                for &(r2, c2) in &[(r, c + 1), (r + 1, c)] {
                    if r2 < l && c2 < l {
                        let a0 = single_maj_index(l, r, c, 0);
                        let a1 = single_maj_index(l, r, c, 1);
                        let b0 = single_maj_index(l, r2, c2, 0);
                        let b1 = single_maj_index(l, r2, c2, 1);
                        edges.push((a0, b1, 1));
                        edges.push((a1, b0, 1));
                    }
                }
                let g0 = single_maj_index(l, r, c, 0);
                let g1 = single_maj_index(l, r, c, 1);
                // Weight 2 = 1 (number term) + 1 (half of Hubbard term when spin-separated)
                edges.push((g0, g1, 2));
            }
        }

        let mut total_edge_weight = 0i64;
        for &(u, v, w) in &edges {
            adj[u].push((v, w));
            adj[v].push((u, w));
            total_edge_weight += w as i64;
        }

        Self {
            l,
            n_sites,
            n_maj,
            edges,
            adj,
            total_edge_weight,
        }
    }
}

/// Exact Hamiltonian terms for full spinful Hubbard model on open L x L lattice.
/// Each term is a small list of 2 or 4 Majorana indices.
#[derive(Clone, Debug)]
pub enum Term {
    Two(usize, usize),
    Four(usize, usize, usize, usize),
}

pub fn full_hamiltonian_terms(l: usize) -> Vec<Term> {
    let mut terms = Vec::with_capacity(8 * l * (l - 1) + 3 * l * l);
    for r in 0..l {
        for c in 0..l {
            for &(r2, c2) in &[(r, c + 1), (r + 1, c)] {
                if r2 < l && c2 < l {
                    for s in 0..2 {
                        terms.push(Term::Two(
                            maj_index(l, r, c, s, 0),
                            maj_index(l, r2, c2, s, 1),
                        ));
                        terms.push(Term::Two(
                            maj_index(l, r, c, s, 1),
                            maj_index(l, r2, c2, s, 0),
                        ));
                    }
                }
            }
            terms.push(Term::Two(
                maj_index(l, r, c, 0, 0),
                maj_index(l, r, c, 0, 1),
            ));
            terms.push(Term::Two(
                maj_index(l, r, c, 1, 0),
                maj_index(l, r, c, 1, 1),
            ));
            terms.push(Term::Four(
                maj_index(l, r, c, 0, 0),
                maj_index(l, r, c, 0, 1),
                maj_index(l, r, c, 1, 0),
                maj_index(l, r, c, 1, 1),
            ));
        }
    }
    terms
}

/// Pauli strings for M = 2*n_qubits Majoranas on n_qubits qubits.
/// Stored as Vec<[u64; W]> flattened: words_per_pauli = (n_qubits + 63) / 64.
/// Bit q (word q/64, bit q%64) corresponds to qubit q (character q left-to-right).
#[derive(Clone, Debug)]
pub struct PauliEncoding {
    pub n_qubits: usize,
    pub n_maj: usize,
    pub words: usize,
    pub x: Vec<u64>, // length n_maj * words
    pub z: Vec<u64>, // length n_maj * words
}

impl PauliEncoding {
    pub fn new_zero(n_qubits: usize) -> Self {
        let n_maj = 2 * n_qubits;
        let words = (n_qubits + 63) / 64;
        Self {
            n_qubits,
            n_maj,
            words,
            x: vec![0u64; n_maj * words],
            z: vec![0u64; n_maj * words],
        }
    }

    #[inline(always)]
    pub fn set_pauli(&mut self, m: usize, q: usize, p: u8) {
        // p: 0=I, 1=X, 2=Z, 3=Y
        let w = m * self.words + (q >> 6);
        let bit = 1u64 << (q & 63);
        if (p & 1) != 0 {
            self.x[w] |= bit;
        } else {
            self.x[w] &= !bit;
        }
        if (p & 2) != 0 {
            self.z[w] |= bit;
        } else {
            self.z[w] &= !bit;
        }
    }

    #[inline(always)]
    pub fn get_pauli(&self, m: usize, q: usize) -> u8 {
        let w = m * self.words + (q >> 6);
        let bit = 1u64 << (q & 63);
        let xb = ((self.x[w] & bit) != 0) as u8;
        let zb = ((self.z[w] & bit) != 0) as u8;
        xb | (zb << 1)
    }

    /// Standard spin-blocked row-major Jordan-Wigner encoding matching task.md.
    pub fn jw_full(l: usize) -> Self {
        let n_sites = l * l;
        let n_qubits = 2 * n_sites;
        let mut enc = Self::new_zero(n_qubits);
        for s in 0..2 {
            for r in 0..l {
                for c in 0..l {
                    let q = s * n_sites + r * l + c;
                    let m0 = maj_index(l, r, c, s, 0);
                    let m1 = maj_index(l, r, c, s, 1);
                    for prev in 0..q {
                        enc.set_pauli(m0, prev, 2); // Z
                        enc.set_pauli(m1, prev, 2); // Z
                    }
                    enc.set_pauli(m0, q, 1); // X
                    enc.set_pauli(m1, q, 3); // Y
                }
            }
        }
        enc
    }

    /// Verify exact non-identity and all-pairs strict anticommutation.
    pub fn verify_valid(&self) -> Result<(), String> {
        let w = self.words;
        for i in 0..self.n_maj {
            let mut nonzero = false;
            for k in 0..w {
                if (self.x[i * w + k] | self.z[i * w + k]) != 0 {
                    nonzero = true;
                    break;
                }
            }
            if !nonzero {
                return Err(format!("Majorana {} is identity", i));
            }
        }
        for i in 0..self.n_maj {
            let xi = &self.x[i * w..(i + 1) * w];
            let zi = &self.z[i * w..(i + 1) * w];
            for j in (i + 1)..self.n_maj {
                let xj = &self.x[j * w..(j + 1) * w];
                let zj = &self.z[j * w..(j + 1) * w];
                let mut parity = 0u32;
                for k in 0..w {
                    parity ^= ((xi[k] & zj[k]) ^ (zi[k] & xj[k])).count_ones();
                }
                if (parity & 1) == 0 {
                    return Err(format!("Majoranas {} and {} commute", i, j));
                }
            }
        }
        Ok(())
    }

    /// Exact full Hubbard Hamiltonian cost.
    pub fn full_cost(&self, l: usize) -> i64 {
        assert_eq!(self.n_qubits, 2 * l * l);
        let terms = full_hamiltonian_terms(l);
        let w = self.words;
        let mut total = 0i64;
        for term in &terms {
            let mut wt = 0i64;
            match *term {
                Term::Two(a, b) => {
                    for k in 0..w {
                        let xv = self.x[a * w + k] ^ self.x[b * w + k];
                        let zv = self.z[a * w + k] ^ self.z[b * w + k];
                        wt += (xv | zv).count_ones() as i64;
                    }
                }
                Term::Four(a, b, c, d) => {
                    for k in 0..w {
                        let xv = self.x[a * w + k]
                            ^ self.x[b * w + k]
                            ^ self.x[c * w + k]
                            ^ self.x[d * w + k];
                        let zv = self.z[a * w + k]
                            ^ self.z[b * w + k]
                            ^ self.z[c * w + k]
                            ^ self.z[d * w + k];
                        wt += (xv | zv).count_ones() as i64;
                    }
                }
            }
            total += wt;
        }
        total
    }

    /// Exact single-spin weighted cost (for n_qubits = L*L).
    pub fn single_spin_cost(&self, prob: &SingleSpinProblem) -> i64 {
        assert_eq!(self.n_qubits, prob.n_sites);
        let w = self.words;
        let mut total = 0i64;
        for &(a, b, weight) in &prob.edges {
            let mut wt = 0i64;
            for k in 0..w {
                let xv = self.x[a * w + k] ^ self.x[b * w + k];
                let zv = self.z[a * w + k] ^ self.z[b * w + k];
                wt += (xv | zv).count_ones() as i64;
            }
            total += (weight as i64) * wt;
        }
        total
    }

    /// Glue two valid single-spin encodings (each on L*L qubits) into a valid spinful 2*L*L encoding
    /// using the exact parity operator V0 = XOR_{m=0..2N-1} P^(0)_m:
    /// - Spin 0: P^(0)_m (x) I
    /// - Spin 1: V0      (x) P^(1)_m
    /// Total cost is guaranteed to be EXACTLY C1(s0) + C1(s1).
    pub fn glue_spin_separated(l: usize, s0: &PauliEncoding, s1: &PauliEncoding) -> PauliEncoding {
        let n1 = l * l;
        assert_eq!(s0.n_qubits, n1);
        assert_eq!(s1.n_qubits, n1);
        // Compute V0 = XOR of all 2*n1 Majoranas of s0
        let mut vx = vec![0u64; s0.words];
        let mut vz = vec![0u64; s0.words];
        for m in 0..s0.n_maj {
            for k in 0..s0.words {
                vx[k] ^= s0.x[m * s0.words + k];
                vz[k] ^= s0.z[m * s0.words + k];
            }
        }
        let mut full = PauliEncoding::new_zero(2 * n1);
        for r in 0..l {
            for c in 0..l {
                for k in 0..2 {
                    let m1 = single_maj_index(l, r, c, k);
                    let mf0 = maj_index(l, r, c, 0, k);
                    let mf1 = maj_index(l, r, c, 1, k);
                    // Spin 0 on qubits 0..n1
                    for q in 0..n1 {
                        let p0 = s0.get_pauli(m1, q);
                        if p0 != 0 {
                            full.set_pauli(mf0, q, p0);
                        }
                        // Spin 1 gets V0 on qubits 0..n1
                        let kw = q >> 6;
                        let bit = 1u64 << (q & 63);
                        let pv = (((vx[kw] & bit) != 0) as u8) | ((((vz[kw] & bit) != 0) as u8) << 1);
                        if pv != 0 {
                            full.set_pauli(mf1, q, pv);
                        }
                        // Spin 1 gets s1 on qubits n1..2*n1
                        let p1 = s1.get_pauli(m1, q);
                        if p1 != 0 {
                            full.set_pauli(mf1, n1 + q, p1);
                        }
                    }
                }
            }
        }
        full
    }

    /// Extract spin-0 encoding on qubits 0..L*L from a spin-separated 2*L*L encoding.
    pub fn extract_spin0(&self, l: usize) -> Result<PauliEncoding, String> {
        let n1 = l * l;
        let mut s0 = PauliEncoding::new_zero(n1);
        for r in 0..l {
            for c in 0..l {
                for k in 0..2 {
                    let mf = maj_index(l, r, c, 0, k);
                    let m1 = single_maj_index(l, r, c, k);
                    for q in 0..n1 {
                        let p = self.get_pauli(mf, q);
                        if p != 0 {
                            s0.set_pauli(m1, q, p);
                        }
                    }
                }
            }
        }
        s0.verify_valid()?;
        Ok(s0)
    }

    pub fn write_to_file<P: AsRef<Path>>(&self, path: P, comment: &str) -> std::io::Result<()> {
        let mut f = fs::File::create(path)?;
        if !comment.is_empty() {
            for line in comment.lines() {
                writeln!(f, "# {}", line)?;
            }
        }
        let mut buf = vec![b'I'; self.n_qubits];
        for m in 0..self.n_maj {
            for q in 0..self.n_qubits {
                buf[q] = match self.get_pauli(m, q) {
                    0 => b'I',
                    1 => b'X',
                    2 => b'Z',
                    3 => b'Y',
                    _ => unreachable!(),
                };
            }
            f.write_all(&buf)?;
            f.write_all(b"\n")?;
        }
        Ok(())
    }

    pub fn read_from_file<P: AsRef<Path>>(path: P, n_qubits: usize) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
        let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
        let mut enc = Self::new_zero(n_qubits);
        let mut m = 0usize;
        for raw in text.lines() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let line = line
                .strip_prefix('+')
                .or_else(|| line.strip_prefix('-'))
                .unwrap_or(line);
            if line.len() != n_qubits {
                return Err(format!("Line len {} != {}", line.len(), n_qubits));
            }
            if m >= enc.n_maj {
                return Err("Too many lines".to_string());
            }
            for (q, ch) in line.bytes().enumerate() {
                let p = match ch {
                    b'I' => 0,
                    b'X' => 1,
                    b'Z' => 2,
                    b'Y' => 3,
                    _ => return Err(format!("Invalid char {}", ch as char)),
                };
                if p != 0 {
                    enc.set_pauli(m, q, p);
                }
            }
            m += 1;
        }
        if m != enc.n_maj {
            return Err(format!("Read {} lines, expected {}", m, enc.n_maj));
        }
        Ok(enc)
    }
}
