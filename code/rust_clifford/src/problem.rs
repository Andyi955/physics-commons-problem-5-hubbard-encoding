#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    SingleSpin,
    FullSpin,
}

#[derive(Clone, Debug)]
pub struct Term {
    pub majs: [u16; 4],
    pub len: u8,
}

#[derive(Clone, Debug)]
pub struct Problem {
    pub l: usize,
    pub mode: Mode,
    pub n_qubits: usize,
    pub n_majs: usize,
    pub n_modes: usize, // n_qubits == n_modes
    pub terms: Vec<Term>,
    /// For each Majorana m, the list of term indices that contain m.
    pub maj_terms: Vec<Vec<u16>>,
    /// Lattice bonds (site_u, site_v) where site = r * L + c.
    pub bonds: Vec<(usize, usize)>,
    /// Lattice 2x2 plaquettes [u00, u01, u10, u11].
    pub plaquettes: Vec<[usize; 4]>,
    /// Adjacent sites for each site u in 0..L*L.
    pub site_neighbors: Vec<Vec<usize>>,
}

#[inline]
pub fn maj_idx_full(l: usize, r: usize, c: usize, s: usize, k: usize) -> usize {
    ((r * l + c) * 2 + s) * 2 + k
}

#[inline]
pub fn maj_idx_single(l: usize, r: usize, c: usize, k: usize) -> usize {
    (r * l + c) * 2 + k
}

impl Problem {
    pub fn new(l: usize, mode: Mode) -> Self {
        let sites = l * l;
        let (n_qubits, n_majs) = match mode {
            Mode::SingleSpin => (sites, 2 * sites),
            Mode::FullSpin => (2 * sites, 4 * sites),
        };
        let mut terms = Vec::new();
        let mut bonds = Vec::new();
        let mut site_neighbors = vec![Vec::new(); sites];

        for r in 0..l {
            for c in 0..l {
                let u = r * l + c;
                for (r2, c2) in [(r, c + 1), (r + 1, c)] {
                    if r2 < l && c2 < l {
                        let v = r2 * l + c2;
                        bonds.push((u, v));
                        site_neighbors[u].push(v);
                        site_neighbors[v].push(u);
                        match mode {
                            Mode::SingleSpin => {
                                terms.push(Term {
                                    majs: [
                                        maj_idx_single(l, r, c, 0) as u16,
                                        maj_idx_single(l, r2, c2, 1) as u16,
                                        0,
                                        0,
                                    ],
                                    len: 2,
                                });
                                terms.push(Term {
                                    majs: [
                                        maj_idx_single(l, r, c, 1) as u16,
                                        maj_idx_single(l, r2, c2, 0) as u16,
                                        0,
                                        0,
                                    ],
                                    len: 2,
                                });
                            }
                            Mode::FullSpin => {
                                for s in 0..2 {
                                    terms.push(Term {
                                        majs: [
                                            maj_idx_full(l, r, c, s, 0) as u16,
                                            maj_idx_full(l, r2, c2, s, 1) as u16,
                                            0,
                                            0,
                                        ],
                                        len: 2,
                                    });
                                    terms.push(Term {
                                        majs: [
                                            maj_idx_full(l, r, c, s, 1) as u16,
                                            maj_idx_full(l, r2, c2, s, 0) as u16,
                                            0,
                                            0,
                                        ],
                                        len: 2,
                                    });
                                }
                            }
                        }
                    }
                }
                match mode {
                    Mode::SingleSpin => {
                        // Weight 2: number term n_{u,s} plus its share of n_{u,0} n_{u,1}
                        let t = Term {
                            majs: [
                                maj_idx_single(l, r, c, 0) as u16,
                                maj_idx_single(l, r, c, 1) as u16,
                                0,
                                0,
                            ],
                            len: 2,
                        };
                        terms.push(t.clone());
                        terms.push(t);
                    }
                    Mode::FullSpin => {
                        terms.push(Term {
                            majs: [
                                maj_idx_full(l, r, c, 0, 0) as u16,
                                maj_idx_full(l, r, c, 0, 1) as u16,
                                0,
                                0,
                            ],
                            len: 2,
                        });
                        terms.push(Term {
                            majs: [
                                maj_idx_full(l, r, c, 1, 0) as u16,
                                maj_idx_full(l, r, c, 1, 1) as u16,
                                0,
                                0,
                            ],
                            len: 2,
                        });
                        terms.push(Term {
                            majs: [
                                maj_idx_full(l, r, c, 0, 0) as u16,
                                maj_idx_full(l, r, c, 0, 1) as u16,
                                maj_idx_full(l, r, c, 1, 0) as u16,
                                maj_idx_full(l, r, c, 1, 1) as u16,
                            ],
                            len: 4,
                        });
                    }
                }
            }
        }

        let mut plaquettes = Vec::new();
        for r in 0..l.saturating_sub(1) {
            for c in 0..l.saturating_sub(1) {
                plaquettes.push([
                    r * l + c,
                    r * l + c + 1,
                    (r + 1) * l + c,
                    (r + 1) * l + c + 1,
                ]);
            }
        }

        let mut maj_terms = vec![Vec::new(); n_majs];
        for (ti, term) in terms.iter().enumerate() {
            for idx in 0..term.len as usize {
                maj_terms[term.majs[idx] as usize].push(ti as u16);
            }
        }

        Self {
            l,
            mode,
            n_qubits,
            n_majs,
            n_modes: n_qubits,
            terms,
            maj_terms,
            bonds,
            plaquettes,
            site_neighbors,
        }
    }
}
