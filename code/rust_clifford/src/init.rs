use crate::problem::{Mode, Problem};
use crate::rng::Rng;
use crate::state::State;

/// 2D Hilbert curve coordinate (r, c) -> index d in 0..L*L (for L power of 2).
pub fn hilbert_xy2d(n: usize, mut x: usize, mut y: usize) -> usize {
    let mut d = 0usize;
    let mut s = n / 2;
    while s > 0 {
        let rx = if (x & s) > 0 { 1 } else { 0 };
        let ry = if (y & s) > 0 { 1 } else { 0 };
        d += s * s * ((3 * rx) ^ ry);
        if ry == 0 {
            if rx == 1 {
                x = n - 1 - x;
                y = n - 1 - y;
            }
            std::mem::swap(&mut x, &mut y);
        }
        s /= 2;
    }
    d
}

/// 2D Morton (Z-order) index for (r, c).
pub fn morton_xy2d(r: usize, c: usize) -> usize {
    let mut d = 0usize;
    for bit in 0..8 {
        d |= ((c >> bit) & 1) << (2 * bit);
        d |= ((r >> bit) & 1) << (2 * bit + 1);
    }
    d
}

#[derive(Clone, Copy, Debug)]
pub enum Order2D {
    RowMajor,
    Snake,
    Hilbert,
    Morton,
    Block2x2Snake,
    Block4x4Snake,
    Diagonal,
}

/// Returns perm[site] = linear order index in 0..L*L.
pub fn site_order(l: usize, kind: Order2D) -> Vec<usize> {
    let sites = l * l;
    match kind {
        Order2D::RowMajor => (0..sites).collect(),
        Order2D::Snake => {
            let mut order = vec![0; sites];
            for r in 0..l {
                for c in 0..l {
                    let col = if r % 2 == 0 { c } else { l - 1 - c };
                    order[r * l + c] = r * l + col;
                }
            }
            order
        }
        Order2D::Hilbert => {
            let mut order = vec![0; sites];
            for r in 0..l {
                for c in 0..l {
                    order[r * l + c] = hilbert_xy2d(l, c, r);
                }
            }
            order
        }
        Order2D::Morton => {
            let mut pairs: Vec<(usize, usize)> = (0..sites)
                .map(|s| (morton_xy2d(s / l, s % l), s))
                .collect();
            pairs.sort_unstable();
            let mut order = vec![0; sites];
            for (rank, (_, s)) in pairs.into_iter().enumerate() {
                order[s] = rank;
            }
            order
        }
        Order2D::Block2x2Snake => block_snake_order(l, 2),
        Order2D::Block4x4Snake => block_snake_order(l, 4),
        Order2D::Diagonal => {
            let mut pairs: Vec<(usize, usize, usize)> = Vec::with_capacity(sites);
            for r in 0..l {
                for c in 0..l {
                    let diag = r + c;
                    let sub = if diag % 2 == 0 { r } else { c };
                    pairs.push((diag, sub, r * l + c));
                }
            }
            pairs.sort_unstable();
            let mut order = vec![0; sites];
            for (rank, (_, _, s)) in pairs.into_iter().enumerate() {
                order[s] = rank;
            }
            order
        }
    }
}

fn block_snake_order(l: usize, b: usize) -> Vec<usize> {
    let b = b.min(l).max(1);
    let nb = l / b;
    let mut order = vec![0; l * l];
    let mut rank = 0usize;
    for br in 0..nb {
        for bc_raw in 0..nb {
            let bc = if br % 2 == 0 { bc_raw } else { nb - 1 - bc_raw };
            for ir in 0..b {
                for ic_raw in 0..b {
                    let ic = if ir % 2 == 0 { ic_raw } else { b - 1 - ic_raw };
                    let r = br * b + ir;
                    let c = bc * b + ic;
                    order[r * l + c] = rank;
                    rank += 1;
                }
            }
        }
    }
    order
}

/// Build Jordan-Wigner encoding for either SingleSpin or FullSpin.
pub fn init_jw<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    kind: Order2D,
    interleave_spins: bool,
) -> State<NW, TW, MW> {
    let l = prob.l;
    let sites = l * l;
    let order = site_order(l, kind);
    let mut mx = vec![[0u64; NW]; prob.n_majs];
    let mut mz = vec![[0u64; NW]; prob.n_majs];

    let set_jw = |mx: &mut Vec<[u64; NW]>, mz: &mut Vec<[u64; NW]>, m0: usize, m1: usize, q: usize| {
        for zq in 0..q {
            let w = zq >> 6;
            let bit = 1u64 << (zq & 63);
            mz[m0][w] |= bit;
            mz[m1][w] |= bit;
        }
        let w = q >> 6;
        let bit = 1u64 << (q & 63);
        mx[m0][w] |= bit;
        mx[m1][w] |= bit;
        mz[m1][w] |= bit;
    };

    match prob.mode {
        Mode::SingleSpin => {
            for site in 0..sites {
                let q = order[site];
                set_jw(&mut mx, &mut mz, site * 2, site * 2 + 1, q);
            }
        }
        Mode::FullSpin => {
            for site in 0..sites {
                let ord = order[site];
                for s in 0..2 {
                    let q = if interleave_spins {
                        ord * 2 + s
                    } else {
                        s * sites + ord
                    };
                    let m0 = (site * 2 + s) * 2;
                    set_jw(&mut mx, &mut mz, m0, m0 + 1, q);
                }
            }
        }
    }

    State::from_majoranas(prob, mx, mz)
}

/// Build Bravyi-Kitaev (Fenwick tree) encoding by applying the exact Fenwick CNOT network to JW.
pub fn init_bk<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    kind: Order2D,
    interleave_spins: bool,
) -> State<NW, TW, MW> {
    let mut st = init_jw::<NW, TW, MW>(prob, kind, interleave_spins);
    let sites = prob.l * prob.l;
    if interleave_spins && prob.mode == Mode::FullSpin {
        let n = prob.n_qubits;
        let mut step = 1usize;
        while step < n {
            let mut idx = step - 1;
            while idx + step < n {
                st.apply_clifford_2q(idx + step, idx, 0, 2);
                idx += 2 * step;
            }
            step *= 2;
        }
    } else {
        let blocks = match prob.mode {
            Mode::SingleSpin => 1,
            Mode::FullSpin => 2,
        };
        for blk in 0..blocks {
            let base = blk * sites;
            let mut step = 1usize;
            while step < sites {
                let mut idx = step - 1;
                while idx + step < sites {
                    st.apply_clifford_2q(base + idx + step, base + idx, 0, 2);
                    idx += 2 * step;
                }
                step *= 2;
            }
        }
    }
    st.sync_to_maj_view(prob);
    st
}

/// 2D Row-Fenwick + Column-Fenwick Clifford transform on RowMajor or Snake JW.
pub fn init_bk_2d_rowcol<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    snake: bool,
) -> State<NW, TW, MW> {
    let kind = if snake { Order2D::Snake } else { Order2D::RowMajor };
    let mut st = init_jw::<NW, TW, MW>(prob, kind, false);
    let l = prob.l;
    let sites = l * l;
    let blocks = match prob.mode {
        Mode::SingleSpin => 1,
        Mode::FullSpin => 2,
    };
    for blk in 0..blocks {
        let base = blk * sites;
        // 1. Fenwick tree inside each row r
        for r in 0..l {
            let rbase = base + r * l;
            let mut step = 1usize;
            while step < l {
                let mut idx = step - 1;
                while idx + step < l {
                    st.apply_clifford_2q(rbase + idx + step, rbase + idx, 0, 2);
                    idx += 2 * step;
                }
                step *= 2;
            }
        }
        // 2. Fenwick tree across the row-parity leaders (last qubit of each row)
        let mut step = 1usize;
        while step < l {
            let mut r = step - 1;
            while r + step < l {
                let target = base + (r + step) * l + (l - 1);
                let control = base + r * l + (l - 1);
                st.apply_clifford_2q(target, control, 0, 2);
                r += 2 * step;
            }
            step *= 2;
        }
    }
    st.sync_to_maj_view(prob);
    st
}

/// Generate the 2n+1 leaves of a ternary tree on `n` qubits (nodes 0..n).
fn ternary_tree_leaves<const NW: usize>(
    n: usize,
    children: &[[Option<usize>; 3]],
) -> Vec<([u64; NW], [u64; NW])> {
    let mut leaves = Vec::with_capacity(2 * n + 1);
    fn dfs<const NW: usize>(
        node: usize,
        children: &[[Option<usize>; 3]],
        cx: [u64; NW],
        cz: [u64; NW],
        out: &mut Vec<([u64; NW], [u64; NW])>,
    ) {
        let w = node >> 6;
        let bit = 1u64 << (node & 63);
        let branch_bits = [(bit, 0u64), (bit, bit), (0u64, bit)];
        for b in 0..3 {
            let mut nx = cx;
            let mut nz = cz;
            nx[w] |= branch_bits[b].0;
            nz[w] |= branch_bits[b].1;
            match children[node][b] {
                None => out.push((nx, nz)),
                Some(ch) => dfs(ch, children, nx, nz, out),
            }
        }
    }
    dfs(0, children, [0u64; NW], [0u64; NW], &mut leaves);
    leaves
}

fn assign_leaves_to_problem<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    leaves: &[([u64; NW], [u64; NW])],
    kind: Order2D,
    interleave_spins: bool,
) -> State<NW, TW, MW> {
    let l = prob.l;
    let sites = l * l;
    let order = site_order(l, kind);
    let mut mx = vec![[0u64; NW]; prob.n_majs];
    let mut mz = vec![[0u64; NW]; prob.n_majs];

    match prob.mode {
        Mode::SingleSpin => {
            for site in 0..sites {
                let rank = order[site];
                let (x0, z0) = leaves[2 * rank];
                let (x1, z1) = leaves[2 * rank + 1];
                mx[site * 2] = x0;
                mz[site * 2] = z0;
                mx[site * 2 + 1] = x1;
                mz[site * 2 + 1] = z1;
            }
        }
        Mode::FullSpin => {
            for site in 0..sites {
                let rank = order[site];
                for s in 0..2 {
                    let idx = if interleave_spins {
                        rank * 2 + s
                    } else {
                        s * sites + rank
                    };
                    let (x0, z0) = leaves[2 * idx];
                    let (x1, z1) = leaves[2 * idx + 1];
                    let m0 = (site * 2 + s) * 2;
                    mx[m0] = x0;
                    mz[m0] = z0;
                    mx[m0 + 1] = x1;
                    mz[m0 + 1] = z1;
                }
            }
        }
    }
    State::from_majoranas(prob, mx, mz)
}

pub fn init_balanced_ternary<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    kind: Order2D,
    interleave_spins: bool,
) -> State<NW, TW, MW> {
    let n = prob.n_qubits;
    let mut children = vec![[None; 3]; n];
    for q in 0..n {
        for b in 0..3 {
            let ch = 3 * q + 1 + b;
            if ch < n {
                children[q][b] = Some(ch);
            }
        }
    }
    let leaves = ternary_tree_leaves::<NW>(n, &children);
    assign_leaves_to_problem(prob, &leaves, kind, interleave_spins)
}

pub fn init_paired_binary_ternary<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    kind: Order2D,
    interleave_spins: bool,
) -> State<NW, TW, MW> {
    let n = prob.n_qubits;
    let mut children = vec![[None; 3]; n];
    for q in 0..n {
        let c1 = 2 * q + 1;
        let c2 = 2 * q + 2;
        if c1 < n {
            children[q][0] = Some(c1);
        }
        if c2 < n {
            children[q][2] = Some(c2);
        }
    }
    let leaves = ternary_tree_leaves::<NW>(n, &children);
    assign_leaves_to_problem(prob, &leaves, kind, interleave_spins)
}

pub fn init_random_ternary<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    kind: Order2D,
    interleave_spins: bool,
    rng: &mut Rng,
) -> State<NW, TW, MW> {
    let n = prob.n_qubits;
    let mut children = vec![[None; 3]; n];
    let mut open_slots: Vec<(usize, usize)> = vec![(0, 0), (0, 1), (0, 2)];
    for next_q in 1..n {
        let pick = rng.usize(open_slots.len());
        let (p, b) = open_slots.swap_remove(pick);
        children[p][b] = Some(next_q);
        open_slots.push((next_q, 0));
        open_slots.push((next_q, 1));
        open_slots.push((next_q, 2));
    }
    let leaves = ternary_tree_leaves::<NW>(n, &children);
    assign_leaves_to_problem(prob, &leaves, kind, interleave_spins)
}
