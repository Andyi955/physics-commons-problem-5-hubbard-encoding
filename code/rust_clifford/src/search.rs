use crate::problem::{Mode, Problem};
use crate::rng::Rng;
use crate::sp6::Sp6Table;
use crate::state::State;
use std::time::{Duration, Instant};

#[inline(always)]
fn is_nontrivial_clifford<const NW: usize, const TW: usize, const MW: usize>(
    st: &State<NW, TW, MW>,
    a: usize,
    b: usize,
    p: u8,
    q: u8,
) -> bool {
    let ca = st.q_cnt[a];
    let cb = st.q_cnt[b];
    let wta = ca[0] + ca[1] + ca[2];
    let wtb = cb[0] + cb[1] + cb[2];
    (wta > ca[p as usize]) && (wtb > cb[q as usize])
}

/// Fast steepest-descent 2-qubit Clifford optimization using O(n) incremental best-pair cache.
pub fn greedy_clifford_descent<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    max_steps: usize,
) -> usize {
    let n = st.n_qubits;
    let mut best_for = vec![(i32::MAX, 0usize, 0u8, 0u8); n];

    let recompute_one = |st: &State<NW, TW, MW>, a: usize| -> (i32, usize, u8, u8) {
        let mut bd = i32::MAX;
        let mut bb = 0usize;
        let mut bp = 0u8;
        let mut bq = 0u8;
        let wma = st.q_wmask[a];
        if wma == 0 {
            return (bd, bb, bp, bq);
        }
        for b in 0..n {
            if b == a || (wma & st.q_wmask[b]) == 0 {
                continue;
            }
            let (d, p, q) = st.eval_pair_best_overlap(a, b);
            if d < bd {
                bd = d;
                bb = b;
                bp = p;
                bq = q;
            }
        }
        (bd, bb, bp, bq)
    };

    for a in 0..n {
        best_for[a] = recompute_one(st, a);
    }

    let mut steps = 0usize;
    while steps < max_steps {
        let mut global_d = 0i32;
        let mut ga = 0usize;
        let mut gb = 0usize;
        let mut gp = 0u8;
        let mut gq = 0u8;
        for a in 0..n {
            let (d, b, p, q) = best_for[a];
            if d < global_d {
                global_d = d;
                ga = a;
                gb = b;
                gp = p;
                gq = q;
            }
        }
        if global_d >= 0 {
            break;
        }
        st.apply_clifford_2q(ga, gb, gp, gq);
        steps += 1;

        best_for[ga] = recompute_one(st, ga);
        best_for[gb] = recompute_one(st, gb);
        for i in 0..n {
            if i == ga || i == gb {
                continue;
            }
            if best_for[i].1 == ga || best_for[i].1 == gb {
                best_for[i] = recompute_one(st, i);
            } else {
                let wmi = st.q_wmask[i];
                if (wmi & st.q_wmask[ga]) != 0 {
                    let (d, p, q) = st.eval_pair_best_overlap(i, ga);
                    if d < best_for[i].0 {
                        best_for[i] = (d, ga, p, q);
                    }
                }
                if (wmi & st.q_wmask[gb]) != 0 {
                    let (d, p, q) = st.eval_pair_best_overlap(i, gb);
                    if d < best_for[i].0 {
                        best_for[i] = (d, gb, p, q);
                    }
                }
            }
        }
    }
    steps
}

/// Exhaustive 3-qubit Sp(6, F2) sweep (all 1,120 cosets!) over all connected qubit triples (a, b, c).
/// If `all_triples` is true (for n <= 64), scans ALL C(n, 3) triples; otherwise scans all overlapping triples.
pub fn greedy_sp6_sweep<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    sp6: &Sp6Table,
    all_triples: bool,
) -> i32 {
    let n = st.n_qubits;
    let start_cost = st.cost;

    loop {
        let mut improved = false;
        // Build overlap adjacency list
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for a in 0..n {
            let wma = st.q_wmask[a];
            for b in (a + 1)..n {
                if (wma & st.q_wmask[b]) != 0 {
                    adj[a].push(b);
                    adj[b].push(a);
                }
            }
        }

        if all_triples && n <= 64 {
            'outer_all: for a in 0..n {
                for b in (a + 1)..n {
                    let ab_ov = (st.q_wmask[a] & st.q_wmask[b]) != 0;
                    for c in (b + 1)..n {
                        if !ab_ov
                            && (st.q_wmask[a] & st.q_wmask[c]) == 0
                            && (st.q_wmask[b] & st.q_wmask[c]) == 0
                        {
                            continue;
                        }
                        let (d, idx) = sp6.eval_triple_all(st, a, b, c);
                        if d < 0 {
                            sp6.apply_coset(st, a, b, c, idx);
                            greedy_clifford_descent(st, 5000);
                            improved = true;
                            break 'outer_all;
                        }
                    }
                }
            }
        } else {
            // Connected triples: center b, neighbors a < c in adj[b]
            'outer_conn: for b in 0..n {
                let nb = &adj[b];
                for i in 0..nb.len() {
                    let a = nb[i];
                    for j in (i + 1)..nb.len() {
                        let c = nb[j];
                        let (d, idx) = sp6.eval_triple_all(st, a, b, c);
                        if d < 0 {
                            sp6.apply_coset(st, a, b, c, idx);
                            greedy_clifford_descent(st, 5000);
                            improved = true;
                            break 'outer_conn;
                        }
                    }
                }
            }
        }
        if !improved {
            break;
        }
    }
    st.cost - start_cost
}

/// Term-guided k-qubit symplectic transvection polish (k = 3, 4, ..., full term weight <= 12)!
/// Breaks OUT of ternary-tree local minima by directly compressing multi-qubit terms.
pub fn greedy_transvection_polish<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    deep: bool,
) -> i32 {
    let start_cost = st.cost;
    let mut sq = Vec::with_capacity(32);
    let mut sp = Vec::with_capacity(32);
    let mut vp = [0u8; 16];
    let mut vq = [0usize; 16];

    loop {
        let mut improved = false;
        for t in 0..st.n_terms {
            st.term_support_qview(t, &mut sq, &mut sp);
            let w = sq.len();
            if w < 3 {
                continue;
            }

            // 1. Full-term transvection reducing term t from weight w -> weight 1 (when w <= 12)
            if w <= 12 {
                for j in 0..w {
                    vq[j] = sq[j];
                    vp[j] = sp[j];
                }
                let mut best_full = (0i32, 0usize, 0u8);
                for flip_idx in 0..w {
                    let orig = sp[flip_idx];
                    for alt in 0..3u8 {
                        if alt == orig {
                            continue;
                        }
                        vp[flip_idx] = alt;
                        let d = st.eval_transvection_k(&vq[..w], &vp[..w]);
                        if d < best_full.0 {
                            best_full = (d, flip_idx, alt);
                        }
                    }
                    vp[flip_idx] = orig;
                }
                if best_full.0 < 0 {
                    vp[best_full.1] = best_full.2;
                    st.apply_transvection_k(&vq[..w], &vp[..w]);
                    greedy_clifford_descent(st, 5000);
                    improved = true;
                    continue;
                }
            }

            // 2. All 3-qubit sub-support transvections reducing term t by -2
            let w_cap = w.min(if deep { 9 } else { 6 });
            let mut found3 = false;
            'triples: for i in 0..w_cap {
                for j in (i + 1)..w_cap {
                    for k in (j + 1)..w_cap {
                        let qs = [sq[i], sq[j], sq[k]];
                        let base_ps = [sp[i], sp[j], sp[k]];
                        for flip in 0..3 {
                            let orig = base_ps[flip];
                            for alt in 0..3u8 {
                                if alt == orig {
                                    continue;
                                }
                                let mut ps = base_ps;
                                ps[flip] = alt;
                                if st.eval_transvection_k(&qs, &ps) < 0 {
                                    st.apply_transvection_k(&qs, &ps);
                                    greedy_clifford_descent(st, 5000);
                                    improved = true;
                                    found3 = true;
                                    break 'triples;
                                }
                            }
                        }
                    }
                }
            }
            if found3 {
                continue;
            }

            // 3. In deep mode, also check 4-qubit sub-support transvections for w >= 4
            if deep && w >= 4 {
                let w4 = w.min(7);
                'quads: for i in 0..w4 {
                    for j in (i + 1)..w4 {
                        for k in (j + 1)..w4 {
                            for l in (k + 1)..w4 {
                                let qs = [sq[i], sq[j], sq[k], sq[l]];
                                let base_ps = [sp[i], sp[j], sp[k], sp[l]];
                                for flip in 0..4 {
                                    let orig = base_ps[flip];
                                    for alt in 0..3u8 {
                                        if alt == orig {
                                            continue;
                                        }
                                        let mut ps = base_ps;
                                        ps[flip] = alt;
                                        if st.eval_transvection_k(&qs, &ps) < 0 {
                                            st.apply_transvection_k(&qs, &ps);
                                            greedy_clifford_descent(st, 5000);
                                            improved = true;
                                            break 'quads;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if !improved {
            break;
        }
    }
    st.cost - start_cost
}

/// Zero-cost plateau walk with short tabu list.
pub fn plateau_clifford_walk<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    max_plateau_steps: usize,
    rng: &mut Rng,
) -> i32 {
    let n = st.n_qubits;
    let start_cost = st.cost;
    let mut tabu_until = vec![0usize; n];
    let tenure = (n / 12).clamp(3, 12);
    let mut zeros: Vec<(usize, usize, u8, u8)> = Vec::with_capacity(256);

    for step in 1..=max_plateau_steps {
        zeros.clear();
        let mut best_neg = (0i32, 0usize, 0usize, 0u8, 0u8);

        let sample_all = n <= 128 || (step % 4 == 1);
        if sample_all {
            for a in 0..n {
                let wma = st.q_wmask[a];
                if wma == 0 {
                    continue;
                }
                for b in (a + 1)..n {
                    if (wma & st.q_wmask[b]) == 0 {
                        continue;
                    }
                    let d = st.eval_pair_9(a, b);
                    for p in 0..3 {
                        for q in 0..3 {
                            let val = d[p][q];
                            if val < best_neg.0 {
                                best_neg = (val, a, b, p as u8, q as u8);
                            } else if val == 0
                                && tabu_until[a] < step
                                && tabu_until[b] < step
                                && is_nontrivial_clifford(st, a, b, p as u8, q as u8)
                            {
                                zeros.push((a, b, p as u8, q as u8));
                            }
                        }
                    }
                }
            }
        } else {
            for _ in 0..(n * 4) {
                let a = rng.usize(n);
                let wma = st.q_wmask[a];
                if wma == 0 {
                    continue;
                }
                let mut b = rng.usize(n);
                for _ in 0..8 {
                    if b != a && (wma & st.q_wmask[b]) != 0 {
                        break;
                    }
                    b = rng.usize(n);
                }
                if b == a || (wma & st.q_wmask[b]) == 0 {
                    continue;
                }
                let d = st.eval_pair_9(a, b);
                for p in 0..3 {
                    for q in 0..3 {
                        let val = d[p][q];
                        if val < best_neg.0 {
                            best_neg = (val, a, b, p as u8, q as u8);
                        } else if val == 0
                            && tabu_until[a] < step
                            && tabu_until[b] < step
                            && is_nontrivial_clifford(st, a, b, p as u8, q as u8)
                        {
                            zeros.push((a, b, p as u8, q as u8));
                        }
                    }
                }
            }
        }

        if best_neg.0 < 0 {
            st.apply_clifford_2q(best_neg.1, best_neg.2, best_neg.3, best_neg.4);
            greedy_clifford_descent(st, 5000);
            continue;
        }
        if zeros.is_empty() {
            break;
        }
        let &(a, b, p, q) = &zeros[rng.usize(zeros.len())];
        st.apply_clifford_2q(a, b, p, q);
        tabu_until[a] = step + tenure;
        tabu_until[b] = step + tenure;
    }
    st.cost - start_cost
}

/// Exact 2-step (3-qubit) Clifford lookahead.
pub fn clifford_2step_lookahead<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    max_d1: i32,
    max_candidates: usize,
    rng: &mut Rng,
) -> i32 {
    let n = st.n_qubits;
    let start_cost = st.cost;
    let mut cands: Vec<(i32, usize, usize, u8, u8)> = Vec::with_capacity(2048);

    loop {
        cands.clear();
        for a in 0..n {
            let wma = st.q_wmask[a];
            if wma == 0 {
                continue;
            }
            for b in (a + 1)..n {
                if (wma & st.q_wmask[b]) == 0 {
                    continue;
                }
                let d = st.eval_pair_9(a, b);
                for p in 0..3 {
                    for q in 0..3 {
                        let val = d[p][q];
                        if val <= max_d1 && is_nontrivial_clifford(st, a, b, p as u8, q as u8) {
                            cands.push((val, a, b, p as u8, q as u8));
                        }
                    }
                }
            }
        }
        if cands.is_empty() {
            break;
        }
        rng.shuffle(&mut cands);
        cands.sort_by_key(|x| x.0);
        if cands.len() > max_candidates {
            cands.truncate(max_candidates);
        }

        let mut improved = false;
        for &(d1, a, b, p, q) in &cands {
            st.apply_clifford_2q(a, b, p, q);
            let mut best_d2 = -d1;
            let mut best2: Option<(usize, usize, u8, u8)> = None;

            let wma = st.q_wmask[a];
            let wmb = st.q_wmask[b];
            for c in 0..n {
                if c == a || c == b {
                    continue;
                }
                let wmc = st.q_wmask[c];
                if (wma & wmc) != 0 {
                    let (d2, p2, q2) = st.eval_pair_best_overlap(a, c);
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best2 = Some((a, c, p2, q2));
                    }
                }
                if (wmb & wmc) != 0 {
                    let (d2, p2, q2) = st.eval_pair_best_overlap(b, c);
                    if d2 < best_d2 {
                        best_d2 = d2;
                        best2 = Some((b, c, p2, q2));
                    }
                }
            }

            if let Some((a2, b2, p2, q2)) = best2 {
                st.apply_clifford_2q(a2, b2, p2, q2);
                greedy_clifford_descent(st, 5000);
                improved = true;
                break;
            } else {
                st.apply_clifford_2q(a, b, p, q);
            }
        }
        if !improved {
            break;
        }
    }
    st.cost - start_cost
}

/// Exhaustive Majorana-side local polish.
pub fn greedy_maj_polish<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    exhaustive_pairs: bool,
) -> i32 {
    let start_cost = st.cost;
    let n_modes = prob.n_modes;
    let sites = prob.l * prob.l;

    loop {
        let mut improved = false;

        for u in 0..n_modes {
            if st.eval_even_reflection(prob, &[2 * u, 2 * u + 1]) < 0 {
                st.apply_even_reflection(prob, &[2 * u, 2 * u + 1]);
                improved = true;
            }
        }

        match prob.mode {
            Mode::SingleSpin => {
                for &(u, v) in &prob.bonds {
                    if st.try_mode_swap(prob, u, v, false, -1).is_some() {
                        improved = true;
                    }
                    if st.try_mode_swap(prob, u, v, true, -1).is_some() {
                        improved = true;
                    }
                }
            }
            Mode::FullSpin => {
                for &(u, v) in &prob.bonds {
                    for s in 0..2 {
                        let mu = u * 2 + s;
                        let mv = v * 2 + s;
                        if st.try_mode_swap(prob, mu, mv, false, -1).is_some() {
                            improved = true;
                        }
                        if st.try_mode_swap(prob, mu, mv, true, -1).is_some() {
                            improved = true;
                        }
                    }
                }
                for u in 0..sites {
                    if st.try_mode_swap(prob, u * 2, u * 2 + 1, false, -1).is_some() {
                        improved = true;
                    }
                }
            }
        }

        match prob.mode {
            Mode::SingleSpin => {
                for &(u, v) in &prob.bonds {
                    let s = [2 * u, 2 * u + 1, 2 * v, 2 * v + 1];
                    if st.eval_even_reflection(prob, &s) < 0 {
                        st.apply_even_reflection(prob, &s);
                        improved = true;
                    }
                }
                for &[u0, u1, u2, u3] in &prob.plaquettes {
                    for bits in 0..16usize {
                        let s = [
                            2 * u0 + (bits & 1),
                            2 * u1 + ((bits >> 1) & 1),
                            2 * u2 + ((bits >> 2) & 1),
                            2 * u3 + ((bits >> 3) & 1),
                        ];
                        if st.eval_even_reflection(prob, &s) < 0 {
                            st.apply_even_reflection(prob, &s);
                            improved = true;
                        }
                    }
                }
            }
            Mode::FullSpin => {
                for u in 0..sites {
                    let b = u * 4;
                    let s = [b, b + 1, b + 2, b + 3];
                    if st.eval_even_reflection(prob, &s) < 0 {
                        st.apply_even_reflection(prob, &s);
                        improved = true;
                    }
                }
                for &(u, v) in &prob.bonds {
                    for sp in 0..2 {
                        let bu = (u * 2 + sp) * 2;
                        let bv = (v * 2 + sp) * 2;
                        let s = [bu, bu + 1, bv, bv + 1];
                        if st.eval_even_reflection(prob, &s) < 0 {
                            st.apply_even_reflection(prob, &s);
                            improved = true;
                        }
                    }
                }
            }
        }

        match prob.mode {
            Mode::SingleSpin => {
                for &(u, v) in &prob.bonds {
                    for ku in 0..2 {
                        for kv in 0..2 {
                            let s = [2 * u + ku, 2 * v + kv];
                            if st.eval_even_reflection(prob, &s) < 0 {
                                st.apply_even_reflection(prob, &s);
                                improved = true;
                            }
                        }
                    }
                }
            }
            Mode::FullSpin => {
                for &(u, v) in &prob.bonds {
                    for sp in 0..2 {
                        let bu = (u * 2 + sp) * 2;
                        let bv = (v * 2 + sp) * 2;
                        for ku in 0..2 {
                            for kv in 0..2 {
                                let s = [bu + ku, bv + kv];
                                if st.eval_even_reflection(prob, &s) < 0 {
                                    st.apply_even_reflection(prob, &s);
                                    improved = true;
                                }
                            }
                        }
                    }
                }
            }
        }

        if exhaustive_pairs && n_modes <= 256 {
            for u in 0..n_modes {
                for v in (u + 1)..n_modes {
                    if st.try_mode_swap(prob, u, v, false, -1).is_some() {
                        improved = true;
                    } else if st.try_mode_swap(prob, u, v, true, -1).is_some() {
                        improved = true;
                    }
                }
            }
            if prob.n_majs <= 256 {
                for m1 in 0..prob.n_majs {
                    for m2 in (m1 + 1)..prob.n_majs {
                        if st.eval_even_reflection(prob, &[m1, m2]) < 0 {
                            st.apply_even_reflection(prob, &[m1, m2]);
                            improved = true;
                        }
                    }
                }
            }
        }

        if !improved {
            break;
        }
    }

    st.cost - start_cost
}

/// Full hybrid polish: 2q Clifford + plateau + k-qubit transvections + 2-step lookahead + Majorana polish!
pub fn hybrid_polish<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    rng: &mut Rng,
    deep: bool,
) -> i32 {
    let start_cost = st.cost;
    for _round in 0..20 {
        let before = st.cost;
        greedy_clifford_descent(st, 50_000);
        let plat_steps = if deep { 50 } else { 10 };
        plateau_clifford_walk(st, plat_steps, rng);
        greedy_transvection_polish(st, deep);
        if deep {
            let max_cands = if st.n_qubits <= 128 { 800 } else { 300 };
            clifford_2step_lookahead(st, 4, max_cands, rng);
        }
        st.sync_to_maj_view(prob);
        let d_maj = greedy_maj_polish(st, prob, deep && st.n_qubits <= 128);
        st.sync_to_qubit_view();
        if d_maj < 0 {
            greedy_clifford_descent(st, 50_000);
        }
        if st.cost >= before {
            break;
        }
    }
    st.sync_to_maj_view(prob);
    st.sync_to_qubit_view();
    st.cost - start_cost
}

/// Exact O(n)-per-step Steepest-Non-Tabu 2-qubit Clifford Tabu Search burst!
pub fn tabu_clifford_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    steps: usize,
    tenure_base: u32,
    tenure_span: u32,
    cost_ceiling: i32,
    best: &mut State<NW, TW, MW>,
    rng: &mut Rng,
) -> bool {
    let n = st.n_qubits;
    let mut tabu_until = vec![0u32; n * n];
    let mut best_for = vec![(i32::MAX, 0usize, 0u8, 0u8); n];

    let max_t = (tenure_base + tenure_span + 4) as usize;
    let mut expire_ring: Vec<Vec<(u16, u16)>> = vec![Vec::new(); max_t];

    let eval_pair_nontrivial = |st: &State<NW, TW, MW>, a: usize, b: usize| -> (i32, u8, u8) {
        if (st.q_wmask[a] & st.q_wmask[b]) == 0 {
            return (i32::MAX, 0, 0);
        }
        let d = st.eval_pair_9(a, b);
        let mut bd = i32::MAX;
        let mut bp = 0u8;
        let mut bq = 0u8;
        for p in 0..3 {
            for q in 0..3 {
                let v = d[p][q];
                if v < bd && (v != 0 || is_nontrivial_clifford(st, a, b, p as u8, q as u8)) {
                    bd = v;
                    bp = p as u8;
                    bq = q as u8;
                }
            }
        }
        (bd, bp, bq)
    };

    let recompute_row = |st: &State<NW, TW, MW>,
                         a: usize,
                         step: u32,
                         best_cost: i32,
                         tabu_until: &[u32]|
     -> (i32, usize, u8, u8) {
        let mut bd = i32::MAX;
        let mut bb = 0usize;
        let mut bp = 0u8;
        let mut bq = 0u8;
        let wma = st.q_wmask[a];
        if wma == 0 {
            return (bd, bb, bp, bq);
        }
        let row_off = a * n;
        for b in 0..n {
            if b == a || (wma & st.q_wmask[b]) == 0 {
                continue;
            }
            let (d, p, q) = eval_pair_nontrivial(st, a, b);
            if d < bd {
                let is_tabu = tabu_until[row_off + b] > step;
                if !is_tabu || (st.cost + d < best_cost) {
                    bd = d;
                    bb = b;
                    bp = p;
                    bq = q;
                }
            }
        }
        (bd, bb, bp, bq)
    };

    for a in 0..n {
        best_for[a] = recompute_row(st, a, 0, best.cost, &tabu_until);
    }

    let mut found_new_best = false;
    for step_u in 1..=(steps as u32) {
        let slot = (step_u as usize) % max_t;
        if !expire_ring[slot].is_empty() {
            let expired = std::mem::take(&mut expire_ring[slot]);
            for (u16a, u16b) in expired {
                let a = u16a as usize;
                let b = u16b as usize;
                if tabu_until[a * n + b] <= step_u {
                    let (d, p, q) = eval_pair_nontrivial(st, a, b);
                    if d < best_for[a].0 {
                        best_for[a] = (d, b, p, q);
                    }
                    if d < best_for[b].0 {
                        best_for[b] = (d, a, q, p);
                    }
                }
            }
        }

        let mut global_d = i32::MAX;
        let mut tie_count = 0usize;
        let mut ga = 0usize;
        let mut gb = 0usize;
        let mut gp = 0u8;
        let mut gq = 0u8;
        for a in 0..n {
            let (d, b, p, q) = best_for[a];
            if d < global_d {
                global_d = d;
                ga = a;
                gb = b;
                gp = p;
                gq = q;
                tie_count = 1;
            } else if d == global_d && d < i32::MAX {
                tie_count += 1;
                if rng.usize(tie_count) == 0 {
                    ga = a;
                    gb = b;
                    gp = p;
                    gq = q;
                }
            }
        }

        if global_d == i32::MAX || st.cost + global_d > cost_ceiling {
            break;
        }

        st.apply_clifford_2q(ga, gb, gp, gq);

        if st.cost < best.cost {
            *best = st.clone();
            found_new_best = true;
        }

        let ten = tenure_base + rng.usize(tenure_span as usize + 1) as u32;
        let exp_step = step_u + ten;
        tabu_until[ga * n + gb] = exp_step;
        tabu_until[gb * n + ga] = exp_step;
        expire_ring[(exp_step as usize) % max_t].push((ga as u16, gb as u16));

        best_for[ga] = recompute_row(st, ga, step_u, best.cost, &tabu_until);
        best_for[gb] = recompute_row(st, gb, step_u, best.cost, &tabu_until);
        for i in 0..n {
            if i == ga || i == gb {
                continue;
            }
            if best_for[i].1 == ga || best_for[i].1 == gb {
                best_for[i] = recompute_row(st, i, step_u, best.cost, &tabu_until);
            } else {
                let wmi = st.q_wmask[i];
                let row_off = i * n;
                if (wmi & st.q_wmask[ga]) != 0 {
                    let (d, p, q) = eval_pair_nontrivial(st, i, ga);
                    if d < best_for[i].0
                        && (tabu_until[row_off + ga] <= step_u || st.cost + d < best.cost)
                    {
                        best_for[i] = (d, ga, p, q);
                    }
                }
                if (wmi & st.q_wmask[gb]) != 0 {
                    let (d, p, q) = eval_pair_nontrivial(st, i, gb);
                    if d < best_for[i].0
                        && (tabu_until[row_off + gb] <= step_u || st.cost + d < best.cost)
                    {
                        best_for[i] = (d, gb, p, q);
                    }
                }
            }
        }
    }
    found_new_best
}

/// Adaptive-T SA burst on 2-qubit Cliffords; returns (uphill_proposed, uphill_accepted).
pub fn adaptive_sa_clifford_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    steps: usize,
    temp: f64,
    cost_ceiling: i32,
    rng: &mut Rng,
) -> (usize, usize) {
    let n = st.n_qubits;
    let inv_t = if temp > 1e-9 { 1.0 / temp } else { 1e9 };
    let mut up_prop = 0usize;
    let mut up_acc = 0usize;

    for _ in 0..steps {
        let a = rng.usize(n);
        let wma = st.q_wmask[a];
        if wma == 0 {
            continue;
        }
        let mut b = rng.usize(n);
        for _ in 0..10 {
            if b != a && (wma & st.q_wmask[b]) != 0 {
                break;
            }
            b = rng.usize(n);
        }
        if b == a || (wma & st.q_wmask[b]) == 0 {
            continue;
        }

        let d = st.eval_pair_9(a, b);
        let (delta, p, q) = if rng.usize(10) < 8 {
            let mut bd = d[0][0];
            let mut bp = 0u8;
            let mut bq = 0u8;
            for pi in 0..3 {
                for qi in 0..3 {
                    let v = d[pi][qi];
                    if v < bd {
                        bd = v;
                        bp = pi as u8;
                        bq = qi as u8;
                    }
                }
            }
            (bd, bp, bq)
        } else {
            let idx = rng.usize(9);
            let pi = idx / 3;
            let qi = idx % 3;
            (d[pi][qi], pi as u8, qi as u8)
        };

        if delta <= 0 {
            if delta < 0 || is_nontrivial_clifford(st, a, b, p, q) {
                st.apply_clifford_2q(a, b, p, q);
            }
        } else {
            up_prop += 1;
            if st.cost + delta <= cost_ceiling
                && delta <= 40
                && rng.f64() < (-(delta as f64) * inv_t).exp()
            {
                st.apply_clifford_2q(a, b, p, q);
                up_acc += 1;
            }
        }
    }
    (up_prop, up_acc)
}

/// Adaptive-T SA burst on term-guided 3-qubit & k-qubit transvections T_V!
/// Allows non-tree Clifford topology jumps cleanly!
pub fn adaptive_sa_transvection_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    steps: usize,
    temp: f64,
    cost_ceiling: i32,
    rng: &mut Rng,
) -> (usize, usize) {
    let inv_t = if temp > 1e-9 { 1.0 / temp } else { 1e9 };
    let mut up_prop = 0usize;
    let mut up_acc = 0usize;
    let mut sq = Vec::with_capacity(32);
    let mut sp = Vec::with_capacity(32);
    let mut vq = [0usize; 16];
    let mut vp = [0u8; 16];

    for _ in 0..steps {
        let t = rng.usize(st.n_terms);
        st.term_support_qview(t, &mut sq, &mut sp);
        let w = sq.len();
        if w < 3 {
            continue;
        }

        // Choose either a 3-qubit sub-support transvection (70%) or full-term transvection (30%, if w<=10)
        let k = if w <= 10 && rng.usize(10) < 3 {
            for j in 0..w {
                vq[j] = sq[j];
                vp[j] = sp[j];
            }
            w
        } else {
            // Pick 3 distinct indices from 0..w
            let i0 = rng.usize(w);
            let mut i1 = rng.usize(w - 1);
            if i1 >= i0 {
                i1 += 1;
            }
            let mut i2 = rng.usize(w - 2);
            let (lo, hi) = if i0 < i1 { (i0, i1) } else { (i1, i0) };
            if i2 >= lo {
                i2 += 1;
            }
            if i2 >= hi {
                i2 += 1;
            }
            vq[0] = sq[i0];
            vq[1] = sq[i1];
            vq[2] = sq[i2];
            vp[0] = sp[i0];
            vp[1] = sp[i1];
            vp[2] = sp[i2];
            3
        };

        // Pick best flip among the 2*k weight-reducing transvections for this support!
        let mut best_d = i32::MAX;
        let mut best_flip = 0usize;
        let mut best_alt = 0u8;
        for f in 0..k {
            let orig = vp[f];
            for alt in 0..3u8 {
                if alt == orig {
                    continue;
                }
                vp[f] = alt;
                let d = st.eval_transvection_k(&vq[..k], &vp[..k]);
                if d < best_d {
                    best_d = d;
                    best_flip = f;
                    best_alt = alt;
                }
            }
            vp[f] = orig;
        }

        if best_d <= 0 {
            vp[best_flip] = best_alt;
            st.apply_transvection_k(&vq[..k], &vp[..k]);
        } else {
            up_prop += 1;
            if st.cost + best_d <= cost_ceiling
                && best_d <= 40
                && rng.f64() < (-(best_d as f64) * inv_t).exp()
            {
                vp[best_flip] = best_alt;
                st.apply_transvection_k(&vq[..k], &vp[..k]);
                up_acc += 1;
            }
        }
    }
    (up_prop, up_acc)
}

/// Adaptive-T SA burst on Majorana-orbit moves (mode swaps, Maj swaps, 4/8-Maj reflections, 3-cycles).
pub fn adaptive_sa_maj_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    steps: usize,
    temp: f64,
    cost_ceiling: i32,
    rng: &mut Rng,
) -> (usize, usize) {
    let n_modes = prob.n_modes;
    let n_majs = prob.n_majs;
    let sites = prob.l * prob.l;
    let inv_t = if temp > 1e-9 { 1.0 / temp } else { 1e9 };
    let mut up_prop = 0usize;
    let mut up_acc = 0usize;

    for _ in 0..steps {
        let cur = st.cost;
        let mv = rng.usize(100);
        if mv < 32 {
            // Mode swap (adjacent, dist-2, or global)
            let (u, v) = match rng.usize(20) {
                0..=10 => {
                    let (su, sv) = prob.bonds[rng.usize(prob.bonds.len())];
                    match prob.mode {
                        Mode::SingleSpin => (su, sv),
                        Mode::FullSpin => {
                            let sp = rng.usize(2);
                            (su * 2 + sp, sv * 2 + sp)
                        }
                    }
                }
                11..=14 => {
                    let s0 = rng.usize(sites);
                    let nb1 = &prob.site_neighbors[s0];
                    let s1 = nb1[rng.usize(nb1.len())];
                    let nb2 = &prob.site_neighbors[s1];
                    let s2 = nb2[rng.usize(nb2.len())];
                    match prob.mode {
                        Mode::SingleSpin => (s0, s2),
                        Mode::FullSpin => {
                            let sp = rng.usize(2);
                            (s0 * 2 + sp, s2 * 2 + sp)
                        }
                    }
                }
                _ => (rng.usize(n_modes), rng.usize(n_modes)),
            };
            if u != v {
                let twist = rng.usize(2) == 1;
                let (a0, a1) = (2 * u, 2 * u + 1);
                let (b0, b1) = if twist { (2 * v + 1, 2 * v) } else { (2 * v, 2 * v + 1) };
                let d1 = st.apply_even_reflection(prob, &[a0, b0]);
                let d2 = st.apply_even_reflection(prob, &[a1, b1]);
                let delta = d1 + d2;
                let accept = if delta <= 0 {
                    true
                } else {
                    up_prop += 1;
                    let ok = cur + delta <= cost_ceiling
                        && delta <= 40
                        && rng.f64() < (-(delta as f64) * inv_t).exp();
                    if ok {
                        up_acc += 1;
                    }
                    ok
                };
                if !accept {
                    st.apply_even_reflection(prob, &[a1, b1]);
                    st.apply_even_reflection(prob, &[a0, b0]);
                }
            }
        } else if mv < 55 {
            // Single Majorana pair swap
            let (m1, m2) = if rng.usize(10) < 6 {
                if rng.usize(4) == 0 {
                    let u = rng.usize(n_modes);
                    (2 * u, 2 * u + 1)
                } else {
                    let (su, sv) = prob.bonds[rng.usize(prob.bonds.len())];
                    match prob.mode {
                        Mode::SingleSpin => (2 * su + rng.usize(2), 2 * sv + rng.usize(2)),
                        Mode::FullSpin => {
                            let sp = rng.usize(2);
                            ((su * 2 + sp) * 2 + rng.usize(2), (sv * 2 + sp) * 2 + rng.usize(2))
                        }
                    }
                }
            } else {
                (rng.usize(n_majs), rng.usize(n_majs))
            };
            if m1 != m2 {
                let delta = st.eval_even_reflection(prob, &[m1, m2]);
                if delta <= 0 {
                    st.apply_even_reflection(prob, &[m1, m2]);
                } else {
                    up_prop += 1;
                    if cur + delta <= cost_ceiling
                        && delta <= 40
                        && rng.f64() < (-(delta as f64) * inv_t).exp()
                    {
                        st.apply_even_reflection(prob, &[m1, m2]);
                        up_acc += 1;
                    }
                }
            }
        } else if mv < 85 {
            // 4-Majorana reflection!
            let sub: [usize; 4] = match rng.usize(4) {
                0 => {
                    let (su, sv) = prob.bonds[rng.usize(prob.bonds.len())];
                    match prob.mode {
                        Mode::SingleSpin => [2 * su, 2 * su + 1, 2 * sv, 2 * sv + 1],
                        Mode::FullSpin => {
                            let sp = rng.usize(2);
                            let bu = (su * 2 + sp) * 2;
                            let bv = (sv * 2 + sp) * 2;
                            [bu, bu + 1, bv, bv + 1]
                        }
                    }
                }
                1 => {
                    let p = prob.plaquettes[rng.usize(prob.plaquettes.len())];
                    match prob.mode {
                        Mode::SingleSpin => [
                            2 * p[0] + rng.usize(2),
                            2 * p[1] + rng.usize(2),
                            2 * p[2] + rng.usize(2),
                            2 * p[3] + rng.usize(2),
                        ],
                        Mode::FullSpin => {
                            let sp = rng.usize(2);
                            [
                                (p[0] * 2 + sp) * 2 + rng.usize(2),
                                (p[1] * 2 + sp) * 2 + rng.usize(2),
                                (p[2] * 2 + sp) * 2 + rng.usize(2),
                                (p[3] * 2 + sp) * 2 + rng.usize(2),
                            ]
                        }
                    }
                }
                2 if prob.mode == Mode::FullSpin => {
                    let u = rng.usize(sites);
                    let b = u * 4;
                    [b, b + 1, b + 2, b + 3]
                }
                _ => {
                    let u = rng.usize(n_modes);
                    let mut v = rng.usize(n_modes);
                    if v == u {
                        v = (u + 1) % n_modes;
                    }
                    [2 * u, 2 * u + 1, 2 * v, 2 * v + 1]
                }
            };
            let delta = st.eval_even_reflection(prob, &sub);
            if delta <= 0 {
                st.apply_even_reflection(prob, &sub);
            } else {
                up_prop += 1;
                if cur + delta <= cost_ceiling
                    && delta <= 40
                    && rng.f64() < (-(delta as f64) * inv_t).exp()
                {
                    st.apply_even_reflection(prob, &sub);
                    up_acc += 1;
                }
            }
        } else {
            // 8-Majorana plaquette reflection
            let p = prob.plaquettes[rng.usize(prob.plaquettes.len())];
            let sub: [usize; 8] = match prob.mode {
                Mode::SingleSpin => [
                    2 * p[0], 2 * p[0] + 1, 2 * p[1], 2 * p[1] + 1,
                    2 * p[2], 2 * p[2] + 1, 2 * p[3], 2 * p[3] + 1,
                ],
                Mode::FullSpin => {
                    let sp = rng.usize(2);
                    [
                        (p[0] * 2 + sp) * 2, (p[0] * 2 + sp) * 2 + 1,
                        (p[1] * 2 + sp) * 2, (p[1] * 2 + sp) * 2 + 1,
                        (p[2] * 2 + sp) * 2, (p[2] * 2 + sp) * 2 + 1,
                        (p[3] * 2 + sp) * 2, (p[3] * 2 + sp) * 2 + 1,
                    ]
                }
            };
            let delta = st.eval_even_reflection(prob, &sub);
            if delta <= 0 {
                st.apply_even_reflection(prob, &sub);
            } else {
                up_prop += 1;
                if cur + delta <= cost_ceiling
                    && delta <= 40
                    && rng.f64() < (-(delta as f64) * inv_t).exp()
                {
                    st.apply_even_reflection(prob, &sub);
                    up_acc += 1;
                }
            }
        }
    }
    (up_prop, up_acc)
}

/// Fixed LAHC burst on 2-qubit Cliffords (with positive slack headroom!).
pub fn lahc_clifford_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    steps: usize,
    hist: &mut [i32],
    hist_idx: &mut usize,
    cost_ceiling: i32,
    rng: &mut Rng,
) {
    let n = st.n_qubits;
    let hlen = hist.len();
    for _ in 0..steps {
        let a = rng.usize(n);
        let wma = st.q_wmask[a];
        if wma == 0 {
            continue;
        }
        let mut b = rng.usize(n);
        for _ in 0..10 {
            if b != a && (wma & st.q_wmask[b]) != 0 {
                break;
            }
            b = rng.usize(n);
        }
        if b == a || (wma & st.q_wmask[b]) == 0 {
            continue;
        }

        let d = st.eval_pair_9(a, b);
        let (delta, p, q) = if rng.usize(10) < 8 {
            let mut bd = d[0][0];
            let mut bp = 0u8;
            let mut bq = 0u8;
            for pi in 0..3 {
                for qi in 0..3 {
                    let v = d[pi][qi];
                    if v < bd {
                        bd = v;
                        bp = pi as u8;
                        bq = qi as u8;
                    }
                }
            }
            (bd, bp, bq)
        } else {
            let idx = rng.usize(9);
            let pi = idx / 3;
            let qi = idx % 3;
            (d[pi][qi], pi as u8, qi as u8)
        };

        let cur = st.cost;
        let nc = cur + delta;
        let h_val = hist[*hist_idx];
        if nc <= cost_ceiling && (nc <= cur || nc <= h_val) {
            if delta != 0 || is_nontrivial_clifford(st, a, b, p, q) {
                st.apply_clifford_2q(a, b, p, q);
            }
        }
        if st.cost < hist[*hist_idx] || st.cost <= cur {
            hist[*hist_idx] = st.cost;
        }
        *hist_idx += 1;
        if *hist_idx == hlen {
            *hist_idx = 0;
        }
    }
}

/// Structured kick to escape deep local minima (now includes 3-qubit transvections!).
pub fn apply_kick<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    kick_type: usize,
    strength: usize,
    rng: &mut Rng,
) {
    let n = st.n_qubits;
    match kick_type % 5 {
        0 => {
            // Localized Clifford cluster kick
            let seed = rng.usize(n);
            let mut cluster = vec![seed];
            let wms = st.q_wmask[seed];
            for b in 0..n {
                if b != seed && (wms & st.q_wmask[b]) != 0 {
                    cluster.push(b);
                }
            }
            if cluster.len() < 2 {
                cluster.push((seed + 1) % n);
            }
            for _ in 0..strength {
                let a = cluster[rng.usize(cluster.len())];
                let b = cluster[rng.usize(cluster.len())];
                if a != b {
                    st.apply_clifford_2q(a, b, rng.usize(3) as u8, rng.usize(3) as u8);
                }
            }
        }
        1 => {
            // Non-tree 3-qubit & term-guided transvection kick!
            let ceil = st.cost + 80;
            let _ = adaptive_sa_transvection_burst(st, strength * 12, 4.0, ceil, rng);
        }
        2 => {
            // Majorana 4-reflection & mode-swap kick
            st.sync_to_maj_view(prob);
            let ceil = st.cost + 80;
            let _ = adaptive_sa_maj_burst(st, prob, strength * 30, 3.0, ceil, rng);
            st.sync_to_qubit_view();
        }
        3 => {
            // Small-delta guided 2q Clifford kick
            for _ in 0..strength {
                let a = rng.usize(n);
                let wma = st.q_wmask[a];
                if wma == 0 {
                    continue;
                }
                let mut best = (i32::MAX, 0usize, 0u8, 0u8);
                for _ in 0..16 {
                    let b = rng.usize(n);
                    if b != a && (wma & st.q_wmask[b]) != 0 {
                        let (d, p, q) = st.eval_pair_best_overlap(a, b);
                        if d < best.0 && is_nontrivial_clifford(st, a, b, p, q) {
                            best = (d, b, p, q);
                        }
                    }
                }
                if best.0 < i32::MAX {
                    st.apply_clifford_2q(a, best.1, best.2, best.3);
                }
            }
        }
        _ => {
            // Random mode swaps kick
            st.sync_to_maj_view(prob);
            let n_modes = prob.n_modes;
            for _ in 0..strength {
                let u = rng.usize(n_modes);
                let v = rng.usize(n_modes);
                if u != v {
                    let _ = st.try_mode_swap(prob, u, v, rng.usize(2) == 1, i32::MAX);
                }
            }
            st.sync_to_qubit_view();
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum WorkerAlgo {
    /// Slow full-budget Adaptive SA interleaving 2q-Clifford + Sp(6) + Transvections + Majorana!
    SlowAnnealHybrid,
    /// Exact O(n) Steepest-Non-Tabu Clifford Tabu + Transvections + Adaptive Majorana SA
    TabuCoEvolve,
    /// Sp(6, F2) 1120-coset Non-Tree Explorer (takes multi-gate 3-qubit Cliffords to escape trees!)
    Sp6NonTreeExplorer,
    /// Spatial 3x3 / 4x4 Patch Ruin-and-Recreate + Local Clifford Re-compression
    PatchRuinRecreate,
}

#[inline]
fn adapt_temp(temp: &mut f64, up_prop: usize, up_acc: usize, target_acc: f64) {
    if up_prop >= 20 {
        let rate = up_acc as f64 / up_prop as f64;
        if rate > target_acc * 1.15 {
            *temp = (*temp * 0.90).max(0.05);
        } else if rate < target_acc * 0.85 {
            *temp = (*temp * 1.12).min(15.0);
        }
    }
}

/// Apply one burst of Sp(6, F2) non-tree moves on random connected triples (a, b, c).
pub fn sp6_nontree_burst<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    sp6: &Sp6Table,
    attempts: usize,
    min_gates: usize,
    max_delta: i32,
    cost_ceiling: i32,
    rng: &mut Rng,
) {
    let n = st.n_qubits;
    for _ in 0..attempts {
        let b = rng.usize(n);
        let wmb = st.q_wmask[b];
        if wmb == 0 {
            continue;
        }
        // Pick two distinct neighbors a, c overlapping with b
        let mut a = b;
        for _ in 0..12 {
            let cand = rng.usize(n);
            if cand != b && (wmb & st.q_wmask[cand]) != 0 {
                a = cand;
                break;
            }
        }
        if a == b {
            continue;
        }
        let mut c = b;
        let wma = st.q_wmask[a];
        for _ in 0..12 {
            let cand = rng.usize(n);
            if cand != b && cand != a && ((wmb | wma) & st.q_wmask[cand]) != 0 {
                c = cand;
                break;
            }
        }
        if c == b {
            continue;
        }
        let allowed_d = max_delta.min(cost_ceiling - st.cost);
        if allowed_d < -100 {
            continue;
        }
        if let Some((_d, idx)) = sp6.sample_triple_move(st, a, b, c, min_gates, allowed_d, rng) {
            sp6.apply_coset(st, a, b, c, idx);
        }
    }
}

/// Spatial patch perturbation: pick a p x p patch (p = 3 or 4) on the L x L lattice,
/// perform intense local Majorana swaps/reflections + local Clifford SA on active patch qubits!
pub fn patch_ruin_recreate<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    sp6: &Sp6Table,
    ceiling: i32,
    rng: &mut Rng,
) {
    let l = prob.l;
    let (r0, r1, c0, c1) = if l == 16 && rng.usize(10) < 7 {
        // Surgically target the 6 bloated cuts identified by cut-profile audit in 10104!
        let (br0, br1, bc0, bc1) = match rng.usize(4) {
            0 => (8usize, 15usize, 6usize, 11usize), // [9..15]x[8..9] (+8)
            1 => (7, 12, 0, 5),                      // [8..11]x[0..4] (+4)
            2 => (0, 6, 8, 15),                      // [0..5]x[9..15] & [0..3]x[9..15] (+8)
            _ => (3, 9, 4, 10),                      // [4..6]x[7..9] & [6..8]x[5..7] (+8)
        };
        let jr = rng.usize(3);
        let jc = rng.usize(3);
        (
            br0.saturating_sub(jr),
            (br1 + rng.usize(2)).min(l - 1),
            bc0.saturating_sub(jc),
            (bc1 + rng.usize(2)).min(l - 1),
        )
    } else {
        let p = if l >= 16 {
            match rng.usize(4) {
                0 => 4,
                1 => 5,
                2 => 6,
                _ => 8,
            }
        } else if l >= 8 && rng.usize(2) == 0 {
            4
        } else {
            3.min(l)
        };
        let rr = rng.usize(l - p + 1);
        let cc = rng.usize(l - p + 1);
        (rr, rr + p - 1, cc, cc + p - 1)
    };

    let mut patch_modes = Vec::with_capacity((r1 - r0 + 1) * (c1 - c0 + 1) * 2);
    for r in r0..=r1 {
        for c in c0..=c1 {
            let site = r * l + c;
            match prob.mode {
                Mode::SingleSpin => patch_modes.push(site),
                Mode::FullSpin => {
                    patch_modes.push(site * 2);
                    patch_modes.push(site * 2 + 1);
                }
            }
        }
    }

    // 1. Intense localized Majorana swaps & 4-Majorana reflections inside the patch!
    st.sync_to_maj_view(prob);
    let pm = patch_modes.len();
    let mut temp = 2.2f64;
    for step in 0..1500 {
        if step % 250 == 0 {
            temp *= 0.65;
        }
        let inv_t = 1.0 / temp;
        let cur = st.cost;
        if rng.usize(3) < 2 {
            // Mode swap inside patch
            let u = patch_modes[rng.usize(pm)];
            let v = patch_modes[rng.usize(pm)];
            if u != v {
                let twist = rng.usize(2) == 1;
                let (a0, a1) = (2 * u, 2 * u + 1);
                let (b0, b1) = if twist { (2 * v + 1, 2 * v) } else { (2 * v, 2 * v + 1) };
                let d1 = st.apply_even_reflection(prob, &[a0, b0]);
                let d2 = st.apply_even_reflection(prob, &[a1, b1]);
                let d = d1 + d2;
                let ok = cur + d <= ceiling && (d <= 0 || rng.f64() < (-(d as f64) * inv_t).exp());
                if !ok {
                    st.apply_even_reflection(prob, &[a1, b1]);
                    st.apply_even_reflection(prob, &[a0, b0]);
                }
            }
        } else {
            // 4-Majorana reflection inside patch (2 random modes)
            let u = patch_modes[rng.usize(pm)];
            let mut v = patch_modes[rng.usize(pm)];
            if v == u {
                v = patch_modes[(rng.usize(pm) + 1) % pm];
            }
            if u != v {
                let sub = [2 * u, 2 * u + 1, 2 * v, 2 * v + 1];
                let d = st.eval_even_reflection(prob, &sub);
                if cur + d <= ceiling && (d <= 0 || rng.f64() < (-(d as f64) * inv_t).exp()) {
                    st.apply_even_reflection(prob, &sub);
                }
            }
        }
    }

    // Collect qubits active in patch modes
    let mut active_qs = Vec::new();
    let mut used_q = vec![false; st.n_qubits];
    for &u in &patch_modes {
        for m in [2 * u, 2 * u + 1] {
            for w in 0..NW {
                let mut bits = st.mx[m][w] | st.mz[m][w];
                while bits != 0 {
                    let b = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let q = (w << 6) + b;
                    if q < st.n_qubits && !used_q[q] {
                        used_q[q] = true;
                        active_qs.push(q);
                    }
                }
            }
        }
    }
    st.sync_to_qubit_view();

    // 2. Localized 2q & Sp(6) Clifford re-optimization on the active patch qubits!
    let aq = active_qs.len();
    if aq >= 3 {
        let mut temp_c = 1.8f64;
        for step in 0..3500 {
            if step % 600 == 0 {
                temp_c *= 0.65;
            }
            let a = active_qs[rng.usize(aq)];
            let b = active_qs[rng.usize(aq)];
            if a == b || (st.q_wmask[a] & st.q_wmask[b]) == 0 {
                continue;
            }
            let (d, p, q) = st.eval_pair_best_overlap(a, b);
            if d <= 0 || (st.cost + d <= ceiling && d <= 20 && rng.f64() < (-(d as f64) / temp_c).exp()) {
                if d != 0 || is_nontrivial_clifford(st, a, b, p, q) {
                    st.apply_clifford_2q(a, b, p, q);
                }
            }
        }
        // Focused Sp(6) pass on random triples from active_qs
        for _ in 0..200 {
            let a = active_qs[rng.usize(aq)];
            let b = active_qs[rng.usize(aq)];
            let c = active_qs[rng.usize(aq)];
            if a != b && b != c && a != c {
                let (d, idx) = sp6.eval_triple_all(st, a, b, c);
                if d < 0 {
                    sp6.apply_coset(st, a, b, c, idx);
                }
            }
        }
    }
    greedy_clifford_descent(st, 20_000);
}

/// Bloated-cut targeted re-optimization: picks a high-weight qubit `q_seed` (weighted by wt^2),
/// finds the ~16-24 qubits sharing the most terms with `q_seed` AND the exact lattice sites
/// whose terms cross `q_seed`, then runs focused SA + Sp(6) + Majorana swaps exclusively on that cut!
pub fn heavy_cut_focus<const NW: usize, const TW: usize, const MW: usize>(
    st: &mut State<NW, TW, MW>,
    prob: &Problem,
    sp6: &Sp6Table,
    ceiling: i32,
    rng: &mut Rng,
) {
    let n = st.n_qubits;
    // 1. Pick a heavy qubit q_seed weighted by wt(q)^2
    let mut wts = vec![0u64; n];
    let mut sum_w2 = 0u64;
    for q in 0..n {
        let w = (st.q_cnt[q][0] + st.q_cnt[q][1] + st.q_cnt[q][2]) as u64;
        let w2 = w * w;
        wts[q] = w2;
        sum_w2 += w2;
    }
    if sum_w2 == 0 {
        return;
    }
    let mut pick = rng.next_u64() % sum_w2;
    let mut q_seed = 0usize;
    for q in 0..n {
        if pick < wts[q] {
            q_seed = q;
            break;
        }
        pick -= wts[q];
    }

    // 2. Rank other qubits by number of terms overlapping with q_seed
    let wm_s = st.q_wmask[q_seed];
    let mut ovs: Vec<(u32, usize)> = Vec::with_capacity(n);
    for b in 0..n {
        if b == q_seed {
            continue;
        }
        let mut m = wm_s & st.q_wmask[b];
        if m == 0 {
            continue;
        }
        let mut cnt = 0u32;
        while m != 0 {
            let w = m.trailing_zeros() as usize;
            m &= m - 1;
            let a_nz = st.qx[q_seed][w] | st.qz[q_seed][w];
            let b_nz = st.qx[b][w] | st.qz[b][w];
            cnt += (a_nz & b_nz).count_ones();
        }
        if cnt > 0 {
            ovs.push((cnt, b));
        }
    }
    ovs.sort_unstable_by(|a, b| b.0.cmp(&a.0));
    let k_qs = (14 + rng.usize(12)).min(ovs.len() + 1);
    let mut loc_qs = Vec::with_capacity(k_qs);
    loc_qs.push(q_seed);
    for &(_, b) in ovs.iter().take(k_qs - 1) {
        loc_qs.push(b);
    }

    // 3. Collect all modes participating in terms that cross q_seed!
    let mut mode_seen = vec![false; prob.n_modes];
    let mut loc_modes = Vec::with_capacity(64);
    let mut wm = wm_s;
    while wm != 0 {
        let w = wm.trailing_zeros() as usize;
        wm &= wm - 1;
        let mut bits = st.qx[q_seed][w] | st.qz[q_seed][w];
        while bits != 0 {
            let b = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let t = (w << 6) + b;
            if t < prob.terms.len() {
                let term = &prob.terms[t];
                for idx in 0..term.len as usize {
                    let md = (term.majs[idx] as usize) / 2;
                    if !mode_seen[md] {
                        mode_seen[md] = true;
                        loc_modes.push(md);
                    }
                }
            }
        }
    }

    // 4. Focused 2q Clifford + Sp(6) SA on loc_qs!
    let lq = loc_qs.len();
    if lq >= 3 {
        let mut temp = 1.8f64;
        for step in 0..1600 {
            if step % 320 == 0 {
                temp *= 0.65;
            }
            let a = loc_qs[rng.usize(lq)];
            let b = loc_qs[rng.usize(lq)];
            if a == b || (st.q_wmask[a] & st.q_wmask[b]) == 0 {
                continue;
            }
            let (d, p, q) = st.eval_pair_best_overlap(a, b);
            if d <= 0 || (st.cost + d <= ceiling && d <= 20 && rng.f64() < (-(d as f64) / temp).exp()) {
                if d != 0 || is_nontrivial_clifford(st, a, b, p, q) {
                    st.apply_clifford_2q(a, b, p, q);
                }
            }
        }
        // Focused Sp(6) moves on loc_qs
        for _ in 0..60 {
            let a = loc_qs[rng.usize(lq)];
            let b = loc_qs[rng.usize(lq)];
            let c = loc_qs[rng.usize(lq)];
            if a != b && b != c && a != c {
                if let Some((_d, idx)) = sp6.sample_triple_move(st, a, b, c, 1, (ceiling - st.cost).min(1), rng) {
                    sp6.apply_coset(st, a, b, c, idx);
                }
            }
        }
    }

    // 5. Focused Majorana swaps, mode swaps, and 4-Majorana reflections on the cut-boundary modes!
    let lm = loc_modes.len();
    if lm >= 2 {
        st.sync_to_maj_view(prob);
        let mut temp = 1.8f64;
        for step in 0..700 {
            if step % 140 == 0 {
                temp *= 0.65;
            }
            let inv_t = 1.0 / temp;
            let cur = st.cost;
            let mv = rng.usize(10);
            if mv < 5 {
                let u = loc_modes[rng.usize(lm)];
                let v = loc_modes[rng.usize(lm)];
                if u != v {
                    let twist = rng.usize(2) == 1;
                    let (a0, a1) = (2 * u, 2 * u + 1);
                    let (b0, b1) = if twist { (2 * v + 1, 2 * v) } else { (2 * v, 2 * v + 1) };
                    let d1 = st.apply_even_reflection(prob, &[a0, b0]);
                    let d2 = st.apply_even_reflection(prob, &[a1, b1]);
                    let d = d1 + d2;
                    let ok = cur + d <= ceiling && (d <= 0 || rng.f64() < (-(d as f64) * inv_t).exp());
                    if !ok {
                        st.apply_even_reflection(prob, &[a1, b1]);
                        st.apply_even_reflection(prob, &[a0, b0]);
                    }
                }
            } else if mv < 8 {
                let u = loc_modes[rng.usize(lm)];
                let v = loc_modes[rng.usize(lm)];
                let m1 = 2 * u + rng.usize(2);
                let m2 = 2 * v + rng.usize(2);
                if m1 != m2 {
                    let d = st.eval_even_reflection(prob, &[m1, m2]);
                    if cur + d <= ceiling && (d <= 0 || rng.f64() < (-(d as f64) * inv_t).exp()) {
                        st.apply_even_reflection(prob, &[m1, m2]);
                    }
                }
            } else {
                let u = loc_modes[rng.usize(lm)];
                let v = loc_modes[rng.usize(lm)];
                if u != v {
                    let sub = [2 * u, 2 * u + 1, 2 * v, 2 * v + 1];
                    let d = st.eval_even_reflection(prob, &sub);
                    if cur + d <= ceiling && (d <= 0 || rng.f64() < (-(d as f64) * inv_t).exp()) {
                        st.apply_even_reflection(prob, &sub);
                    }
                }
            }
        }
        st.sync_to_qubit_view();
    }

    greedy_clifford_descent(st, 20_000);
}

/// High-performance v4 worker loop with Sp(6, F2) non-tree explorer, slow annealing, Tabu, and Patch R&R!
pub fn run_worker_v3<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    sp6: &Sp6Table,
    initial_state: State<NW, TW, MW>,
    seed: u64,
    duration: Duration,
    algo: WorkerAlgo,
    ceiling_margin: i32,
    on_new_best: &dyn Fn(&State<NW, TW, MW>),
    get_global_best: &dyn Fn() -> Option<State<NW, TW, MW>>,
) -> State<NW, TW, MW> {
    let mut rng = Rng::from_seed(seed);
    let start = Instant::now();

    let mut cur = initial_state;
    hybrid_polish(&mut cur, prob, &mut rng, false);
    let mut best = cur.clone();
    on_new_best(&best);

    match algo {
        WorkerAlgo::SlowAnnealHybrid => {
            // Truly slow time-based cooling over 15-25s cycles (or full duration if shorter)!
            let cycle_secs = (duration.as_secs_f64() / 2.0).clamp(8.0, 30.0);
            let cliff_burst = if prob.n_qubits <= 128 { 12000 } else { 18000 };
            let trans_burst = if prob.n_qubits <= 128 { 800 } else { 1000 };
            let maj_burst = if prob.n_qubits <= 128 { 4000 } else { 5000 };

            let mut cycle_start = Instant::now();
            let mut t_cliff = 1.6f64;
            let mut t_trans = 2.0f64;
            let mut t_maj = 2.0f64;
            let mut step = 0usize;

            while start.elapsed() < duration {
                let phase = (cycle_start.elapsed().as_secs_f64() / cycle_secs).min(1.0);
                // Smoothly cool target uphill acceptance from 0.22 -> 0.0004 over `cycle_secs`!
                let target_acc = 0.22 * (0.0004f64 / 0.22).powf(phase);
                let ceil = best.cost + ceiling_margin;

                let (cp, ca) = adaptive_sa_clifford_burst(&mut cur, cliff_burst, t_cliff, ceil, &mut rng);
                adapt_temp(&mut t_cliff, cp, ca, target_acc);

                if step % 3 == 0 {
                    let (tp, ta) = adaptive_sa_transvection_burst(&mut cur, trans_burst, t_trans, ceil, &mut rng);
                    adapt_temp(&mut t_trans, tp, ta, target_acc * 0.7);
                }
                if step % 5 == 0 {
                    let max_d = if phase < 0.5 { 2 } else { 0 };
                    sp6_nontree_burst(&mut cur, sp6, 30, 2, max_d, ceil, &mut rng);
                }

                cur.sync_to_maj_view(prob);
                let (mp, ma) = adaptive_sa_maj_burst(&mut cur, prob, maj_burst, t_maj, ceil, &mut rng);
                adapt_temp(&mut t_maj, mp, ma, target_acc);
                cur.sync_to_qubit_view();

                if cur.cost < best.cost + 6 {
                    let mut p = cur.clone();
                    let deep = p.cost <= best.cost + 2;
                    hybrid_polish(&mut p, prob, &mut rng, deep);
                    if p.cost < best.cost {
                        hybrid_polish(&mut p, prob, &mut rng, true);
                        best = p.clone();
                        on_new_best(&best);
                    }
                }

                if phase >= 1.0 {
                    // End of slow cooling cycle: full polish + Sp(6) check, then reheat from best/global
                    let mut p = cur.clone();
                    hybrid_polish(&mut p, prob, &mut rng, true);
                    if p.cost < best.cost {
                        best = p.clone();
                        on_new_best(&best);
                    }
                    if rng.usize(2) == 0 {
                        if let Some(gb) = get_global_best() {
                            cur = gb;
                            if cur.cost < best.cost { best = cur.clone(); }
                        } else {
                            cur = best.clone();
                        }
                    } else {
                        cur = best.clone();
                    }
                    apply_kick(&mut cur, prob, step, 5 + rng.usize(10), &mut rng);
                    t_cliff = 1.8;
                    t_trans = 2.2;
                    t_maj = 2.2;
                    cycle_start = Instant::now();
                }
                step += 1;
            }
        }

        WorkerAlgo::Sp6NonTreeExplorer => {
            // Deliberately steps off ternary trees using multi-gate Sp(6, F2) cosets + Majorana 4-reflections!
            let mut round = 0usize;
            let mut stagnant = 0usize;
            while start.elapsed() < duration {
                round += 1;
                let prev_best = best.cost;
                let ceil = best.cost + ceiling_margin;

                // Take a walk of non-tree multi-gate Sp(6) moves (delta <= 1 or 2)
                let max_d = match round % 3 {
                    0 => 0,
                    1 => 1,
                    _ => 2,
                };
                sp6_nontree_burst(&mut cur, sp6, 60, 2, max_d, ceil, &mut rng);
                greedy_clifford_descent(&mut cur, 10_000);

                // Co-evolve Majorana layout & 4-Majorana reflections around the new non-tree basis!
                cur.sync_to_maj_view(prob);
                let _ = adaptive_sa_maj_burst(&mut cur, prob, 2500, 1.0, ceil, &mut rng);
                greedy_maj_polish(&mut cur, prob, false);
                cur.sync_to_qubit_view();

                greedy_clifford_descent(&mut cur, 20_000);
                if cur.cost < best.cost + 4 {
                    let mut p = cur.clone();
                    let deep = p.cost <= best.cost;
                    hybrid_polish(&mut p, prob, &mut rng, deep);
                    if p.cost < best.cost {
                        greedy_sp6_sweep(&mut p, sp6, false);
                        hybrid_polish(&mut p, prob, &mut rng, true);
                        best = p.clone();
                        cur = p;
                        on_new_best(&best);
                    }
                }

                if best.cost < prev_best {
                    stagnant = 0;
                } else {
                    stagnant += 1;
                    if stagnant >= 12 {
                        if rng.usize(2) == 0 {
                            if let Some(gb) = get_global_best() {
                                cur = gb;
                                if cur.cost < best.cost { best = cur.clone(); }
                            } else {
                                cur = best.clone();
                            }
                        } else {
                            cur = best.clone();
                        }
                        sp6_nontree_burst(&mut cur, sp6, 25, 2, 4, best.cost + ceiling_margin, &mut rng);
                        stagnant = 0;
                    }
                }
            }
        }

        WorkerAlgo::PatchRuinRecreate => {
            let mut round = 0usize;
            let mut stagnant = 0usize;
            let mut incumbent = best.clone();
            while start.elapsed() < duration {
                round += 1;
                let ceil = best.cost + ceiling_margin;
                let mut cand = incumbent.clone();

                // Ruin and recreate: alternate bloated-cut focus and spatial patch R&R!
                if round % 2 == 0 {
                    heavy_cut_focus(&mut cand, prob, sp6, ceil, &mut rng);
                    if rng.usize(2) == 0 {
                        heavy_cut_focus(&mut cand, prob, sp6, ceil, &mut rng);
                    }
                } else {
                    let n_patches = 1 + (round % 2);
                    for _ in 0..n_patches {
                        patch_ruin_recreate(&mut cand, prob, sp6, ceil, &mut rng);
                    }
                }
                hybrid_polish(&mut cand, prob, &mut rng, false);

                if cand.cost < best.cost {
                    hybrid_polish(&mut cand, prob, &mut rng, true);
                    best = cand.clone();
                    incumbent = cand;
                    on_new_best(&best);
                    stagnant = 0;
                } else {
                    stagnant += 1;
                    if cand.cost <= best.cost + (ceiling_margin / 4).max(8) {
                        incumbent = cand;
                    }
                    if stagnant >= 10 {
                        if rng.usize(2) == 0 {
                            if let Some(gb) = get_global_best() {
                                incumbent = gb;
                                if incumbent.cost < best.cost { best = incumbent.clone(); }
                            } else {
                                incumbent = best.clone();
                            }
                        } else {
                            incumbent = best.clone();
                        }
                        stagnant = 0;
                    }
                }
            }
        }

        WorkerAlgo::TabuCoEvolve => {
            let tabu_steps = if prob.n_qubits <= 128 { 1200 } else { 400 };
            let trans_steps = if prob.n_qubits <= 128 { 500 } else { 600 };
            let maj_steps = if prob.n_qubits <= 128 { 3500 } else { 4500 };
            let mut t_maj = 1.5f64;
            let mut t_trans = 1.8f64;
            let mut stagnant = 0usize;

            while start.elapsed() < duration {
                let prev_best = best.cost;
                let ceil = best.cost + ceiling_margin;

                let ten_base = (prob.n_qubits as u32 / 8).clamp(6, 28);
                let ten_span = (prob.n_qubits as u32 / 6).clamp(6, 32);
                let hit = tabu_clifford_burst(
                    &mut cur,
                    tabu_steps,
                    ten_base,
                    ten_span,
                    ceil,
                    &mut best,
                    &mut rng,
                );
                if hit {
                    let mut p = best.clone();
                    hybrid_polish(&mut p, prob, &mut rng, true);
                    if p.cost <= best.cost {
                        best = p;
                    }
                    on_new_best(&best);
                }

                let (tp, ta) = adaptive_sa_transvection_burst(&mut cur, trans_steps, t_trans, ceil, &mut rng);
                adapt_temp(&mut t_trans, tp, ta, 0.06);

                cur.sync_to_maj_view(prob);
                let (mp, ma) = adaptive_sa_maj_burst(&mut cur, prob, maj_steps, t_maj, ceil, &mut rng);
                adapt_temp(&mut t_maj, mp, ma, 0.08);
                greedy_maj_polish(&mut cur, prob, false);
                cur.sync_to_qubit_view();

                greedy_clifford_descent(&mut cur, 20_000);
                if cur.cost < best.cost {
                    let mut p = cur.clone();
                    hybrid_polish(&mut p, prob, &mut rng, true);
                    if p.cost < best.cost {
                        best = p;
                        on_new_best(&best);
                    }
                }

                if best.cost < prev_best {
                    stagnant = 0;
                } else {
                    stagnant += 1;
                    if stagnant >= 8 {
                        if rng.usize(3) == 0 {
                            if let Some(gb) = get_global_best() {
                                cur = gb;
                                if cur.cost < best.cost { best = cur.clone(); }
                            } else {
                                cur = best.clone();
                            }
                        } else {
                            cur = best.clone();
                        }
                        apply_kick(&mut cur, prob, stagnant + rng.usize(5), 5 + rng.usize(10), &mut rng);
                        stagnant = 0;
                    }
                }
            }
        }
    }

    best.sync_to_maj_view(prob);
    best
}
