use std::sync::{
    Arc, Mutex,
    atomic::{AtomicI64, Ordering},
};
use std::time::{Duration, Instant};

use crate::problem::{PauliEncoding, maj_index};
use crate::rng::Rng;
use crate::tree::UnrootedTree;

#[derive(Clone, Debug)]
pub struct CoupledProblem {
    pub l: usize,
    pub n_sites: usize,  // L*L
    pub n_qubits: usize, // 2*L*L
    pub n_maj: usize,    // 4*L*L
    /// All 2-body terms (hopping + number), each weight 1
    pub edges2: Vec<(usize, usize)>,
    /// Adjacency list of 2-body terms per Majorana
    pub adj2: Vec<Vec<usize>>,
    /// 4-body Hubbard terms: site u -> (4u, 4u+1, 4u+2, 4u+3)
    pub terms4: Vec<[usize; 4]>,
}

impl CoupledProblem {
    pub fn new(l: usize) -> Self {
        let n_sites = l * l;
        let n_qubits = 2 * n_sites;
        let n_maj = 4 * n_sites;
        let mut edges2 = Vec::with_capacity(8 * l * (l - 1) + 2 * n_sites);
        let mut adj2 = vec![Vec::new(); n_maj];
        let mut terms4 = Vec::with_capacity(n_sites);

        for r in 0..l {
            for c in 0..l {
                for &(r2, c2) in &[(r, c + 1), (r + 1, c)] {
                    if r2 < l && c2 < l {
                        for s in 0..2 {
                            let a0 = maj_index(l, r, c, s, 0);
                            let a1 = maj_index(l, r, c, s, 1);
                            let b0 = maj_index(l, r2, c2, s, 0);
                            let b1 = maj_index(l, r2, c2, s, 1);
                            edges2.push((a0, b1));
                            edges2.push((a1, b0));
                        }
                    }
                }
                let u00 = maj_index(l, r, c, 0, 0);
                let u01 = maj_index(l, r, c, 0, 1);
                let u10 = maj_index(l, r, c, 1, 0);
                let u11 = maj_index(l, r, c, 1, 1);
                edges2.push((u00, u01));
                edges2.push((u10, u11));
                terms4.push([u00, u01, u10, u11]);
            }
        }

        for &(a, b) in &edges2 {
            adj2[a].push(b);
            adj2[b].push(a);
        }

        Self {
            l,
            n_sites,
            n_qubits,
            n_maj,
            edges2,
            adj2,
            terms4,
        }
    }
}

/// Exact O(1) 4-body Pauli weight in ANY unrooted degree-4 ternary tree!
/// Theorem: let S1=d(v1,v2)+d(v3,v4), S2=d(v1,v3)+d(v2,v4), S3=d(v1,v4)+d(v2,v3).
/// Then wt(P_1 P_2 P_3 P_4) = S_min if S_min == S_max else S_min + 2.
#[inline(always)]
pub fn four_body_wt(tree: &UnrootedTree, t: [usize; 4]) -> i64 {
    let va = tree.pos[t[0]];
    let vb = tree.pos[t[1]];
    let vc = tree.pos[t[2]];
    let vd = tree.pos[t[3]];
    let s1 = tree.dist_uv(va, vb) + tree.dist_uv(vc, vd);
    let s2 = tree.dist_uv(va, vc) + tree.dist_uv(vb, vd);
    let s3 = tree.dist_uv(va, vd) + tree.dist_uv(vb, vc);
    let s_min = s1.min(s2).min(s3);
    let s_max = s1.max(s2).max(s3);
    if s_min == s_max { s_min } else { s_min + 2 }
}

pub fn coupled_cost(tree: &UnrootedTree, prob: &CoupledProblem) -> i64 {
    let mut sum = prob.edges2.len() as i64;
    for &(a, b) in &prob.edges2 {
        sum += tree.dist_uv(tree.pos[a], tree.pos[b]);
    }
    for &t in &prob.terms4 {
        sum += four_body_wt(tree, t);
    }
    sum
}

#[inline(always)]
fn delta_swap_maj_coupled(tree: &mut UnrootedTree, prob: &CoupledProblem, m1: usize, m2: usize) -> i64 {
    let u1 = tree.pos[m1];
    let u2 = tree.pos[m2];
    if u1 == u2 {
        return 0;
    }
    let n = tree.n;
    let r1 = u1 * n;
    let r2 = u2 * n;
    let mut delta = 0i64;
    for &nb in &prob.adj2[m1] {
        if nb != m2 {
            let p = tree.pos[nb];
            delta += tree.dist[r2 + p] as i64 - tree.dist[r1 + p] as i64;
        }
    }
    for &nb in &prob.adj2[m2] {
        if nb != m1 {
            let p = tree.pos[nb];
            delta += tree.dist[r1 + p] as i64 - tree.dist[r2 + p] as i64;
        }
    }
    let s1 = m1 >> 2;
    let s2 = m2 >> 2;
    let old4 = if s1 == s2 {
        four_body_wt(tree, prob.terms4[s1])
    } else {
        four_body_wt(tree, prob.terms4[s1]) + four_body_wt(tree, prob.terms4[s2])
    };
    // Temporarily swap pos to compute new 4-body weight
    tree.pos[m1] = u2;
    tree.pos[m2] = u1;
    let new4 = if s1 == s2 {
        four_body_wt(tree, prob.terms4[s1])
    } else {
        four_body_wt(tree, prob.terms4[s1]) + four_body_wt(tree, prob.terms4[s2])
    };
    tree.pos[m1] = u1;
    tree.pos[m2] = u2;
    delta + (new4 - old4)
}

#[inline(always)]
fn delta_move_maj_coupled(tree: &mut UnrootedTree, prob: &CoupledProblem, m: usize, dst: usize) -> i64 {
    let src = tree.pos[m];
    if src == dst {
        return 0;
    }
    let n = tree.n;
    let rs = src * n;
    let rd = dst * n;
    let mut delta = 0i64;
    for &nb in &prob.adj2[m] {
        let p = tree.pos[nb];
        delta += tree.dist[rd + p] as i64 - tree.dist[rs + p] as i64;
    }
    let s = m >> 2;
    let old4 = four_body_wt(tree, prob.terms4[s]);
    tree.pos[m] = dst;
    let new4 = four_body_wt(tree, prob.terms4[s]);
    tree.pos[m] = src;
    delta + (new4 - old4)
}

/// Glue two single-spin trees (each on L*L vertices) into one coupled 2*L*L-vertex tree!
pub fn glue_single_trees(l: usize, t0: &UnrootedTree, t1: &UnrootedTree) -> UnrootedTree {
    let n1 = l * l;
    assert_eq!(t0.n, n1);
    assert_eq!(t1.n, n1);
    let mut full = UnrootedTree::new_empty(2 * n1);

    // Copy edges of t0 (0..n1) and t1 (n1..2*n1)
    for u in 0..n1 {
        for i in 0..t0.deg[u] as usize {
            let v = t0.adj[u][i];
            if u < v {
                full.add_edge(u, v);
            }
        }
        for i in 0..t1.deg[u] as usize {
            let v = t1.adj[u][i];
            if u < v {
                full.add_edge(n1 + u, n1 + v);
            }
        }
    }

    // Copy Majoranas with exact coupled indexing: m1=(r*L+c)*2+k -> mf=((r*L+c)*2+s)*2+k
    for r in 0..l {
        for c in 0..l {
            for k in 0..2 {
                let m1 = (r * l + c) * 2 + k;
                let mf0 = maj_index(l, r, c, 0, k);
                let mf1 = maj_index(l, r, c, 1, k);
                full.add_maj(t0.pos[m1], mf0);
                full.add_maj(n1 + t1.pos[m1], mf1);
            }
        }
    }

    // Connect a vertex in t0 with slack >= 1 to a vertex in t1 with slack >= 1
    let r0 = (0..n1).find(|&u| full.slack(u) >= 1).unwrap();
    let r1 = (n1..2 * n1).find(|&u| full.slack(u) >= 1).unwrap();
    full.add_edge(r0, r1);
    full.recompute_dist();
    full
}

/// Build a tightly spin-coupled 2D tree where for every site u, spin-0 and spin-1 sit on adjacent/shared vertices!
pub fn init_spin_interleaved_tree(l: usize, base_single: &UnrootedTree) -> UnrootedTree {
    let n1 = l * l;
    let mut full = UnrootedTree::new_empty(2 * n1);
    // Replace each vertex u of base_single with a pair (u, n1+u) connected by an edge!
    // Wait: if base_single had deg(u) <= 4, wait: in full, if u keeps base_single's edges, u would have deg+1 <= 5!
    // Instead, split u's edges between u and n1+u: at most 2 edges on u, remaining <= 2 edges on n1+u, PLUS edge (u, n1+u)!
    // Then deg(u) <= 3, deg(n1+u) <= 3!
    for u in 0..n1 {
        full.add_edge(u, n1 + u);
    }
    let mut used_on_u = vec![0u8; n1];
    for u in 0..n1 {
        for i in 0..base_single.deg[u] as usize {
            let v = base_single.adj[u][i];
            if u < v {
                let eu = if used_on_u[u] < 2 {
                    used_on_u[u] += 1;
                    u
                } else {
                    n1 + u
                };
                let ev = if used_on_u[v] < 2 {
                    used_on_u[v] += 1;
                    v
                } else {
                    n1 + v
                };
                full.add_edge(eu, ev);
            }
        }
    }
    full.recompute_dist();

    // Assign Majoranas: each site's 4 Majoranas go to (pos, n1+pos) or nearest slack vertex!
    let mut cap: Vec<usize> = (0..2 * n1).map(|u| 4 - full.deg[u] as usize).collect();
    // Reserve 2 slack
    let mut rem = 2;
    for u in 0..2 * n1 {
        if rem > 0 && cap[u] > 0 {
            cap[u] -= 1;
            rem -= 1;
        }
    }
    let mut unassigned = Vec::new();
    for r in 0..l {
        for c in 0..l {
            for s in 0..2 {
                for k in 0..2 {
                    let m1 = (r * l + c) * 2 + k;
                    let mf = maj_index(l, r, c, s, k);
                    let pref = if s == 0 {
                        base_single.pos[m1]
                    } else {
                        n1 + base_single.pos[m1]
                    };
                    if cap[pref] > 0 {
                        cap[pref] -= 1;
                        full.add_maj(pref, mf);
                    } else {
                        unassigned.push((pref, mf));
                    }
                }
            }
        }
    }
    for (pref, mf) in unassigned {
        let mut best_u = 0;
        let mut best_d = u16::MAX;
        for u in 0..2 * n1 {
            if cap[u] > 0 {
                let d = full.dist[pref * (2 * n1) + u];
                if d < best_d {
                    best_d = d;
                    best_u = u;
                }
            }
        }
        cap[best_u] -= 1;
        full.add_maj(best_u, mf);
    }
    full
}

pub fn local_polish_coupled(tree: &mut UnrootedTree, prob: &CoupledProblem) -> i64 {
    let mut cost = coupled_cost(tree, prob);
    let n = tree.n;
    let n_maj = tree.n_maj;

    loop {
        let mut improved = false;

        // 1. Relocate Majoranas to slack vertices
        for dst in 0..n {
            if tree.slack(dst) == 0 {
                continue;
            }
            let mut best_d = 0i64;
            let mut best_m = 0usize;
            for m in 0..n_maj {
                if tree.pos[m] == dst {
                    continue;
                }
                let d = delta_move_maj_coupled(tree, prob, m, dst);
                if d < best_d {
                    best_d = d;
                    best_m = m;
                }
            }
            if best_d < 0 {
                tree.apply_move_maj(best_m, dst);
                cost += best_d;
                improved = true;
            }
        }

        // 2. All-pairs Majorana swaps
        for m1 in 0..n_maj {
            let mut best_d = 0i64;
            let mut best_m2 = 0usize;
            for m2 in (m1 + 1)..n_maj {
                let d = delta_swap_maj_coupled(tree, prob, m1, m2);
                if d < best_d {
                    best_d = d;
                    best_m2 = m2;
                }
            }
            if best_d < 0 {
                tree.apply_swap_maj(m1, best_m2);
                cost += best_d;
                improved = true;
            }
        }

        if improved {
            continue;
        }

        // 3. Mode-pair swaps ((u, s) <-> (v, s'))
        let n_modes = 2 * prob.n_sites;
        for md1 in 0..n_modes {
            let a0 = 2 * md1;
            let a1 = 2 * md1 + 1;
            for md2 in (md1 + 1)..n_modes {
                let b0 = 2 * md2;
                let b1 = 2 * md2 + 1;
                let d1 = delta_swap_maj_coupled(tree, prob, a0, b0);
                tree.apply_swap_maj(a0, b0);
                let d2 = delta_swap_maj_coupled(tree, prob, a1, b1);
                if d1 + d2 < 0 {
                    tree.apply_swap_maj(a1, b1);
                    cost += d1 + d2;
                    improved = true;
                    continue;
                }
                tree.apply_swap_maj(a0, b0);
            }
        }
        if improved {
            continue;
        }

        // 4. All NNI moves (exact recompute via trial or fast delta)
        let edges = tree.edges_list();
        let mut best_d = 0i64;
        let mut best_nni = (0, 0, 0, 0);
        let mut trial = tree.clone();
        for &(a, b) in &edges {
            if tree.deg[a] <= 1 || tree.deg[b] <= 1 {
                continue;
            }
            for ia in 0..tree.deg[a] as usize {
                let u = tree.adj[a][ia];
                if u == b {
                    continue;
                }
                for ib in 0..tree.deg[b] as usize {
                    let v = tree.adj[b][ib];
                    if v == a {
                        continue;
                    }
                    trial.apply_nni(a, b, u, v);
                    let c = coupled_cost(&trial, prob);
                    if c - cost < best_d {
                        best_d = c - cost;
                        best_nni = (a, b, u, v);
                    }
                    trial.clone_from(tree);
                }
            }
        }
        if best_d < 0 {
            tree.apply_nni(best_nni.0, best_nni.1, best_nni.2, best_nni.3);
            cost += best_d;
            continue;
        }

        break;
    }

    let exact = coupled_cost(tree, prob);
    debug_assert_eq!(cost, exact);
    exact
}

/// Parallel Tempering optimizer over FULL SPINFUL 2N-qubit coupled ternary trees!
pub fn optimize_coupled(
    prob: &CoupledProblem,
    seed_single: &UnrootedTree,
    threads: usize,
    duration_secs: u64,
    seed: u64,
) -> (i64, UnrootedTree) {
    let start = Instant::now();
    let deadline = start + Duration::from_secs(duration_secs);
    let n_rep = threads.max(2);
    let t_min = 0.25f64;
    let t_max = if prob.l <= 8 { 5.5f64 } else { 7.0f64 };
    let temps: Vec<f64> = (0..n_rep)
        .map(|i| t_min * (t_max / t_min).powf(i as f64 / (n_rep - 1) as f64))
        .collect();

    let g_best_cost = Arc::new(AtomicI64::new(i64::MAX));
    let g_best_tree: Arc<Mutex<Option<UnrootedTree>>> = Arc::new(Mutex::new(None));

    // Verify exact 4-body formula against PauliEncoding on initial glued + interleaved trees!
    {
        let glued = glue_single_trees(prob.l, seed_single, seed_single);
        glued.verify_invariants().expect("glued coupled invariants");
        let c_tree = coupled_cost(&glued, prob);
        let p = glued.to_pauli_encoding(None);
        p.verify_valid().expect("glued coupled Pauli valid");
        let c_pauli = p.full_cost(prob.l);
        assert_eq!(c_tree, c_pauli, "Coupled 4-body formula mismatch on glued!");

        let inter = init_spin_interleaved_tree(prob.l, seed_single);
        inter.verify_invariants().expect("interleaved invariants");
        let ci_tree = coupled_cost(&inter, prob);
        let pi = inter.to_pauli_encoding(None);
        pi.verify_valid().expect("interleaved Pauli valid");
        let ci_pauli = pi.full_cost(prob.l);
        assert_eq!(ci_tree, ci_pauli, "Coupled 4-body formula mismatch on interleaved!");
        println!(
            "[coupled L={}] Exact 4-body formula verified! glued_init={}, interleaved_init={}",
            prob.l, c_tree, ci_tree
        );
    }

    let mut replicas: Vec<(UnrootedTree, i64, Rng)> = Vec::with_capacity(n_rep);
    for tid in 0..n_rep {
        let mut rng = Rng::new(seed ^ ((tid as u64 + 7).wrapping_mul(0x9e3779b97f4a7c15)));
        let mut t = if tid % 2 == 0 {
            glue_single_trees(prob.l, seed_single, seed_single)
        } else {
            init_spin_interleaved_tree(prob.l, seed_single)
        };
        let c = if tid < 4 {
            local_polish_coupled(&mut t, prob)
        } else {
            coupled_cost(&t, prob)
        };
        if c < g_best_cost.load(Ordering::Relaxed) {
            g_best_cost.store(c, Ordering::Relaxed);
            *g_best_tree.lock().unwrap() = Some(t.clone());
            println!(
                "[coupled-init L={} rep={}] NEW BEST full={}",
                prob.l, tid, c
            );
        }
        replicas.push((t, c, rng));
    }

    let steps_per_round = if prob.l <= 8 { 15_000 } else { 20_000 };
    let mut master_rng = Rng::new(seed ^ 0xfeedfacecafebeef);
    let mut round = 0usize;

    while Instant::now() < deadline {
        round += 1;
        std::thread::scope(|s| {
            for (tid, (tree, cost, rng)) in replicas.iter_mut().enumerate() {
                let temp = temps[tid];
                let inv_t = 1.0 / temp;
                let g_c = Arc::clone(&g_best_cost);
                let g_t = Arc::clone(&g_best_tree);
                s.spawn(move || {
                    let n = tree.n;
                    let n_maj = tree.n_maj;
                    let n_modes = 2 * prob.n_sites;
                    let mut bc = *cost;
                    let mut bt: Option<UnrootedTree> = None;

                    for _ in 0..steps_per_round {
                        let r = rng.gen_usize(1000);
                        if r < 520 {
                            // Swap two Majoranas (can swap across spins!)
                            let m1 = rng.gen_usize(n_maj);
                            let m2 = if r < 300 {
                                rng.gen_usize(n_maj)
                            } else {
                                // Swap within same site or adjacent spin
                                (m1 & !3) | rng.gen_usize(4)
                            };
                            if m1 != m2 {
                                let d = delta_swap_maj_coupled(tree, prob, m1, m2);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    tree.apply_swap_maj(m1, m2);
                                    *cost += d;
                                }
                            }
                        } else if r < 740 {
                            // Swap two modes (pair of Majoranas)
                            let md1 = rng.gen_usize(n_modes);
                            let md2 = rng.gen_usize(n_modes);
                            if md1 != md2 {
                                let (a0, a1) = (2 * md1, 2 * md1 + 1);
                                let (b0, b1) = (2 * md2, 2 * md2 + 1);
                                let d1 = delta_swap_maj_coupled(tree, prob, a0, b0);
                                tree.apply_swap_maj(a0, b0);
                                let d2 = delta_swap_maj_coupled(tree, prob, a1, b1);
                                let d = d1 + d2;
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    tree.apply_swap_maj(a1, b1);
                                    *cost += d;
                                } else {
                                    tree.apply_swap_maj(a0, b0);
                                }
                            }
                        } else if r < 860 {
                            // Relocate Majorana to slack vertex
                            let mut dst = usize::MAX;
                            for u in 0..n {
                                if tree.slack(u) >= 1 {
                                    dst = u;
                                    if rng.gen_usize(2) == 0 {
                                        break;
                                    }
                                }
                            }
                            if dst != usize::MAX {
                                let m = rng.gen_usize(n_maj);
                                if tree.pos[m] != dst {
                                    let d = delta_move_maj_coupled(tree, prob, m, dst);
                                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                        tree.apply_move_maj(m, dst);
                                        *cost += d;
                                    }
                                }
                            }
                        } else if r < 950 {
                            // Random NNI
                            let a = rng.gen_usize(n);
                            if tree.deg[a] >= 2 {
                                let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                                if tree.deg[b] >= 2 {
                                    let mut u = a;
                                    for _ in 0..6 {
                                        let cand = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                                        if cand != b {
                                            u = cand;
                                            break;
                                        }
                                    }
                                    let mut v = b;
                                    for _ in 0..6 {
                                        let cand = tree.adj[b][rng.gen_usize(tree.deg[b] as usize)];
                                        if cand != a {
                                            v = cand;
                                            break;
                                        }
                                    }
                                    if u != a && v != b {
                                        let mut trial = tree.clone();
                                        trial.apply_nni(a, b, u, v);
                                        let nc = coupled_cost(&trial, prob);
                                        let d = nc - *cost;
                                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                            *tree = trial;
                                            *cost = nc;
                                        }
                                    }
                                }
                            }
                        } else {
                            // Random SPR (cut random edge (a, b), reconnect random x in A, y in B with slack or 1-maj shift)
                            let a = rng.gen_usize(n);
                            if tree.deg[a] >= 1 {
                                let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                                let mut side_a = Vec::new();
                                let mut side_b = Vec::new();
                                {
                                    let mut stack = vec![(a, b)];
                                    while let Some((u, p)) = stack.pop() {
                                        side_a.push(u);
                                        for i in 0..tree.deg[u] as usize {
                                            let w = tree.adj[u][i];
                                            if w != p {
                                                stack.push((w, u));
                                            }
                                        }
                                    }
                                }
                                {
                                    let mut stack = vec![(b, a)];
                                    while let Some((u, p)) = stack.pop() {
                                        side_b.push(u);
                                        for i in 0..tree.deg[u] as usize {
                                            let w = tree.adj[u][i];
                                            if w != p {
                                                stack.push((w, u));
                                            }
                                        }
                                    }
                                }
                                let x = side_a[rng.gen_usize(side_a.len())];
                                let y = side_b[rng.gen_usize(side_b.len())];
                                let ok_x = x == a || tree.slack(x) >= 1 || tree.cnt[x] > 0;
                                let ok_y = y == b || tree.slack(y) >= 1 || tree.cnt[y] > 0;
                                if ok_x && ok_y && (x != a || y != b) {
                                    let mut trial = tree.clone();
                                    trial.remove_edge(a, b);
                                    if trial.slack(x) == 0 {
                                        let m = trial.maj_at[x][rng.gen_usize(trial.cnt[x] as usize)];
                                        trial.apply_move_maj(m, a);
                                    }
                                    if trial.slack(y) == 0 {
                                        let m = trial.maj_at[y][rng.gen_usize(trial.cnt[y] as usize)];
                                        trial.apply_move_maj(m, b);
                                    }
                                    trial.add_edge(x, y);
                                    trial.recompute_dist();
                                    let nc = coupled_cost(&trial, prob);
                                    let d = nc - *cost;
                                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                        *tree = trial;
                                        *cost = nc;
                                    }
                                }
                            }
                        }

                        if *cost < bc {
                            bc = *cost;
                            bt = Some(tree.clone());
                        }
                    }

                    if (round % 5 == 0 && tid < 3) || bc < g_c.load(Ordering::Relaxed) + 4 {
                        let mut cand = bt.take().unwrap_or_else(|| tree.clone());
                        let pc = local_polish_coupled(&mut cand, prob);
                        if pc < bc {
                            bc = pc;
                            bt = Some(cand.clone());
                        }
                        if tid < 2 && pc < *cost {
                            *tree = cand;
                            *cost = pc;
                        }
                    }

                    if bc < g_c.load(Ordering::Relaxed) {
                        let mut guard = g_t.lock().unwrap();
                        if bc < g_c.load(Ordering::Relaxed) {
                            g_c.store(bc, Ordering::Relaxed);
                            let best_ref = bt.as_ref().unwrap_or(tree);
                            *guard = Some(best_ref.clone());
                            println!(
                                "[coupled-PT L={} t={:.1}s rd={} rep={} T={:.2}] NEW BEST full={}",
                                prob.l,
                                start.elapsed().as_secs_f64(),
                                round,
                                tid,
                                temp,
                                bc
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
            let c1 = replicas[i].1 as f64;
            let c2 = replicas[i + 1].1 as f64;
            let log_acc = (1.0 / temps[i] - 1.0 / temps[i + 1]) * (c1 - c2);
            if log_acc >= 0.0 || master_rng.gen_f64() < log_acc.exp() {
                let (left, right) = replicas.split_at_mut(i + 1);
                std::mem::swap(&mut left[i].0, &mut right[0].0);
                std::mem::swap(&mut left[i].1, &mut right[0].1);
            }
            i += 2;
        }
    }

    let mut best_t = g_best_tree.lock().unwrap().take().unwrap();
    let best_c = local_polish_coupled(&mut best_t, prob);
    // Double check exact Pauli cost
    let p = best_t.to_pauli_encoding(None);
    p.verify_valid().expect("final coupled valid");
    assert_eq!(best_c, p.full_cost(prob.l));
    println!("[coupled summary L={}] rounds={}, final full={}", prob.l, round, best_c);
    (best_c, best_t)
}
