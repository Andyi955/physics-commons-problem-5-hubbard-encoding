use std::sync::{
    Arc, Mutex,
    atomic::{AtomicI64, Ordering},
};
use std::time::{Duration, Instant};

use crate::problem::SingleSpinProblem;
use crate::rng::Rng;
use crate::tree::UnrootedTree;

/// Exhaustive local polish over ALL fast tree neighborhoods:
/// 1. Majorana relocations to slack vertices
/// 2. All-pairs Majorana swaps
/// 3. All-pairs Site swaps (parallel and crossed)
/// 4. All-pairs Vertex-set swaps
/// 5. All NNI moves
/// 6. All Globally Optimal SPR moves (pure and shifted)
/// 7. Fast O(n) Degree-2 vertex splice moves (works for both L=8 and L=16!)
/// 8. Local 3-cycle Majorana rotations (for lattice-adjacent triples)
pub fn local_polish(tree: &mut UnrootedTree, prob: &SingleSpinProblem, do_splice: bool) -> i64 {
    let mut cost = tree.single_spin_cost(prob);
    let n = tree.n;
    let n_maj = tree.n_maj;
    let n_sites = prob.n_sites;

    loop {
        let mut improved = false;

        // 1 & 2: Majorana relocations + swaps until convergence
        loop {
            let mut inner_imp = false;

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
                    let d = tree.delta_move_maj(prob, m, dst);
                    if d < best_d {
                        best_d = d;
                        best_m = m;
                    }
                }
                if best_d < 0 {
                    tree.apply_move_maj(best_m, dst);
                    cost += best_d;
                    inner_imp = true;
                    improved = true;
                }
            }

            for m1 in 0..n_maj {
                let mut best_d = 0i64;
                let mut best_m2 = 0usize;
                for m2 in (m1 + 1)..n_maj {
                    let d = tree.delta_swap_maj(prob, m1, m2);
                    if d < best_d {
                        best_d = d;
                        best_m2 = m2;
                    }
                }
                if best_d < 0 {
                    tree.apply_swap_maj(m1, best_m2);
                    cost += best_d;
                    inner_imp = true;
                    improved = true;
                }
            }

            if !inner_imp {
                break;
            }
        }

        // 3: All-pairs Site swaps (parallel and crossed)
        {
            let mut site_imp = false;
            for s1 in 0..n_sites {
                let a0 = 2 * s1;
                let a1 = 2 * s1 + 1;
                for s2 in (s1 + 1)..n_sites {
                    let b0 = 2 * s2;
                    let b1 = 2 * s2 + 1;
                    // Parallel
                    let d1 = tree.delta_swap_maj(prob, a0, b0);
                    tree.apply_swap_maj(a0, b0);
                    let d2 = tree.delta_swap_maj(prob, a1, b1);
                    if d1 + d2 < 0 {
                        tree.apply_swap_maj(a1, b1);
                        cost += d1 + d2;
                        site_imp = true;
                        continue;
                    }
                    tree.apply_swap_maj(a0, b0);

                    // Crossed
                    let c1 = tree.delta_swap_maj(prob, a0, b1);
                    tree.apply_swap_maj(a0, b1);
                    let c2 = tree.delta_swap_maj(prob, a1, b0);
                    if c1 + c2 < 0 {
                        tree.apply_swap_maj(a1, b0);
                        cost += c1 + c2;
                        site_imp = true;
                    } else {
                        tree.apply_swap_maj(a0, b1);
                    }
                }
            }
            if site_imp {
                continue;
            }
        }

        // 4: All-pairs Vertex-set swaps
        {
            let mut v_imp = false;
            for u in 0..n {
                for v in (u + 1)..n {
                    let d = tree.delta_swap_vertices(prob, u, v);
                    if d < 0 {
                        tree.apply_swap_vertices(u, v);
                        cost += d;
                        v_imp = true;
                    }
                }
            }
            if v_imp {
                continue;
            }
        }

        // 5: Best NNI move across all edges
        {
            let edges = tree.edges_list();
            let mut best_d = 0i64;
            let mut best_move = (0, 0, 0, 0);
            for &(a, b) in &edges {
                let da = tree.deg[a] as usize;
                let db = tree.deg[b] as usize;
                if da <= 1 || db <= 1 {
                    continue;
                }
                for ia in 0..da {
                    let u = tree.adj[a][ia];
                    if u == b {
                        continue;
                    }
                    for ib in 0..db {
                        let v = tree.adj[b][ib];
                        if v == a {
                            continue;
                        }
                        let d = tree.delta_nni(prob, a, b, u, v);
                        if d < best_d {
                            best_d = d;
                            best_move = (a, b, u, v);
                        }
                    }
                }
            }
            if best_d < 0 {
                tree.apply_nni(best_move.0, best_move.1, best_move.2, best_move.3);
                cost += best_d;
                continue;
            }
        }

        // 6: Globally optimal SPR across all edges
        {
            let edges = tree.edges_list();
            let mut best_d = 0i64;
            let mut best_spr = (0usize, 0usize, 0usize, None, 0usize, None);
            for &(a, b) in &edges {
                let (d, x, sa, y, sb) = tree.best_spr_for_edge(prob, a, b);
                if d < best_d {
                    best_d = d;
                    best_spr = (a, b, x, sa, y, sb);
                }
            }
            if best_d < 0 {
                tree.apply_spr(
                    best_spr.0, best_spr.1, best_spr.2, best_spr.3, best_spr.4, best_spr.5,
                );
                cost += best_d;
                continue;
            }
        }

        // 7: Fast O(n) Degree-2 vertex splice across ALL degree-2 vertices and ALL edges!
        if do_splice {
            let mut best_d = 0i64;
            let mut best_vxy = (0usize, 0usize, 0usize);
            for v in 0..n {
                if tree.deg[v] != 2 {
                    continue;
                }
                let (d, x, y) = tree.best_splice_for_deg2(prob, v);
                if d < best_d {
                    best_d = d;
                    best_vxy = (v, x, y);
                }
            }
            if best_d < 0 {
                tree.apply_splice_deg2(best_vxy.0, best_vxy.1, best_vxy.2);
                cost += best_d;
                continue;
            }
        }

        // 7b: Exhaustive Non-Local Subtree Swaps across pairs of disjoint subtrees (for L<=8 full scan, for L=16 stride/high-cut edges)
        {
            let edges = tree.edges_list();
            let ne = edges.len();
            let mut best_d = 0i64;
            let mut best_sw = (0usize, 0usize, 0usize, 0usize);
            // Directed edges (a, b): subtree S behind b away from a
            let stride = if n <= 64 { 1 } else { 3 };
            let mut i = 0;
            while i < ne {
                let (u1, v1) = edges[i];
                let mut j = i + 1;
                while j < ne {
                    let (u2, v2) = edges[j];
                    // Check the unique orientation where S1 behind b1 and S2 behind b2 are disjoint and a1 != a2!
                    let (a1, b1) = if tree.dist[u1 * n + u2] < tree.dist[v1 * n + u2] {
                        (u1, v1)
                    } else {
                        (v1, u1)
                    };
                    let (a2, b2) = if tree.dist[u2 * n + a1] < tree.dist[v2 * n + a1] {
                        (u2, v2)
                    } else {
                        (v2, u2)
                    };
                    if a1 != a2
                        && tree.dist[a1 * n + a2] < tree.dist[b1 * n + a2]
                        && tree.dist[a2 * n + a1] < tree.dist[b2 * n + a1]
                    {
                        let d = tree.delta_subtree_swap(prob, a1, b1, a2, b2);
                        if d < best_d {
                            best_d = d;
                            best_sw = (a1, b1, a2, b2);
                        }
                    }
                    j += stride;
                }
                i += stride;
            }
            if best_d < 0 {
                tree.apply_subtree_swap(best_sw.0, best_sw.1, best_sw.2, best_sw.3);
                cost += best_d;
                continue;
            }
        }

        // 8: Local 3-cycle Majorana rotation on interacting triples (m1, nb1, nb2)
        {
            let mut cyc_imp = false;
            for m1 in 0..n_maj {
                let adj1 = &prob.adj[m1];
                for i in 0..adj1.len() {
                    let m2 = adj1[i].0;
                    if tree.pos[m2] == tree.pos[m1] {
                        continue;
                    }
                    for j in (i + 1)..adj1.len() {
                        let m3 = adj1[j].0;
                        if tree.pos[m3] == tree.pos[m1] || tree.pos[m3] == tree.pos[m2] {
                            continue;
                        }
                        // Try cycle m1->pos[m2], m2->pos[m3], m3->pos[m1] (= swap(m1,m2) then swap(m1,m3))
                        let d1 = tree.delta_swap_maj(prob, m1, m2);
                        tree.apply_swap_maj(m1, m2);
                        let d2 = tree.delta_swap_maj(prob, m1, m3);
                        if d1 + d2 < 0 {
                            tree.apply_swap_maj(m1, m3);
                            cost += d1 + d2;
                            cyc_imp = true;
                            break;
                        }
                        tree.apply_swap_maj(m1, m2); // undo

                        // Reverse cycle: swap(m1,m3) then swap(m1,m2)
                        let e1 = tree.delta_swap_maj(prob, m1, m3);
                        tree.apply_swap_maj(m1, m3);
                        let e2 = tree.delta_swap_maj(prob, m1, m2);
                        if e1 + e2 < 0 {
                            tree.apply_swap_maj(m1, m2);
                            cost += e1 + e2;
                            cyc_imp = true;
                            break;
                        }
                        tree.apply_swap_maj(m1, m3); // undo
                    }
                    if cyc_imp {
                        break;
                    }
                }
                if cyc_imp {
                    break;
                }
            }
            if cyc_imp {
                continue;
            }
        }

        if !improved {
            break;
        }
    }

    let exact = tree.single_spin_cost(prob);
    debug_assert_eq!(cost, exact, "Incremental cost mismatch! inc={} exact={}", cost, exact);
    exact
}

/// One constant-temperature MCMC sweep for Parallel Tempering with FULL move set:
/// Majorana swaps, Site swaps, Majorana relocations, Vertex swaps, 2x2 Patch swaps,
/// NNI moves, Metropolis Uphill SPR moves, and Deg-2 Splice moves!
fn pt_mcmc_sweep(
    tree: &mut UnrootedTree,
    cost: &mut i64,
    prob: &SingleSpinProblem,
    steps: usize,
    temp: f64,
    rng: &mut Rng,
) -> (i64, Option<UnrootedTree>) {
    let n = tree.n;
    let n_maj = tree.n_maj;
    let n_sites = prob.n_sites;
    let l = prob.l;
    let inv_t = 1.0 / temp;

    let mut best_c = *cost;
    let mut best_t: Option<UnrootedTree> = None;

    for _ in 0..steps {
        let r = rng.gen_usize(1000);
        if r < 420 {
            // Majorana swap (half random, half lattice-neighbor-guided!)
            let m1 = rng.gen_usize(n_maj);
            let m2 = if r < 210 {
                rng.gen_usize(n_maj)
            } else {
                // Pick a Majorana at distance <= 2 on the 2D grid from m1's site
                let s1 = m1 >> 1;
                let r1 = (s1 / l) as isize;
                let c1 = (s1 % l) as isize;
                let dr = (rng.gen_usize(5) as isize) - 2;
                let dc = (rng.gen_usize(5) as isize) - 2;
                let r2 = (r1 + dr).clamp(0, l as isize - 1) as usize;
                let c2 = (c1 + dc).clamp(0, l as isize - 1) as usize;
                ((r2 * l + c2) << 1) | rng.gen_usize(2)
            };
            if m1 != m2 {
                let d = tree.delta_swap_maj(prob, m1, m2);
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_maj(m1, m2);
                    *cost += d;
                }
            }
        } else if r < 620 {
            // Site swap (parallel or crossed)
            let s1 = rng.gen_usize(n_sites);
            let s2 = rng.gen_usize(n_sites);
            if s1 != s2 {
                let crossed = (r & 1) == 1;
                let (a0, a1) = (2 * s1, 2 * s1 + 1);
                let (b0, b1) = if crossed {
                    (2 * s2 + 1, 2 * s2)
                } else {
                    (2 * s2, 2 * s2 + 1)
                };
                let d1 = tree.delta_swap_maj(prob, a0, b0);
                tree.apply_swap_maj(a0, b0);
                let d2 = tree.delta_swap_maj(prob, a1, b1);
                let d = d1 + d2;
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_maj(a1, b1);
                    *cost += d;
                } else {
                    tree.apply_swap_maj(a0, b0);
                }
            }
        } else if r < 720 {
            // Move Majorana to a slack vertex
            let mut dst = usize::MAX;
            for _ in 0..8 {
                let cand = rng.gen_usize(n);
                if tree.slack(cand) >= 1 {
                    dst = cand;
                    break;
                }
            }
            if dst == usize::MAX {
                for u in 0..n {
                    if tree.slack(u) >= 1 {
                        dst = u;
                        break;
                    }
                }
            }
            if dst != usize::MAX {
                let m = rng.gen_usize(n_maj);
                if tree.pos[m] != dst {
                    let d = tree.delta_move_maj(prob, m, dst);
                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                        tree.apply_move_maj(m, dst);
                        *cost += d;
                    }
                }
            }
        } else if r < 800 {
            // Swap vertex sets
            let u = rng.gen_usize(n);
            let v = rng.gen_usize(n);
            if u != v && tree.deg[u] + tree.cnt[v] <= 4 && tree.deg[v] + tree.cnt[u] <= 4 {
                let d = tree.delta_swap_vertices(prob, u, v);
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_vertices(u, v);
                    *cost += d;
                }
            }
        } else if r < 835 {
            // 2x2 Spatial Patch Swap (swaps two disjoint 2x2 blocks of 4 sites = 8 Majoranas!)
            let r1 = rng.gen_usize(l - 1);
            let c1 = rng.gen_usize(l - 1);
            let r2 = rng.gen_usize(l - 1);
            let c2 = rng.gen_usize(l - 1);
            if r1.abs_diff(r2) >= 2 || c1.abs_diff(c2) >= 2 {
                let mut pairs = [(0usize, 0usize); 8];
                let mut idx = 0;
                for dr in 0..2 {
                    for dc in 0..2 {
                        let s1 = (r1 + dr) * l + (c1 + dc);
                        let s2 = (r2 + dr) * l + (c2 + dc);
                        pairs[idx] = (2 * s1, 2 * s2);
                        pairs[idx + 1] = (2 * s1 + 1, 2 * s2 + 1);
                        idx += 2;
                    }
                }
                let mut d = 0i64;
                for &(m1, m2) in &pairs {
                    d += tree.delta_swap_maj(prob, m1, m2);
                    tree.apply_swap_maj(m1, m2);
                }
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    *cost += d;
                } else {
                    for &(m1, m2) in pairs.iter().rev() {
                        tree.apply_swap_maj(m1, m2);
                    }
                }
            }
        } else if r < 890 {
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
                        let d = tree.delta_nni(prob, a, b, u, v);
                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                            tree.apply_nni(a, b, u, v);
                            *cost += d;
                        }
                    }
                }
            }
        } else if r < 935 {
            // Random NON-LOCAL SUBTREE SWAP across two arbitrary disjoint subtrees!
            let u1 = rng.gen_usize(n);
            let u2 = rng.gen_usize(n);
            if u1 != u2 && tree.deg[u1] >= 1 && tree.deg[u2] >= 1 {
                let v1 = tree.adj[u1][rng.gen_usize(tree.deg[u1] as usize)];
                let v2 = tree.adj[u2][rng.gen_usize(tree.deg[u2] as usize)];
                let (a1, b1) = if tree.dist[u1 * n + u2] < tree.dist[v1 * n + u2] {
                    (u1, v1)
                } else {
                    (v1, u1)
                };
                let (a2, b2) = if tree.dist[u2 * n + a1] < tree.dist[v2 * n + a1] {
                    (u2, v2)
                } else {
                    (v2, u2)
                };
                if a1 != a2
                    && tree.dist[a1 * n + a2] < tree.dist[b1 * n + a2]
                    && tree.dist[a2 * n + a1] < tree.dist[b2 * n + a1]
                {
                    let d = tree.delta_subtree_swap(prob, a1, b1, a2, b2);
                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                        tree.apply_subtree_swap(a1, b1, a2, b2);
                        *cost += d;
                    }
                }
            }
        } else if r < 980 {
            // Metropolis Uphill/Downhill Global SPR!
            let a = rng.gen_usize(n);
            if tree.deg[a] >= 1 {
                let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                if let Some((d, x, sa, y, sb)) = tree.best_nontrivial_spr_for_edge(prob, a, b) {
                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                        tree.apply_spr(a, b, x, sa, y, sb);
                        *cost += d;
                    }
                }
            }
        } else {
            // Fast Deg-2 Vertex Splice (best splice for a random deg-2 vertex)
            let v = rng.gen_usize(n);
            if tree.deg[v] == 2 {
                let (d, x, y) = tree.best_splice_for_deg2(prob, v);
                if d < 0 {
                    tree.apply_splice_deg2(v, x, y);
                    *cost += d;
                }
            }
        }

        if *cost < best_c {
            best_c = *cost;
            best_t = Some(tree.clone());
        }
    }

    (best_c, best_t)
}

/// Focused Subtree ALNS (Adaptive Large Neighborhood Search):
/// Selects a connected subtree S of size `min_sz..=max_sz` (e.g. one of the ~50-70 node off-spine quadrants
/// of L=16!) and runs `steps` concentrated MCMC moves (Majorana swaps, site swaps, vertex swaps, NNI,
/// Non-Local Subtree Swaps, and Global SPR) EXCLUSIVELY on vertices and Majoranas inside S,
/// while preserving 100% exact global boundary couplings to the rest of the tree!
fn subtree_focused_mcmc(
    tree: &mut UnrootedTree,
    cost: &mut i64,
    prob: &SingleSpinProblem,
    steps: usize,
    temp: f64,
    rng: &mut Rng,
) -> (i64, Option<UnrootedTree>) {
    let n = tree.n;
    let inv_t = 1.0 / temp;
    let min_sz = (n / 12).max(8);
    let max_sz = (n / 2).min(85);

    // Find a random edge whose smaller side S has size in [min_sz, max_sz]
    let edges = tree.edges_list();
    let mut in_s = vec![false; n];
    let mut verts_s: Vec<usize> = Vec::new();
    let mut found = false;

    for _ in 0..24 {
        let (a, b) = edges[rng.gen_usize(edges.len())];
        let mut side_a = Vec::new();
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
        let chosen = if side_a.len() >= min_sz && side_a.len() <= max_sz {
            Some(side_a)
        } else if (n - side_a.len()) >= min_sz && (n - side_a.len()) <= max_sz {
            let mut side_b = Vec::new();
            let mut stack2 = vec![(b, a)];
            while let Some((u, p)) = stack2.pop() {
                side_b.push(u);
                for i in 0..tree.deg[u] as usize {
                    let w = tree.adj[u][i];
                    if w != p {
                        stack2.push((w, u));
                    }
                }
            }
            Some(side_b)
        } else {
            None
        };
        if let Some(vs) = chosen {
            verts_s = vs;
            for &u in &verts_s {
                in_s[u] = true;
            }
            found = true;
            break;
        }
    }
    if !found || verts_s.len() < 4 {
        return pt_mcmc_sweep(tree, cost, prob, steps, temp, rng);
    }

    let mut majs_s: Vec<usize> = Vec::with_capacity(verts_s.len() * 3);
    for &u in &verts_s {
        for i in 0..tree.cnt[u] as usize {
            majs_s.push(tree.maj_at[u][i]);
        }
    }
    if majs_s.len() < 4 {
        return (*cost, None);
    }

    let mut best_c = *cost;
    let mut best_t: Option<UnrootedTree> = None;

    for _ in 0..steps {
        let r = rng.gen_usize(1000);
        if r < 520 {
            // Swap two Majoranas inside S
            let m1 = majs_s[rng.gen_usize(majs_s.len())];
            let m2 = majs_s[rng.gen_usize(majs_s.len())];
            if m1 != m2 {
                let d = tree.delta_swap_maj(prob, m1, m2);
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_maj(m1, m2);
                    *cost += d;
                }
            }
        } else if r < 680 {
            // Site swap for a site whose Majoranas are in S
            let m1 = majs_s[rng.gen_usize(majs_s.len())];
            let m2 = majs_s[rng.gen_usize(majs_s.len())];
            let s1 = m1 >> 1;
            let s2 = m2 >> 1;
            if s1 != s2 && in_s[tree.pos[2 * s1]] && in_s[tree.pos[2 * s1 + 1]] && in_s[tree.pos[2 * s2]] && in_s[tree.pos[2 * s2 + 1]] {
                let (a0, a1) = (2 * s1, 2 * s1 + 1);
                let (b0, b1) = (2 * s2, 2 * s2 + 1);
                let d1 = tree.delta_swap_maj(prob, a0, b0);
                tree.apply_swap_maj(a0, b0);
                let d2 = tree.delta_swap_maj(prob, a1, b1);
                let d = d1 + d2;
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_maj(a1, b1);
                    *cost += d;
                } else {
                    tree.apply_swap_maj(a0, b0);
                }
            }
        } else if r < 780 {
            // Vertex-set swap inside S
            let u = verts_s[rng.gen_usize(verts_s.len())];
            let v = verts_s[rng.gen_usize(verts_s.len())];
            if u != v && tree.deg[u] + tree.cnt[v] <= 4 && tree.deg[v] + tree.cnt[u] <= 4 {
                let d = tree.delta_swap_vertices(prob, u, v);
                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                    tree.apply_swap_vertices(u, v);
                    *cost += d;
                }
            }
        } else if r < 890 {
            // NNI on an edge with at least one endpoint in S
            let a = verts_s[rng.gen_usize(verts_s.len())];
            if tree.deg[a] >= 2 {
                let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                if in_s[b] && tree.deg[b] >= 2 {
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
                        let d = tree.delta_nni(prob, a, b, u, v);
                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                            tree.apply_nni(a, b, u, v);
                            *cost += d;
                        }
                    }
                }
            }
        } else if r < 950 {
            // Non-local subtree swap between two vertices inside S
            let u1 = verts_s[rng.gen_usize(verts_s.len())];
            let u2 = verts_s[rng.gen_usize(verts_s.len())];
            if u1 != u2 && tree.deg[u1] >= 1 && tree.deg[u2] >= 1 {
                let v1 = tree.adj[u1][rng.gen_usize(tree.deg[u1] as usize)];
                let v2 = tree.adj[u2][rng.gen_usize(tree.deg[u2] as usize)];
                if in_s[v1] && in_s[v2] {
                    let (a1, b1) = if tree.dist[u1 * n + u2] < tree.dist[v1 * n + u2] {
                        (u1, v1)
                    } else {
                        (v1, u1)
                    };
                    let (a2, b2) = if tree.dist[u2 * n + a1] < tree.dist[v2 * n + a1] {
                        (u2, v2)
                    } else {
                        (v2, u2)
                    };
                    if a1 != a2
                        && tree.dist[a1 * n + a2] < tree.dist[b1 * n + a2]
                        && tree.dist[a2 * n + a1] < tree.dist[b2 * n + a1]
                    {
                        let d = tree.delta_subtree_swap(prob, a1, b1, a2, b2);
                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                            tree.apply_subtree_swap(a1, b1, a2, b2);
                            *cost += d;
                        }
                    }
                }
            }
        } else {
            // Global SPR on an edge touching S!
            let a = verts_s[rng.gen_usize(verts_s.len())];
            if tree.deg[a] >= 1 {
                let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                if let Some((d, x, sa, y, sb)) = tree.best_nontrivial_spr_for_edge(prob, a, b) {
                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                        tree.apply_spr(a, b, x, sa, y, sb);
                        *cost += d;
                        // Refresh majs_s if a Majorana shifted out
                        if sa.is_some() || sb.is_some() {
                            majs_s.clear();
                            for &u in &verts_s {
                                for i in 0..tree.cnt[u] as usize {
                                    majs_s.push(tree.maj_at[u][i]);
                                }
                            }
                            if majs_s.len() < 4 {
                                break;
                            }
                        }
                    }
                }
            }
        }

        if *cost < best_c {
            best_c = *cost;
            best_t = Some(tree.clone());
        }
    }

    (best_c, best_t)
}

pub fn make_diverse_init(l: usize, idx: usize, rng: &mut Rng) -> UnrootedTree {
    match idx % 9 {
        0 => UnrootedTree::init_hierarchical_2d(l, rng),
        1 => UnrootedTree::init_balanced_spatial(l, 2, true, rng),
        2 => UnrootedTree::init_balanced_spatial(l, 3, true, rng),
        3 => UnrootedTree::init_balanced_spatial(l, 2, false, rng),
        4 => UnrootedTree::init_balanced_spatial(l, 3, false, rng),
        5 => UnrootedTree::init_grid_spanning_tree(l, rng),
        6 => UnrootedTree::init_perimeter_spine(l, l * 2, rng),
        7 => UnrootedTree::init_perimeter_spine(l, (l * 3).min(l * l - 2), rng),
        _ => UnrootedTree::init_snake_path(l),
    }
}

/// True Parallel Tempering (Replica Exchange) + Exhaustive Local Polish across `threads` replicas!
/// Optionally accepts a warm-start tree `warm_start` (loaded from `.tre`) and builds 4x4-tiled
/// + perimeter-spine + 2D-hierarchical diverse replicas!
pub fn optimize_single_spin(
    prob: &SingleSpinProblem,
    threads: usize,
    duration_secs: u64,
    seed: u64,
) -> (i64, UnrootedTree) {
    optimize_single_spin_warm(prob, threads, duration_secs, seed, Vec::new())
}

pub fn optimize_single_spin_warm(
    prob: &SingleSpinProblem,
    threads: usize,
    duration_secs: u64,
    seed: u64,
    warm_starts: Vec<UnrootedTree>,
) -> (i64, UnrootedTree) {
    let start = Instant::now();
    let deadline = start + Duration::from_secs(duration_secs);
    let n_rep = threads.max(2);

    // Pre-solve a quick 4x4 optimal patch tree (0.15s) for tiled 4x4 hierarchical initialization!
    let patch4: Option<UnrootedTree> = if prob.l >= 8 && prob.l % 4 == 0 {
        let p4_prob = SingleSpinProblem::new(4);
        let mut p4_rng = Rng::new(seed ^ 0x44444444);
        let mut best_p4 = UnrootedTree::init_hierarchical_2d(4, &mut p4_rng);
        let mut best_p4_c = local_polish(&mut best_p4, &p4_prob, true);
        for k in 0..8 {
            let mut cand = make_diverse_init(4, k, &mut p4_rng);
            let c = local_polish(&mut cand, &p4_prob, true);
            if c < best_p4_c {
                best_p4_c = c;
                best_p4 = cand;
            }
        }
        println!("[4x4 patch builder] best 4x4 patch single-spin = {}", best_p4_c);
        Some(best_p4)
    } else {
        None
    };

    // Geometric temperature ladder tuned to single-spin cost scale & heat capacity:
    // For L=16 (N=256), tighter T_max keeps replica swap rate ~25-35%!
    let t_min = 0.14f64;
    let t_max = if prob.l <= 8 { 3.2f64 } else { 1.30f64 };
    let temps: Vec<f64> = (0..n_rep)
        .map(|i| t_min * (t_max / t_min).powf(i as f64 / (n_rep - 1) as f64))
        .collect();

    let global_best_cost = Arc::new(AtomicI64::new(i64::MAX));
    let global_best_tree: Arc<Mutex<Option<UnrootedTree>>> = Arc::new(Mutex::new(None));

    // Initialize replicas in parallel with warm_start + tiled-4x4 + perimeter-spine + diverse initializers
    let mut replicas: Vec<(UnrootedTree, i64, Rng)> = Vec::with_capacity(n_rep);
    {
        let mut init_results: Vec<Option<(UnrootedTree, i64, Rng)>> = (0..n_rep).map(|_| None).collect();
        std::thread::scope(|s| {
            for (tid, slot) in init_results.iter_mut().enumerate() {
                let g_cost = Arc::clone(&global_best_cost);
                let g_tree = Arc::clone(&global_best_tree);
                let warm_ref = &warm_starts;
                let patch4_ref = &patch4;
                s.spawn(move || {
                    let mut rng = Rng::new(seed ^ ((tid as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15)));
                    let mut t = if !warm_ref.is_empty() && tid < (warm_ref.len() * 2).min(n_rep - 4) {
                        warm_ref[tid % warm_ref.len()].clone()
                    } else if patch4_ref.is_some() && (tid % 4 == 0 || tid % 4 == 1) {
                        let raw = UnrootedTree::init_tiled_4x4(prob.l, patch4_ref.as_ref().unwrap(), &mut rng);
                        if tid == 0 {
                            println!(
                                "[tiled-4x4 L={}] raw single={} (2x={})",
                                prob.l,
                                raw.single_spin_cost(prob),
                                2 * raw.single_spin_cost(prob)
                            );
                        }
                        raw
                    } else {
                        make_diverse_init(prob.l, tid, &mut rng)
                    };
                    let c = local_polish(&mut t, prob, true);
                    if c < g_cost.load(Ordering::Relaxed) {
                        let mut guard = g_tree.lock().unwrap();
                        if c < g_cost.load(Ordering::Relaxed) {
                            g_cost.store(c, Ordering::Relaxed);
                            *guard = Some(t.clone());
                            println!(
                                "[PT-init L={} t={:.1}s rep={}] NEW BEST single={} (2x={})",
                                prob.l,
                                start.elapsed().as_secs_f64(),
                                tid,
                                c,
                                2 * c
                            );
                        }
                    }
                    *slot = Some((t, c, rng));
                });
            }
        });
        for item in init_results {
            replicas.push(item.unwrap());
        }
    }

    let steps_per_round = if prob.l <= 8 { 12_000 } else { 18_000 };
    let mut master_rng = Rng::new(seed ^ 0x123456789abcdef0);
    let mut round = 0usize;
    let mut swaps_accepted = 0usize;
    let mut swaps_tried = 0usize;

    while Instant::now() < deadline {
        round += 1;
        let do_polish_cold = (round % 4) == 0;

        // Parallel MCMC round across all replicas
        std::thread::scope(|s| {
            for (tid, (tree, cost, rng)) in replicas.iter_mut().enumerate() {
                let temp = temps[tid];
                let g_cost = Arc::clone(&global_best_cost);
                let g_tree = Arc::clone(&global_best_tree);
                s.spawn(move || {
                    let (mut bc, mut bt) = if prob.l >= 16 && (round + tid) % 3 == 0 {
                        subtree_focused_mcmc(tree, cost, prob, steps_per_round, temp, rng)
                    } else {
                        pt_mcmc_sweep(tree, cost, prob, steps_per_round, temp, rng)
                    };
                    // Periodically run exhaustive local polish on the 4 coldest replicas (or whenever a new local best appears!)
                    if (do_polish_cold && tid < 4) || bc < g_cost.load(Ordering::Relaxed) + 4 {
                        let mut cand = bt.take().unwrap_or_else(|| tree.clone());
                        let pc = local_polish(&mut cand, prob, true);
                        if pc < bc {
                            bc = pc;
                            bt = Some(cand.clone());
                        }
                        // For coldest 2 replicas, also adopt polished state occasionally
                        if tid < 2 && pc < *cost {
                            *tree = cand;
                            *cost = pc;
                        }
                    }
                    if bc < g_cost.load(Ordering::Relaxed) {
                        let mut guard = g_tree.lock().unwrap();
                        if bc < g_cost.load(Ordering::Relaxed) {
                            g_cost.store(bc, Ordering::Relaxed);
                            let best_ref = bt.as_ref().unwrap_or(tree);
                            *guard = Some(best_ref.clone());
                            println!(
                                "[PT L={} t={:.1}s rd={} rep={} T={:.2}] NEW BEST single={} (2x={})",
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

        // Replica Exchange (even-odd alternating pairs)
        let offset = round & 1;
        let mut i = offset;
        while i + 1 < n_rep {
            swaps_tried += 1;
            let c1 = replicas[i].1 as f64;
            let c2 = replicas[i + 1].1 as f64;
            let beta1 = 1.0 / temps[i];
            let beta2 = 1.0 / temps[i + 1];
            let log_acc = (beta1 - beta2) * (c1 - c2);
            if log_acc >= 0.0 || master_rng.gen_f64() < log_acc.exp() {
                // Swap trees and costs between replica i and i+1 (keep their RNGs and temperatures)
                let (left, right) = replicas.split_at_mut(i + 1);
                std::mem::swap(&mut left[i].0, &mut right[0].0);
                std::mem::swap(&mut left[i].1, &mut right[0].1);
                swaps_accepted += 1;
            }
            i += 2;
        }

        // Every 40 rounds, re-inject a fresh diverse initializer into the hottest replica to guarantee global diversity
        if round % 40 == 0 {
            let hot = n_rep - 1;
            let fresh = make_diverse_init(prob.l, round + hot, &mut replicas[hot].2);
            let fc = fresh.single_spin_cost(prob);
            replicas[hot].0 = fresh;
            replicas[hot].1 = fc;
        }
    }

    // Final deep polish of all replicas + global best!
    let mut best_c = global_best_cost.load(Ordering::Relaxed);
    let mut best_t = global_best_tree.lock().unwrap().take().unwrap();
    let final_pc = local_polish(&mut best_t, prob, true);
    if final_pc < best_c {
        best_c = final_pc;
    }
    println!(
        "[PT summary L={}] rounds={}, replica_swap_rate={:.1}%, final single={} (2x={})",
        prob.l,
        round,
        100.0 * swaps_accepted as f64 / swaps_tried.max(1) as f64,
        best_c,
        2 * best_c
    );
    best_t.print_diagnostics(prob, &format!("L={}", prob.l));
    (best_c, best_t)
}

/// Compute exact (cut_weight, smaller_subtree_size, surplus, a, b) for every edge of `tree`.
/// Surplus = cut - 2 * ceil(2 * sqrt(min_sz)) (approximate grid edge-isoperimetric surplus).
pub fn edge_cut_audit(tree: &UnrootedTree, prob: &SingleSpinProblem) -> Vec<(i64, usize, i64, usize, usize)> {
    let n = tree.n;
    let mut parent = vec![usize::MAX; n];
    let mut depth = vec![0u16; n];
    let mut order = Vec::with_capacity(n);
    let mut stack = vec![(0usize, usize::MAX)];
    while let Some((u, p)) = stack.pop() {
        parent[u] = p;
        if p != usize::MAX {
            depth[u] = depth[p] + 1;
        }
        order.push(u);
        for i in 0..tree.deg[u] as usize {
            let v = tree.adj[u][i];
            if v != p {
                stack.push((v, u));
            }
        }
    }
    let mut sub_sz = vec![1usize; n];
    let mut diff = vec![0i64; n];
    for &(m1, m2, w) in &prob.edges {
        let u1 = tree.pos[m1];
        let u2 = tree.pos[m2];
        if u1 == u2 {
            continue;
        }
        let wi = w as i64;
        diff[u1] += wi;
        diff[u2] += wi;
        let mut a = u1;
        let mut b = u2;
        while depth[a] > depth[b] {
            a = parent[a];
        }
        while depth[b] > depth[a] {
            b = parent[b];
        }
        while a != b {
            a = parent[a];
            b = parent[b];
        }
        diff[a] -= 2 * wi;
    }
    for &u in order.iter().rev() {
        let p = parent[u];
        if p != usize::MAX {
            sub_sz[p] += sub_sz[u];
            diff[p] += diff[u];
        }
    }
    let mut res = Vec::with_capacity(n - 1);
    for &u in &order[1..] {
        let p = parent[u];
        let sz = sub_sz[u].min(n - sub_sz[u]);
        let cut = diff[u];
        let iso = (2.0 * (2.0 * (sz as f64).sqrt()).ceil()) as i64;
        let surplus = cut - iso;
        res.push((cut, sz, surplus, u, p));
    }
    res.sort_by(|a, b| b.2.cmp(&a.2).then(b.0.cmp(&a.0)));
    res
}

/// Apply one of 4 high-barrier Ruin operators to `tree`:
/// 0: Cut-bottleneck neighborhood ruin (targets top-15 highest-surplus edges!)
/// 1: Spatial k x k box ruin on the L x L grid
/// 2: Global multi-SPR + Non-Local Subtree Swap + NNI ruin
/// 3: Spine / Deg-2 splice + random Majorana-cluster ruin
fn ruin_tree(
    tree: &mut UnrootedTree,
    prob: &SingleSpinProblem,
    mode: usize,
    intensity: usize,
    rng: &mut Rng,
) {
    let n = tree.n;
    let l = prob.l;
    let mut topo_changed = false;

    match mode % 4 {
        0 => {
            // Cut-bottleneck neighborhood ruin!
            let audit = edge_cut_audit(tree, prob);
            let top_k = audit.len().min(16);
            let (_, _, _, ea, eb) = audit[rng.gen_usize(top_k)];
            let radius = if l <= 8 { 2u16 } else { 2 + (intensity % 2) as u16 };
            let mut region_v = Vec::new();
            let mut region_m = Vec::new();
            for u in 0..n {
                if tree.dist[ea * n + u] <= radius || tree.dist[eb * n + u] <= radius {
                    region_v.push(u);
                    for i in 0..tree.cnt[u] as usize {
                        region_m.push(tree.maj_at[u][i]);
                    }
                }
            }
            // Shuffle a subset of Majoranas inside this bottleneck neighborhood
            if region_m.len() >= 4 {
                let n_swaps = (region_m.len() / 2).max(2) + intensity;
                for _ in 0..n_swaps {
                    let m1 = region_m[rng.gen_usize(region_m.len())];
                    let m2 = region_m[rng.gen_usize(region_m.len())];
                    if m1 != m2 {
                        tree.apply_swap_maj(m1, m2);
                    }
                }
            }
            // Apply 2..6 random NNIs/SPRs touching `region_v`
            if !region_v.is_empty() {
                for _ in 0..(2 + intensity % 5) {
                    let a = region_v[rng.gen_usize(region_v.len())];
                    if tree.deg[a] >= 2 {
                        let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                        if tree.deg[b] >= 2 {
                            let mut u = a;
                            for _ in 0..6 {
                                let c = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                                if c != b {
                                    u = c;
                                    break;
                                }
                            }
                            let mut v = b;
                            for _ in 0..6 {
                                let c = tree.adj[b][rng.gen_usize(tree.deg[b] as usize)];
                                if c != a {
                                    v = c;
                                    break;
                                }
                            }
                            if u != a && v != b {
                                tree.remove_edge(a, u);
                                tree.remove_edge(b, v);
                                tree.add_edge(a, v);
                                tree.add_edge(b, u);
                                topo_changed = true;
                            }
                        }
                    }
                }
            }
        }
        1 => {
            // Spatial k x k box ruin on the L x L grid!
            let box_k = if l <= 8 {
                3 + (intensity % 3) // 3x3, 4x4, 5x5
            } else {
                4 + (intensity % 4) // 4x4, 5x5, 6x6, 7x7
            };
            let r0 = rng.gen_usize(l - box_k + 1);
            let c0 = rng.gen_usize(l - box_k + 1);
            let mut box_m = Vec::with_capacity(2 * box_k * box_k);
            let mut box_v = Vec::new();
            for r in r0..(r0 + box_k) {
                for c in c0..(c0 + box_k) {
                    let s = r * l + c;
                    box_m.push(2 * s);
                    box_m.push(2 * s + 1);
                    box_v.push(tree.pos[2 * s]);
                    box_v.push(tree.pos[2 * s + 1]);
                }
            }
            box_v.sort_unstable();
            box_v.dedup();
            // Shuffle Majoranas within the spatial box
            for _ in 0..(box_m.len() / 2 + 2) {
                let m1 = box_m[rng.gen_usize(box_m.len())];
                let m2 = box_m[rng.gen_usize(box_m.len())];
                if m1 != m2 {
                    tree.apply_swap_maj(m1, m2);
                }
            }
            // Random SPRs on edges touching `box_v`
            if topo_changed {
                tree.recompute_dist();
                topo_changed = false;
            }
            for _ in 0..(2 + intensity % 4) {
                let a = box_v[rng.gen_usize(box_v.len())];
                if tree.deg[a] >= 1 {
                    let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                    if let Some((_, x, sa, y, sb)) = tree.best_nontrivial_spr_for_edge(prob, a, b) {
                        tree.apply_spr(a, b, x, sa, y, sb);
                    }
                }
            }
        }
        2 => {
            // Global multi-SPR + Non-Local Subtree Swaps!
            let k_moves = 3 + (intensity % 6);
            for _ in 0..k_moves {
                if rng.gen_usize(2) == 0 {
                    // Non-local subtree swap
                    let u1 = rng.gen_usize(n);
                    let u2 = rng.gen_usize(n);
                    if u1 != u2 && tree.deg[u1] >= 1 && tree.deg[u2] >= 1 {
                        let v1 = tree.adj[u1][rng.gen_usize(tree.deg[u1] as usize)];
                        let v2 = tree.adj[u2][rng.gen_usize(tree.deg[u2] as usize)];
                        let (a1, b1) = if tree.dist[u1 * n + u2] < tree.dist[v1 * n + u2] {
                            (u1, v1)
                        } else {
                            (v1, u1)
                        };
                        let (a2, b2) = if tree.dist[u2 * n + a1] < tree.dist[v2 * n + a1] {
                            (u2, v2)
                        } else {
                            (v2, u2)
                        };
                        if a1 != a2
                            && tree.dist[a1 * n + a2] < tree.dist[b1 * n + a2]
                            && tree.dist[a2 * n + a1] < tree.dist[b2 * n + a1]
                        {
                            tree.apply_subtree_swap(a1, b1, a2, b2);
                        }
                    }
                } else {
                    // Global best-nontrivial SPR
                    let a = rng.gen_usize(n);
                    if tree.deg[a] >= 1 {
                        let b = tree.adj[a][rng.gen_usize(tree.deg[a] as usize)];
                        if let Some((_, x, sa, y, sb)) = tree.best_nontrivial_spr_for_edge(prob, a, b) {
                            tree.apply_spr(a, b, x, sa, y, sb);
                        }
                    }
                }
            }
        }
        _ => {
            // Spine Deg-2 Splice + Vertex Swaps + Site Swaps
            let edges = tree.edges_list();
            for _ in 0..(2 + intensity % 4) {
                let v = rng.gen_usize(n);
                if tree.deg[v] == 2 {
                    let (x, y) = edges[rng.gen_usize(edges.len())];
                    if x != v && y != v {
                        tree.apply_splice_deg2(v, x, y);
                        break;
                    }
                }
            }
            for _ in 0..(4 + intensity * 2) {
                let s1 = rng.gen_usize(prob.n_sites);
                let s2 = rng.gen_usize(prob.n_sites);
                if s1 != s2 {
                    tree.apply_swap_maj(2 * s1, 2 * s2);
                    tree.apply_swap_maj(2 * s1 + 1, 2 * s2 + 1);
                }
            }
        }
    }

    if topo_changed {
        tree.recompute_dist();
    }
}

/// Slow exponential anneal burst using the full move set (including Non-Local Subtree Swaps & Global SPR!).
fn slow_anneal_full(
    tree: &mut UnrootedTree,
    prob: &SingleSpinProblem,
    steps: usize,
    t_start: f64,
    t_end: f64,
    rng: &mut Rng,
) -> (i64, UnrootedTree) {
    let mut cost = tree.single_spin_cost(prob);
    let mut best_c = cost;
    let mut best_t = tree.clone();
    let chunks = 20usize;
    let chunk_steps = (steps / chunks).max(500);
    let ratio = (t_end / t_start).powf(1.0 / chunks as f64);
    let mut temp = t_start;
    for ch in 0..chunks {
        let (bc, bt) = if prob.l >= 16 && ch % 3 == 1 {
            subtree_focused_mcmc(tree, &mut cost, prob, chunk_steps, temp, rng)
        } else {
            pt_mcmc_sweep(tree, &mut cost, prob, chunk_steps, temp, rng)
        };
        if bc < best_c {
            best_c = bc;
            if let Some(t) = bt {
                best_t = t;
            } else {
                best_t = tree.clone();
            }
        }
        temp *= ratio;
    }
    (best_c, best_t)
}

/// Multi-threaded Elite-Pool Ruin-and-Recreate + Slow Anneal + Exhaustive Local Polish!
/// Specifically designed to cross +15..+80 global barriers out of deep converged basins like 2108 / 10104!
pub fn optimize_rr_ils(
    prob: &SingleSpinProblem,
    warm_starts: Vec<UnrootedTree>,
    threads: usize,
    duration_secs: u64,
    seed: u64,
) -> (i64, UnrootedTree) {
    let start = Instant::now();
    let deadline = start + Duration::from_secs(duration_secs);

    let mut elite_init: Vec<(i64, UnrootedTree)> = Vec::new();
    for mut t in warm_starts {
        let c = local_polish(&mut t, prob, true);
        elite_init.push((c, t));
    }
    if elite_init.is_empty() {
        let mut rng = Rng::new(seed);
        let mut t = make_diverse_init(prob.l, 0, &mut rng);
        let c = local_polish(&mut t, prob, true);
        elite_init.push((c, t));
    }
    elite_init.sort_by_key(|x| x.0);

    // Print initial cut-bottleneck audit of the best starting tree!
    {
        let (bc, ref bt) = elite_init[0];
        let audit = edge_cut_audit(bt, prob);
        println!(
            "[RR-ILS init L={}] best single={} (2x={}) | top-8 highest-surplus edges (cut, sz, surplus):",
            prob.l,
            bc,
            2 * bc
        );
        for &(cut, sz, surp, u, p) in audit.iter().take(8) {
            println!("    edge ({:3},{:3}): sz={:3}, cut={:3}, surplus={:+3}", u, p, sz, cut, surp);
        }
    }

    let g_best_cost = Arc::new(AtomicI64::new(elite_init[0].0));
    let elite_pool: Arc<Mutex<Vec<(i64, UnrootedTree)>>> = Arc::new(Mutex::new(elite_init));

    std::thread::scope(|s| {
        for tid in 0..threads {
            let g_c = Arc::clone(&g_best_cost);
            let pool = Arc::clone(&elite_pool);
            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 101).wrapping_mul(0x9e3779b97f4a7c15)));
                let mut iter = 0usize;

                while Instant::now() < deadline {
                    iter += 1;
                    // Pick a parent tree from elite pool (preferring best, occasionally diverse elites!)
                    let mut cand = {
                        let guard = pool.lock().unwrap();
                        let idx = if rng.gen_usize(10) < 6 {
                            0
                        } else {
                            rng.gen_usize(guard.len())
                        };
                        guard[idx].1.clone()
                    };

                    // Apply high-barrier Ruin operator
                    let ruin_mode = (tid + iter) % 4;
                    let intensity = 1 + (iter % 5);
                    ruin_tree(&mut cand, prob, ruin_mode, intensity, &mut rng);

                    // Slow exponential anneal to recreate cleanly across barriers!
                    let anneal_steps = if prob.l <= 8 {
                        60_000 + (tid % 4) * 30_000
                    } else {
                        120_000 + (tid % 4) * 50_000
                    };
                    let t0 = 2.0 + (tid % 5) as f64 * 0.7;
                    let t1 = 0.09;
                    let (_, mut annealed) = slow_anneal_full(&mut cand, prob, anneal_steps, t0, t1, &mut rng);

                    // Exhaustive local polish
                    let final_c = local_polish(&mut annealed, prob, true);

                    let prev_best = g_c.load(Ordering::Relaxed);
                    if final_c < prev_best {
                        let mut guard = pool.lock().unwrap();
                        if final_c < g_c.load(Ordering::Relaxed) {
                            g_c.store(final_c, Ordering::Relaxed);
                            println!(
                                "[RR-ILS L={} t={:.1}s tid={} iter={} ruin={}] NEW BEST single={} (2x={})",
                                prob.l,
                                start.elapsed().as_secs_f64(),
                                tid,
                                iter,
                                ruin_mode,
                                final_c,
                                2 * final_c
                            );
                        }
                        guard.push((final_c, annealed));
                        guard.sort_by_key(|x| x.0);
                        if guard.len() > 8 {
                            guard.truncate(8);
                        }
                    } else if final_c <= prev_best + (if prob.l <= 8 { 2 } else { 8 }) {
                        // Add diverse near-best solution to elite pool
                        let mut guard = pool.lock().unwrap();
                        let is_distinct = guard.iter().all(|(_, et)| {
                            let mut diffs = 0usize;
                            for m in 0..annealed.n_maj {
                                if annealed.pos[m] != et.pos[m] {
                                    diffs += 1;
                                    if diffs >= 12 {
                                        return true;
                                    }
                                }
                            }
                            false
                        });
                        if is_distinct {
                            guard.push((final_c, annealed));
                            guard.sort_by_key(|x| x.0);
                            if guard.len() > 8 {
                                guard.truncate(8);
                            }
                        }
                    }
                }
            });
        }
    });

    let mut guard = elite_pool.lock().unwrap();
    guard.sort_by_key(|x| x.0);
    let (best_c, best_t) = guard[0].clone();
    best_t.print_diagnostics(prob, &format!("RR-ILS-L{}", prob.l));
    (best_c, best_t)
}

/// Surgical Localized Annealing + Global Polish:
/// Freezes the ~200 already-optimal vertices/edges and runs a focused slow anneal (T0 -> 0.06)
/// EXCLUSIVELY on a 20..65-vertex neighborhood around a bloated cut (or spatial window on the LxL grid),
/// followed by full global `local_polish`! Never melts the rest of the converged tree!
pub fn optimize_surgical_local(
    prob: &SingleSpinProblem,
    warm_starts: Vec<UnrootedTree>,
    threads: usize,
    duration_secs: u64,
    seed: u64,
) -> (i64, UnrootedTree) {
    let start = Instant::now();
    let deadline = start + Duration::from_secs(duration_secs);

    let mut elite_init: Vec<(i64, UnrootedTree)> = Vec::new();
    for mut t in warm_starts {
        let c = local_polish(&mut t, prob, true);
        elite_init.push((c, t));
    }
    elite_init.sort_by_key(|x| x.0);
    let g_best_cost = Arc::new(AtomicI64::new(elite_init[0].0));
    let elite_pool: Arc<Mutex<Vec<(i64, UnrootedTree)>>> = Arc::new(Mutex::new(elite_init));

    std::thread::scope(|s| {
        for tid in 0..threads {
            let g_c = Arc::clone(&g_best_cost);
            let pool = Arc::clone(&elite_pool);
            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 313).wrapping_mul(0x9e3779b97f4a7c15)));
                let n = prob.n_sites;
                let l = prob.l;
                let mut iter = 0usize;

                while Instant::now() < deadline {
                    iter += 1;
                    let mut cand = {
                        let guard = pool.lock().unwrap();
                        let idx = if rng.gen_usize(10) < 7 {
                            0
                        } else {
                            rng.gen_usize(guard.len())
                        };
                        guard[idx].1.clone()
                    };
                    let mut cost = cand.single_spin_cost(prob);

                    // Every 3rd thread does gentle low-T global anneal (T = 0.75..1.15 -> 0.06, never melts whole tree!)
                    if tid % 4 == 3 {
                        let t0 = 0.70 + (iter % 4) as f64 * 0.15;
                        let steps = if l <= 8 { 80_000 } else { 140_000 };
                        let (_, mut ann) = slow_anneal_full(&mut cand, prob, steps, t0, 0.06, &mut rng);
                        let fc = local_polish(&mut ann, prob, true);
                        if fc < g_c.load(Ordering::Relaxed) {
                            let mut guard = pool.lock().unwrap();
                            if fc < g_c.load(Ordering::Relaxed) {
                                g_c.store(fc, Ordering::Relaxed);
                                println!(
                                    "[SURGICAL-GLOBAL L={} t={:.1}s tid={} iter={}] NEW BEST single={} (2x={})",
                                    l,
                                    start.elapsed().as_secs_f64(),
                                    tid,
                                    iter,
                                    fc,
                                    2 * fc
                                );
                            }
                            guard.push((fc, ann));
                            guard.sort_by_key(|x| x.0);
                            if guard.len() > 8 {
                                guard.truncate(8);
                            }
                        }
                        continue;
                    }

                    // Build a surgical local region `verts_s` (10..90 vertices) + `majs_s`!
                    let mut in_s = vec![false; n];
                    let mut verts_s: Vec<usize> = Vec::new();
                    let mode = (tid + iter) % 4;

                    if mode == 0 {
                        // Mode 0: Radius R around one of the top-14 highest-surplus edges!
                        let audit = edge_cut_audit(&cand, prob);
                        let top_k = audit.len().min(14);
                        let (_, _, _, ea, eb) = audit[rng.gen_usize(top_k)];
                        let rad = if l <= 8 { 2u16 } else { 2 + (iter % 3) as u16 };
                        for u in 0..n {
                            if cand.dist[ea * n + u] <= rad || cand.dist[eb * n + u] <= rad {
                                in_s[u] = true;
                                verts_s.push(u);
                            }
                        }
                    } else if mode == 1 {
                        // Mode 1: Spatial k x k window on the L x L grid!
                        let (r0, c0, bh, bw) = if l == 16 && rng.gen_usize(10) < 4 {
                            match rng.gen_usize(4) {
                                0 => (8, 5, 8, 7),
                                1 => (6, 0, 7, 7),
                                2 => (0, 7, 7, 9),
                                _ => (3, 4, 7, 7),
                            }
                        } else {
                            let k = if l <= 8 { 4 + (iter % 2) } else { 5 + (iter % 4) };
                            (rng.gen_usize(l - k + 1), rng.gen_usize(l - k + 1), k, k)
                        };
                        for r in r0..(r0 + bh) {
                            for c in c0..(c0 + bw) {
                                let s = r * l + c;
                                let u0 = cand.pos[2 * s];
                                let u1 = cand.pos[2 * s + 1];
                                if !in_s[u0] {
                                    in_s[u0] = true;
                                    verts_s.push(u0);
                                }
                                if !in_s[u1] {
                                    in_s[u1] = true;
                                    verts_s.push(u1);
                                }
                            }
                        }
                        let snap = verts_s.clone();
                        for u in snap {
                            for i in 0..cand.deg[u] as usize {
                                let v = cand.adj[u][i];
                                if !in_s[v] && cand.deg[v] >= 3 {
                                    in_s[v] = true;
                                    verts_s.push(v);
                                }
                            }
                        }
                    } else if mode == 2 {
                        // Mode 2: Connected subtree of size 8..80 + attachment junction (the winning mode!)
                        let edges = cand.edges_list();
                        let max_sz = if l <= 8 { 32 } else { 85 };
                        let min_sz = if l <= 8 { 6 } else { 8 };
                        for _ in 0..24 {
                            let (a, b) = edges[rng.gen_usize(edges.len())];
                            let mut side = Vec::new();
                            let mut stack = vec![(a, b)];
                            while let Some((u, p)) = stack.pop() {
                                side.push(u);
                                for i in 0..cand.deg[u] as usize {
                                    let w = cand.adj[u][i];
                                    if w != p {
                                        stack.push((w, u));
                                    }
                                }
                            }
                            let (chosen, attach) = if side.len() >= min_sz && side.len() <= max_sz {
                                (Some(side), b)
                            } else if (n - side.len()) >= min_sz && (n - side.len()) <= max_sz {
                                let mut side2 = Vec::new();
                                let mut st2 = vec![(b, a)];
                                while let Some((u, p)) = st2.pop() {
                                    side2.push(u);
                                    for i in 0..cand.deg[u] as usize {
                                        let w = cand.adj[u][i];
                                        if w != p {
                                            st2.push((w, u));
                                        }
                                    }
                                }
                                (Some(side2), a)
                            } else {
                                (None, b)
                            };
                            if let Some(vs) = chosen {
                                for u in vs {
                                    in_s[u] = true;
                                    verts_s.push(u);
                                }
                                // Include attachment vertex and its 1-hop neighbors so the subtree can re-balance across its junction!
                                if !in_s[attach] {
                                    in_s[attach] = true;
                                    verts_s.push(attach);
                                }
                                for i in 0..cand.deg[attach] as usize {
                                    let nb = cand.adj[attach][i];
                                    if !in_s[nb] {
                                        in_s[nb] = true;
                                        verts_s.push(nb);
                                    }
                                }
                                break;
                            }
                        }
                    } else {
                        // Mode 3: Spine-junction ball around a random deg-3/4 or deg-2 vertex (rebalances across spine!)
                        let center = rng.gen_usize(n);
                        let rad = if l <= 8 { 3u16 } else { 3 + (iter % 2) as u16 };
                        for u in 0..n {
                            if cand.dist[center * n + u] <= rad {
                                in_s[u] = true;
                                verts_s.push(u);
                            }
                        }
                    }

                    if verts_s.len() < 6 {
                        continue;
                    }
                    let mut majs_s: Vec<usize> = Vec::with_capacity(verts_s.len() * 3);
                    for &u in &verts_s {
                        for i in 0..cand.cnt[u] as usize {
                            majs_s.push(cand.maj_at[u][i]);
                        }
                    }
                    if majs_s.len() < 6 {
                        continue;
                    }

                    // Localized Slow Anneal ONLY inside `verts_s` / `majs_s`!
                    // T0 = 1.4..2.4 -> T1 = 0.06 over 50k..90k steps!
                    let total_steps = if l <= 8 { 45_000 } else { 75_000 };
                    let t0 = 1.3 + (iter % 4) as f64 * 0.35;
                    let t1 = 0.06f64;
                    let ratio = (t1 / t0).powf(1.0 / total_steps as f64);
                    let mut temp = t0;
                    let mut best_loc_c = cost;
                    let mut best_loc_t = cand.clone();

                    for _ in 0..total_steps {
                        let inv_t = 1.0 / temp;
                        let r = rng.gen_usize(1000);
                        if r < 480 {
                            let m1 = majs_s[rng.gen_usize(majs_s.len())];
                            let m2 = majs_s[rng.gen_usize(majs_s.len())];
                            if m1 != m2 {
                                let d = cand.delta_swap_maj(prob, m1, m2);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    cand.apply_swap_maj(m1, m2);
                                    cost += d;
                                }
                            }
                        } else if r < 640 {
                            // Site swap inside region
                            let m1 = majs_s[rng.gen_usize(majs_s.len())];
                            let m2 = majs_s[rng.gen_usize(majs_s.len())];
                            let s1 = m1 >> 1;
                            let s2 = m2 >> 1;
                            if s1 != s2
                                && in_s[cand.pos[2 * s1]]
                                && in_s[cand.pos[2 * s1 + 1]]
                                && in_s[cand.pos[2 * s2]]
                                && in_s[cand.pos[2 * s2 + 1]]
                            {
                                let (a0, a1) = (2 * s1, 2 * s1 + 1);
                                let (b0, b1) = (2 * s2, 2 * s2 + 1);
                                let d1 = cand.delta_swap_maj(prob, a0, b0);
                                cand.apply_swap_maj(a0, b0);
                                let d2 = cand.delta_swap_maj(prob, a1, b1);
                                let d = d1 + d2;
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    cand.apply_swap_maj(a1, b1);
                                    cost += d;
                                } else {
                                    cand.apply_swap_maj(a0, b0);
                                }
                            }
                        } else if r < 740 {
                            // Vertex swap inside region
                            let u = verts_s[rng.gen_usize(verts_s.len())];
                            let v = verts_s[rng.gen_usize(verts_s.len())];
                            if u != v && cand.deg[u] + cand.cnt[v] <= 4 && cand.deg[v] + cand.cnt[u] <= 4 {
                                let d = cand.delta_swap_vertices(prob, u, v);
                                if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                    cand.apply_swap_vertices(u, v);
                                    cost += d;
                                }
                            }
                        } else if r < 860 {
                            // NNI on an edge inside region
                            let a = verts_s[rng.gen_usize(verts_s.len())];
                            if cand.deg[a] >= 2 {
                                let b = cand.adj[a][rng.gen_usize(cand.deg[a] as usize)];
                                if in_s[b] && cand.deg[b] >= 2 {
                                    let mut u = a;
                                    for _ in 0..6 {
                                        let c = cand.adj[a][rng.gen_usize(cand.deg[a] as usize)];
                                        if c != b {
                                            u = c;
                                            break;
                                        }
                                    }
                                    let mut v = b;
                                    for _ in 0..6 {
                                        let c = cand.adj[b][rng.gen_usize(cand.deg[b] as usize)];
                                        if c != a {
                                            v = c;
                                            break;
                                        }
                                    }
                                    if u != a && v != b {
                                        let d = cand.delta_nni(prob, a, b, u, v);
                                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                            cand.apply_nni(a, b, u, v);
                                            cost += d;
                                        }
                                    }
                                }
                            }
                        } else if r < 935 {
                            // Non-local subtree swap inside region
                            let u1 = verts_s[rng.gen_usize(verts_s.len())];
                            let u2 = verts_s[rng.gen_usize(verts_s.len())];
                            if u1 != u2 && cand.deg[u1] >= 1 && cand.deg[u2] >= 1 {
                                let v1 = cand.adj[u1][rng.gen_usize(cand.deg[u1] as usize)];
                                let v2 = cand.adj[u2][rng.gen_usize(cand.deg[u2] as usize)];
                                if in_s[v1] && in_s[v2] {
                                    let (a1, b1) = if cand.dist[u1 * n + u2] < cand.dist[v1 * n + u2] {
                                        (u1, v1)
                                    } else {
                                        (v1, u1)
                                    };
                                    let (a2, b2) = if cand.dist[u2 * n + a1] < cand.dist[v2 * n + a1] {
                                        (u2, v2)
                                    } else {
                                        (v2, u2)
                                    };
                                    if a1 != a2
                                        && cand.dist[a1 * n + a2] < cand.dist[b1 * n + a2]
                                        && cand.dist[a2 * n + a1] < cand.dist[b2 * n + a1]
                                    {
                                        let d = cand.delta_subtree_swap(prob, a1, b1, a2, b2);
                                        if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                            cand.apply_subtree_swap(a1, b1, a2, b2);
                                            cost += d;
                                        }
                                    }
                                }
                            }
                        } else if r < 975 {
                            // Global SPR on an edge touching region!
                            let a = verts_s[rng.gen_usize(verts_s.len())];
                            if cand.deg[a] >= 1 {
                                let b = cand.adj[a][rng.gen_usize(cand.deg[a] as usize)];
                                if let Some((d, x, sa, y, sb)) = cand.best_nontrivial_spr_for_edge(prob, a, b) {
                                    if d <= 0 || rng.gen_f64() < (-(d as f64) * inv_t).exp() {
                                        cand.apply_spr(a, b, x, sa, y, sb);
                                        cost += d;
                                        if sa.is_some() || sb.is_some() {
                                            majs_s.clear();
                                            for &u in &verts_s {
                                                for i in 0..cand.cnt[u] as usize {
                                                    majs_s.push(cand.maj_at[u][i]);
                                                }
                                            }
                                            if majs_s.len() < 4 {
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                        } else {
                            // Fast Deg-2 Splice on a deg-2 vertex in region (grows/shrinks spine!)
                            let v = verts_s[rng.gen_usize(verts_s.len())];
                            if cand.deg[v] == 2 {
                                let (d, x, y) = cand.best_splice_for_deg2(prob, v);
                                if d < 0 {
                                    cand.apply_splice_deg2(v, x, y);
                                    cost += d;
                                }
                            }
                        }

                        if cost < best_loc_c {
                            best_loc_c = cost;
                            best_loc_t = cand.clone();
                        }
                        temp *= ratio;
                    }

                    // Full global polish on the best localized state!
                    let fc = local_polish(&mut best_loc_t, prob, true);
                    let prev_best = g_c.load(Ordering::Relaxed);
                    if fc < prev_best {
                        let mut guard = pool.lock().unwrap();
                        if fc < g_c.load(Ordering::Relaxed) {
                            g_c.store(fc, Ordering::Relaxed);
                            println!(
                                "[SURGICAL L={} t={:.1}s tid={} iter={} mode={}] NEW BEST single={} (2x={})",
                                l,
                                start.elapsed().as_secs_f64(),
                                tid,
                                iter,
                                mode,
                                fc,
                                2 * fc
                            );
                        }
                        guard.push((fc, best_loc_t));
                        guard.sort_by_key(|x| x.0);
                        if guard.len() > 8 {
                            guard.truncate(8);
                        }
                    } else if fc <= prev_best + (if l <= 8 { 1 } else { 4 }) {
                        let mut guard = pool.lock().unwrap();
                        let is_distinct = guard.iter().all(|(_, et)| {
                            let mut diffs = 0usize;
                            for m in 0..best_loc_t.n_maj {
                                if best_loc_t.pos[m] != et.pos[m] {
                                    diffs += 1;
                                    if diffs >= 10 {
                                        return true;
                                    }
                                }
                            }
                            false
                        });
                        if is_distinct {
                            guard.push((fc, best_loc_t));
                            guard.sort_by_key(|x| x.0);
                            if guard.len() > 8 {
                                guard.truncate(8);
                            }
                        }
                    }
                }
            });
        }
    });

    let mut guard = elite_pool.lock().unwrap();
    guard.sort_by_key(|x| x.0);
    let (best_c, best_t) = guard[0].clone();
    best_t.print_diagnostics(prob, &format!("SURGICAL-L{}", prob.l));
    (best_c, best_t)
}
