use std::fs;
use std::io::Write;
use std::path::Path;

use crate::problem::{PauliEncoding, SingleSpinProblem, single_maj_index};
use crate::rng::Rng;

/// Unrooted tree on `n` vertices (internal nodes = qubits) with max degree <= 4,
/// holding `2*n` Majoranas such that `deg[u] + cnt[u] <= 4` for every vertex `u`.
///
/// Exact Equivalence Theorem:
/// Every such `(T, pos)` corresponds to a valid ternary tree on `n` qubits
/// (pick any vertex with `deg[u] + cnt[u] <= 3` as root; total slack is always 2),
/// and for ANY two distinct Majoranas `m1, m2`:
///     wt(P_{m1} P_{m2}) = dist_T(pos[m1], pos[m2]) + 1.
#[derive(Clone, Debug)]
pub struct UnrootedTree {
    pub n: usize,
    pub n_maj: usize,
    pub adj: Vec<[usize; 4]>,
    pub deg: Vec<u8>,
    pub maj_at: Vec<[usize; 4]>,
    pub cnt: Vec<u8>,
    pub pos: Vec<usize>,
    pub dist: Vec<u16>, // n * n flat matrix
}

impl UnrootedTree {
    pub fn new_empty(n: usize) -> Self {
        Self {
            n,
            n_maj: 2 * n,
            adj: vec![[0; 4]; n],
            deg: vec![0; n],
            maj_at: vec![[0; 4]; n],
            cnt: vec![0; n],
            pos: vec![0; 2 * n],
            dist: vec![0; n * n],
        }
    }

    #[inline(always)]
    pub fn slack(&self, u: usize) -> u8 {
        4 - self.deg[u] - self.cnt[u]
    }

    #[inline(always)]
    pub fn add_edge(&mut self, u: usize, v: usize) {
        let du = self.deg[u] as usize;
        let dv = self.deg[v] as usize;
        debug_assert!(du < 4 && dv < 4);
        self.adj[u][du] = v;
        self.deg[u] += 1;
        self.adj[v][dv] = u;
        self.deg[v] += 1;
    }

    #[inline(always)]
    pub fn remove_edge(&mut self, u: usize, v: usize) {
        let du = self.deg[u] as usize;
        for i in 0..du {
            if self.adj[u][i] == v {
                self.adj[u][i] = self.adj[u][du - 1];
                self.deg[u] -= 1;
                break;
            }
        }
        let dv = self.deg[v] as usize;
        for i in 0..dv {
            if self.adj[v][i] == u {
                self.adj[v][i] = self.adj[v][dv - 1];
                self.deg[v] -= 1;
                break;
            }
        }
    }

    #[inline(always)]
    pub fn add_maj(&mut self, u: usize, m: usize) {
        let cu = self.cnt[u] as usize;
        debug_assert!(cu < 4);
        self.maj_at[u][cu] = m;
        self.cnt[u] += 1;
        self.pos[m] = u;
    }

    #[inline(always)]
    pub fn remove_maj(&mut self, u: usize, m: usize) {
        let cu = self.cnt[u] as usize;
        for i in 0..cu {
            if self.maj_at[u][i] == m {
                self.maj_at[u][i] = self.maj_at[u][cu - 1];
                self.cnt[u] -= 1;
                return;
            }
        }
        panic!("Majorana {} not found at vertex {}", m, u);
    }

    /// Recompute all-pairs distances in O(n^2) using fast iterative stack DFS per root.
    pub fn recompute_dist(&mut self) {
        let n = self.n;
        let mut stack: Vec<(usize, usize, u16)> = Vec::with_capacity(n);
        for src in 0..n {
            let row = src * n;
            stack.clear();
            stack.push((src, usize::MAX, 0));
            while let Some((u, p, d)) = stack.pop() {
                self.dist[row + u] = d;
                let du = self.deg[u] as usize;
                for i in 0..du {
                    let v = self.adj[u][i];
                    if v != p {
                        stack.push((v, u, d + 1));
                    }
                }
            }
        }
    }

    #[inline(always)]
    pub fn dist_uv(&self, u: usize, v: usize) -> i64 {
        self.dist[u * self.n + v] as i64
    }

    /// Exact single-spin cost from dist matrix.
    pub fn single_spin_cost(&self, prob: &SingleSpinProblem) -> i64 {
        let mut sum = prob.total_edge_weight;
        for &(m1, m2, w) in &prob.edges {
            sum += (w as i64) * self.dist_uv(self.pos[m1], self.pos[m2]);
        }
        sum
    }

    /// O(1) exact delta cost for swapping Majoranas m1 and m2.
    #[inline(always)]
    pub fn delta_swap_maj(&self, prob: &SingleSpinProblem, m1: usize, m2: usize) -> i64 {
        let u1 = self.pos[m1];
        let u2 = self.pos[m2];
        if u1 == u2 {
            return 0;
        }
        let n = self.n;
        let r1 = u1 * n;
        let r2 = u2 * n;
        let mut delta = 0i64;
        for &(nb, w) in &prob.adj[m1] {
            if nb != m2 {
                let p = self.pos[nb];
                delta += (w as i64) * (self.dist[r2 + p] as i64 - self.dist[r1 + p] as i64);
            }
        }
        for &(nb, w) in &prob.adj[m2] {
            if nb != m1 {
                let p = self.pos[nb];
                delta += (w as i64) * (self.dist[r1 + p] as i64 - self.dist[r2 + p] as i64);
            }
        }
        delta
    }

    #[inline(always)]
    pub fn apply_swap_maj(&mut self, m1: usize, m2: usize) {
        let u1 = self.pos[m1];
        let u2 = self.pos[m2];
        if u1 == u2 {
            return;
        }
        for i in 0..self.cnt[u1] as usize {
            if self.maj_at[u1][i] == m1 {
                self.maj_at[u1][i] = m2;
                break;
            }
        }
        for i in 0..self.cnt[u2] as usize {
            if self.maj_at[u2][i] == m2 {
                self.maj_at[u2][i] = m1;
                break;
            }
        }
        self.pos[m1] = u2;
        self.pos[m2] = u1;
    }

    /// O(1) exact delta cost for moving Majorana m from pos[m] to dst (must have slack >= 1).
    #[inline(always)]
    pub fn delta_move_maj(&self, prob: &SingleSpinProblem, m: usize, dst: usize) -> i64 {
        let src = self.pos[m];
        if src == dst {
            return 0;
        }
        let n = self.n;
        let rs = src * n;
        let rd = dst * n;
        let mut delta = 0i64;
        for &(nb, w) in &prob.adj[m] {
            let p = self.pos[nb];
            delta += (w as i64) * (self.dist[rd + p] as i64 - self.dist[rs + p] as i64);
        }
        delta
    }

    #[inline(always)]
    pub fn apply_move_maj(&mut self, m: usize, dst: usize) {
        let src = self.pos[m];
        if src == dst {
            return;
        }
        self.remove_maj(src, m);
        self.add_maj(dst, m);
    }

    /// Verify all tree invariants.
    pub fn verify_invariants(&self) -> Result<(), String> {
        let mut total_deg = 0usize;
        let mut total_cnt = 0usize;
        let mut seen_maj = vec![false; self.n_maj];
        for u in 0..self.n {
            if self.deg[u] + self.cnt[u] > 4 {
                return Err(format!("Vertex {} violates deg+cnt<=4: {}+{}", u, self.deg[u], self.cnt[u]));
            }
            total_deg += self.deg[u] as usize;
            total_cnt += self.cnt[u] as usize;
            for i in 0..self.cnt[u] as usize {
                let m = self.maj_at[u][i];
                if m >= self.n_maj || seen_maj[m] || self.pos[m] != u {
                    return Err(format!("Invalid Majorana {} at vertex {}", m, u));
                }
                seen_maj[m] = true;
            }
        }
        if total_deg != 2 * (self.n - 1) {
            return Err(format!("Edge count mismatch: total_deg={}", total_deg));
        }
        if total_cnt != self.n_maj {
            return Err(format!("Majorana count mismatch: {}", total_cnt));
        }
        // Check connectivity
        let mut vis = vec![false; self.n];
        let mut stack = vec![0usize];
        vis[0] = true;
        let mut count = 0;
        while let Some(u) = stack.pop() {
            count += 1;
            for i in 0..self.deg[u] as usize {
                let v = self.adj[u][i];
                if !vis[v] {
                    vis[v] = true;
                    stack.push(v);
                }
            }
        }
        if count != self.n {
            return Err(format!("Tree disconnected: reached {} of {}", count, self.n));
        }
        Ok(())
    }

    /// Convert this unrooted degree-4 tree into a valid PauliEncoding on `n` qubits.
    /// `rng` optionally randomizes root choice (among slack >= 1 vertices) and {X,Y,Z} branch labels
    /// (which does not change any 2-body ternary-tree weight, but diversifies post-tree Clifford compression!).
    pub fn to_pauli_encoding(&self, mut rng: Option<&mut Rng>) -> PauliEncoding {
        let mut slack_nodes = Vec::new();
        for u in 0..self.n {
            if self.slack(u) >= 1 {
                slack_nodes.push(u);
            }
        }
        assert!(!slack_nodes.is_empty(), "No vertex with slack >= 1");
        let root = match rng.as_mut() {
            Some(r) => slack_nodes[r.gen_usize(slack_nodes.len())],
            None => slack_nodes[0],
        };

        let mut enc = PauliEncoding::new_zero(self.n);
        let mut path: Vec<(usize, u8)> = Vec::with_capacity(self.n);

        // Recursive DFS from root
        fn dfs(
            tree: &UnrootedTree,
            u: usize,
            parent: usize,
            path: &mut Vec<(usize, u8)>,
            enc: &mut PauliEncoding,
            rng: &mut Option<&mut Rng>,
        ) {
            let mut labels = [1u8, 2u8, 3u8]; // X, Z, Y
            if let Some(r) = rng.as_mut() {
                r.shuffle(&mut labels);
            }
            let mut idx = 0usize;
            // Assign leaf Majoranas first
            for i in 0..tree.cnt[u] as usize {
                let m = tree.maj_at[u][i];
                let lbl = labels[idx];
                idx += 1;
                for &(q, p) in path.iter() {
                    enc.set_pauli(m, q, p);
                }
                enc.set_pauli(m, u, lbl);
            }
            // Assign child internal nodes
            for i in 0..tree.deg[u] as usize {
                let v = tree.adj[u][i];
                if v == parent {
                    continue;
                }
                let lbl = labels[idx];
                idx += 1;
                path.push((u, lbl));
                dfs(tree, v, u, path, enc, rng);
                path.pop();
            }
            debug_assert!(idx <= 3);
        }

        dfs(self, root, usize::MAX, &mut path, &mut enc, &mut rng);
        enc
    }

    // ====================== INITIALIZERS ======================

    /// Path tree along a given site ordering `order[0..L*L]` (pairing gamma, gamma' on each vertex).
    pub fn from_site_order_path(l: usize, order: &[usize]) -> Self {
        let n = l * l;
        let mut t = Self::new_empty(n);
        for i in 0..(n - 1) {
            t.add_edge(i, i + 1);
        }
        for (i, &site) in order.iter().enumerate() {
            t.add_maj(i, 2 * site);
            t.add_maj(i, 2 * site + 1);
        }
        t.recompute_dist();
        t
    }

    /// Row-major JW path (matches baseline 2720 for L=8, 19264 for L=16).
    pub fn init_jw_row_major(l: usize) -> Self {
        let order: Vec<usize> = (0..l * l).collect();
        Self::from_site_order_path(l, &order)
    }

    /// Snake-order JW path.
    pub fn init_snake_path(l: usize) -> Self {
        let mut order = Vec::with_capacity(l * l);
        for r in 0..l {
            if r % 2 == 0 {
                for c in 0..l {
                    order.push(r * l + c);
                }
            } else {
                for c in (0..l).rev() {
                    order.push(r * l + c);
                }
            }
        }
        Self::from_site_order_path(l, &order)
    }

    /// Hilbert curve ordering for power-of-2 L (falls back to snake for non-power-of-2 L).
    pub fn hilbert_order(l: usize) -> Vec<usize> {
        if !l.is_power_of_two() {
            let mut order = Vec::with_capacity(l * l);
            for r in 0..l {
                if r % 2 == 0 {
                    for c in 0..l {
                        order.push(r * l + c);
                    }
                } else {
                    for c in (0..l).rev() {
                        order.push(r * l + c);
                    }
                }
            }
            return order;
        }
        fn d2xy(n: usize, mut d: usize) -> (usize, usize) {
            let mut x = 0;
            let mut y = 0;
            let mut s = 1;
            while s < n {
                let rx = 1 & (d / 2);
                let ry = 1 & (d ^ rx);
                if ry == 0 {
                    if rx == 1 {
                        x = s - 1 - x;
                        y = s - 1 - y;
                    }
                    std::mem::swap(&mut x, &mut y);
                }
                x += s * rx;
                y += s * ry;
                d /= 4;
                s *= 2;
            }
            (x, y)
        }
        let mut order = Vec::with_capacity(l * l);
        for d in 0..(l * l) {
            let (x, y) = d2xy(l, d);
            order.push(y * l + x);
        }
        order
    }

    /// Balanced binary-like or ternary-like tree built over a 2D spatial ordering (Hilbert or Z-order).
    /// `arity`: 2 or 3 children per internal node.
    /// Assigns Majoranas greedily to spatially closest available slots!
    pub fn init_balanced_spatial(l: usize, arity: usize, use_hilbert: bool, rng: &mut Rng) -> Self {
        let n = l * l;
        let mut t = Self::new_empty(n);
        // Build rooted balanced tree of arity 2 or 3 on vertices 0..n
        // Vertex i has children arity*i + 1 ..= arity*i + arity
        for i in 0..n {
            for k in 1..=arity {
                let c = arity * i + k;
                if c < n {
                    t.add_edge(i, c);
                }
            }
        }
        t.recompute_dist();

        // Compute DFS preorder of tree slots (each vertex repeated `cap[u]` times, leaving 2 slack total)
        let mut slots = Vec::with_capacity(2 * n);
        let mut stack = vec![(0usize, usize::MAX)];
        let mut dfs_order = Vec::with_capacity(n);
        while let Some((u, p)) = stack.pop() {
            dfs_order.push(u);
            let mut children = Vec::new();
            for i in 0..t.deg[u] as usize {
                let v = t.adj[u][i];
                if v != p {
                    children.push(v);
                }
            }
            children.reverse();
            for v in children {
                stack.push((v, u));
            }
        }
        // Leave 1 slack at root (0) and 1 slack at last vertex (or random vertex with cap >= 1)
        let mut slack_left = 2usize;
        for &u in &dfs_order {
            let mut cap = 4 - t.deg[u] as usize;
            if slack_left > 0 && cap > 0 && (u == 0 || slack_left == 1 && rng.gen_usize(4) == 0) {
                cap -= 1;
                slack_left -= 1;
            }
            for _ in 0..cap {
                slots.push(u);
            }
        }
        while slack_left > 0 {
            slots.pop();
            slack_left -= 1;
        }
        debug_assert_eq!(slots.len(), 2 * n);

        // Site ordering: Hilbert or Z-order (Morton)
        let site_order = if use_hilbert {
            Self::hilbert_order(l)
        } else {
            // Morton Z-order
            let mut sites: Vec<(usize, usize)> = (0..n)
                .map(|idx| {
                    let r = idx / l;
                    let c = idx % l;
                    let mut z = 0usize;
                    for b in 0..8 {
                        z |= ((c >> b) & 1) << (2 * b);
                        z |= ((r >> b) & 1) << (2 * b + 1);
                    }
                    (z, idx)
                })
                .collect();
            sites.sort_unstable();
            sites.into_iter().map(|(_, idx)| idx).collect()
        };

        for (i, &site) in site_order.iter().enumerate() {
            t.add_maj(slots[2 * i], 2 * site);
            t.add_maj(slots[2 * i + 1], 2 * site + 1);
        }
        t
    }

    /// 2D Grid Spanning Tree initializer:
    /// Builds a random or structured spanning tree directly on the L x L grid (automatic max degree <= 4!),
    /// then assigns each site's Majoranas to the nearest available vertices in the spanning tree!
    pub fn init_grid_spanning_tree(l: usize, rng: &mut Rng) -> Self {
        let n = l * l;
        let mut t = Self::new_empty(n);
        // Randomized Prim / Kruskal spanning tree of the L x L grid
        let mut edges = Vec::new();
        for r in 0..l {
            for c in 0..l {
                let u = r * l + c;
                if c + 1 < l {
                    edges.push((u, u + 1));
                }
                if r + 1 < l {
                    edges.push((u, u + l));
                }
            }
        }
        rng.shuffle(&mut edges);
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        for (u, v) in edges {
            let ru = find(&mut parent, u);
            let rv = find(&mut parent, v);
            if ru != rv {
                parent[ru] = rv;
                t.add_edge(u, v);
            }
        }
        t.recompute_dist();

        // Assign Majoranas: first put as many pairs (gamma_u, gamma'_u) on vertex u as capacity allows,
        // then assign remaining Majoranas to the closest vertex with available capacity!
        let mut cap: Vec<usize> = (0..n).map(|u| 4 - t.deg[u] as usize).collect();
        // Reserve 2 slack units on random vertices with cap >= 1 (preferring corners/high-cap)
        let mut rem_slack = 2;
        while rem_slack > 0 {
            let u = rng.gen_usize(n);
            if cap[u] > 0 {
                cap[u] -= 1;
                rem_slack -= 1;
            }
        }
        let mut unassigned = Vec::new();
        for site in 0..n {
            for k in 0..2 {
                let m = 2 * site + k;
                if cap[site] > 0 {
                    cap[site] -= 1;
                    t.add_maj(site, m);
                } else {
                    unassigned.push((site, m));
                }
            }
        }
        // Greedily assign remaining Majoranas to closest vertex with cap > 0
        for (site, m) in unassigned {
            let mut best_u = usize::MAX;
            let mut best_d = u16::MAX;
            for u in 0..n {
                if cap[u] > 0 {
                    let d = t.dist[site * n + u];
                    if d < best_d {
                        best_d = d;
                        best_u = u;
                    }
                }
            }
            cap[best_u] -= 1;
            t.add_maj(best_u, m);
        }
        t
    }

    /// 2D Hierarchical Recursive Partition Tree:
    /// Splits the L x L grid recursively (along longest axis, alternating) into 2 halves,
    /// building a spatial binary/quad backbone tree whose vertices live directly inside each sub-rectangle!
    pub fn init_hierarchical_2d(l: usize, rng: &mut Rng) -> Self {
        let n = l * l;
        let mut t = Self::new_empty(n);

        // Recursive spatial partitioning: returns (root_vertex_of_subrect, list_of_vertices)
        fn build_rect(
            t: &mut UnrootedTree,
            l: usize,
            r0: usize,
            r1: usize,
            c0: usize,
            c1: usize,
            rng: &mut Rng,
        ) -> usize {
            let h = r1 - r0;
            let w = c1 - c0;
            if h == 1 && w == 1 {
                return r0 * l + c0;
            }
            // Split along longer dimension (random tiebreak)
            let split_h = if h > w {
                true
            } else if w > h {
                false
            } else {
                rng.gen_usize(2) == 0
            };
            if split_h {
                let rm = r0 + h / 2;
                let u1 = build_rect(t, l, r0, rm, c0, c1, rng);
                let u2 = build_rect(t, l, rm, r1, c0, c1, rng);
                // Connect a vertex in rect1 near boundary with deg < 3 to a vertex in rect2 near boundary with deg < 3
                let best_pair = find_best_bridge(t, l, r0, rm, c0, c1, rm, r1, c0, c1, rng);
                t.add_edge(best_pair.0, best_pair.1);
                if rng.gen_usize(2) == 0 { u1 } else { u2 }
            } else {
                let cm = c0 + w / 2;
                let u1 = build_rect(t, l, r0, r1, c0, cm, rng);
                let u2 = build_rect(t, l, r0, r1, cm, c1, rng);
                let best_pair = find_best_bridge(t, l, r0, r1, c0, cm, r0, r1, cm, c1, rng);
                t.add_edge(best_pair.0, best_pair.1);
                if rng.gen_usize(2) == 0 { u1 } else { u2 }
            }
        }

        fn find_best_bridge(
            t: &UnrootedTree,
            l: usize,
            r0a: usize,
            r1a: usize,
            c0a: usize,
            c1a: usize,
            r0b: usize,
            r1b: usize,
            c0b: usize,
            c1b: usize,
            rng: &mut Rng,
        ) -> (usize, usize) {
            let mut cands_a = Vec::new();
            let mut cands_b = Vec::new();
            for r in r0a..r1a {
                for c in c0a..c1a {
                    let u = r * l + c;
                    if t.deg[u] < 4 {
                        cands_a.push((u, r as isize, c as isize));
                    }
                }
            }
            for r in r0b..r1b {
                for c in c0b..c1b {
                    let u = r * l + c;
                    if t.deg[u] < 4 {
                        cands_b.push((u, r as isize, c as isize));
                    }
                }
            }
            // Prefer centers of each subrectangle or boundary-adjacent vertices with low degree
            let mut best = (cands_a[0].0, cands_b[0].0);
            let mut best_score = i64::MAX;
            let ca_r = (r0a + r1a) as isize;
            let ca_c = (c0a + c1a) as isize;
            let cb_r = (r0b + r1b) as isize;
            let cb_c = (c0b + c1b) as isize;
            for &(ua, ra, ca) in &cands_a {
                for &(ub, rb, cb) in &cands_b {
                    let grid_d = (ra - rb).abs() + (ca - cb).abs();
                    let cent_a = (2 * ra + 1 - ca_r).abs() + (2 * ca + 1 - ca_c).abs();
                    let cent_b = (2 * rb + 1 - cb_r).abs() + (2 * cb + 1 - cb_c).abs();
                    let deg_pen = (t.deg[ua] as isize + t.deg[ub] as isize) * 2;
                    let noise = rng.gen_usize(3) as isize;
                    let sc = (grid_d * 3 + cent_a + cent_b + deg_pen + noise) as i64;
                    if sc < best_score {
                        best_score = sc;
                        best = (ua, ub);
                    }
                }
            }
            best
        }

        build_rect(&mut t, l, 0, l, 0, l, rng);
        t.recompute_dist();

        // Assign Majoranas greedily to nearest vertices
        let mut cap: Vec<usize> = (0..n).map(|u| 4 - t.deg[u] as usize).collect();
        let mut rem_slack = 2;
        while rem_slack > 0 {
            let u = rng.gen_usize(n);
            if cap[u] > 0 {
                cap[u] -= 1;
                rem_slack -= 1;
            }
        }
        let mut unassigned = Vec::new();
        for r in 0..l {
            for c in 0..l {
                let site = r * l + c;
                for k in 0..2 {
                    let m = single_maj_index(l, r, c, k);
                    if cap[site] > 0 {
                        cap[site] -= 1;
                        t.add_maj(site, m);
                    } else {
                        unassigned.push((site, m));
                    }
                }
            }
        }
        for (site, m) in unassigned {
            let mut best_u = usize::MAX;
            let mut best_d = u16::MAX;
            for u in 0..n {
                if cap[u] > 0 {
                    let d = t.dist[site * n + u];
                    if d < best_d {
                        best_d = d;
                        best_u = u;
                    }
                }
            }
            cap[best_u] -= 1;
            t.add_maj(best_u, m);
        }
        t
    }

    // ====================== FAST TOPOLOGY MOVES ======================

    /// Exact O(n) globally optimal SPR reconnection for deleting edge (a, b).
    /// Returns the best improving move: (delta, x_in_A, opt_maj_shift_A, y_in_B, opt_maj_shift_B).
    /// - If `opt_maj_shift_A = Some((m, dst))`: move `m` from `x` to `dst` in A (which has slack after cutting (a,b)).
    /// - Same for B.
    /// Wait: `delta` is the EXACT change in single-spin cost!
    pub fn best_spr_for_edge(
        &self,
        prob: &SingleSpinProblem,
        a: usize,
        b: usize,
    ) -> (i64, usize, Option<(usize, usize)>, usize, Option<(usize, usize)>) {
        let n = self.n;
        // Partition vertices into side A (side[u] = 0) and side B (side[u] = 1)
        let mut side = vec![0u8; n];
        let mut parent = vec![usize::MAX; n];
        let mut order_a = Vec::with_capacity(n);
        let mut order_b = Vec::with_capacity(n);

        // BFS/DFS on A starting at a (ignoring edge a-b)
        {
            let mut stack = vec![(a, b)];
            parent[a] = usize::MAX;
            while let Some((u, p)) = stack.pop() {
                side[u] = 0;
                order_a.push(u);
                for i in 0..self.deg[u] as usize {
                    let v = self.adj[u][i];
                    if v != p {
                        parent[v] = u;
                        stack.push((v, u));
                    }
                }
            }
        }
        // BFS/DFS on B starting at b (ignoring edge b-a)
        {
            let mut stack = vec![(b, a)];
            parent[b] = usize::MAX;
            while let Some((u, p)) = stack.pop() {
                side[u] = 1;
                order_b.push(u);
                for i in 0..self.deg[u] as usize {
                    let v = self.adj[u][i];
                    if v != p {
                        parent[v] = u;
                        stack.push((v, u));
                    }
                }
            }
        }

        // Compute crossing weight c[u] for every vertex u (sum of weights of edges crossing between A and B incident to u)
        let mut cross_w = vec![0i64; n];
        let mut total_cross = 0i64;
        for &(m1, m2, w) in &prob.edges {
            let u1 = self.pos[m1];
            let u2 = self.pos[m2];
            if side[u1] != side[u2] {
                let wi = w as i64;
                cross_w[u1] += wi;
                cross_w[u2] += wi;
                total_cross += wi;
            }
        }
        if total_cross == 0 {
            return (0, a, None, b, None);
        }

        // Rerooting DP on a subtree to get F[x] = sum_{u in sub} cross_w[u] * dist(u, x)
        let compute_f = |order: &[usize], root: usize| -> Vec<i64> {
            let mut sub_c = vec![0i64; n];
            let mut f = vec![0i64; n];
            let mut f_root = 0i64;
            let row = root * n;
            for &u in order {
                f_root += cross_w[u] * (self.dist[row + u] as i64);
                sub_c[u] = cross_w[u];
            }
            for &u in order.iter().rev() {
                let p = parent[u];
                if p != usize::MAX {
                    sub_c[p] += sub_c[u];
                }
            }
            f[root] = f_root;
            for &u in &order[1..] {
                let p = parent[u];
                f[u] = f[p] + (total_cross - 2 * sub_c[u]);
            }
            f
        };

        let fa = compute_f(&order_a, a);
        let fb = compute_f(&order_b, b);
        let old_fa = fa[a];
        let old_fb = fb[b];

        // Collect all nodes in A with slack after cutting (a,b) (i.e. a itself, plus any u in A with self.slack(u) >= 1)
        let mut slack_a = Vec::with_capacity(4);
        for &u in &order_a {
            if u == a || self.slack(u) >= 1 {
                slack_a.push(u);
            }
        }
        let mut slack_b = Vec::with_capacity(4);
        for &u in &order_b {
            if u == b || self.slack(u) >= 1 {
                slack_b.push(u);
            }
        }

        // Find best attachment x in A (either free slack, or shifting 1 Majorana m from x to a slack node dst in A)
        // Note: shifting m from x to dst in A changes BOTH:
        //   1) intra-A edges incident to m (independent of y in B!)
        //   2) crossing edges incident to m: they now attach at dst instead of x, so their dist to x changes by dist(dst, x)!
        // Wait: shifting m from x to dst changes crossing cost on side A by:
        //   cross_m * (dist(dst, x) - dist(x, x)) = cross_m * dist(dst, x)!
        // Let's double check! For a crossing edge (m, m2) with m2 in B:
        //   Before shift (attached at x): dist_A(x, x) = 0.
        //   After shift (m moved to dst, attached at x): dist_A(dst, x) = dist(dst, x)!
        //   And for intra-A edges (m, m2) with m2 in A:
        //   Delta = sum_{m2 in A} w * (dist(dst, pos[m2]) - dist(x, pos[m2]))!
        // BOTH terms are 100% INDEPENDENT of y in B!! Exact separation STILL HOLDS!!
        let best_side = |order: &[usize],
                         f: &[i64],
                         old_f: i64,
                         slack_nodes: &[usize],
                         my_side: u8|
         -> (i64, usize, Option<(usize, usize)>) {
            let mut best_delta = 0i64;
            let mut best_x = slack_nodes[0]; // default: original endpoint (a or b)
            let mut best_shift: Option<(usize, usize)> = None;
            // Make sure default endpoint is actually checked first
            for &x in order {
                let df_base = f[x] - old_f;
                let has_slack = slack_nodes.contains(&x);
                if has_slack {
                    if df_base < best_delta {
                        best_delta = df_base;
                        best_x = x;
                        best_shift = None;
                    }
                } else if self.cnt[x] > 0 {
                    // Only worth trying if df_base could plausibly beat best_delta
                    // (actually shifting a Majorana can even improve intra-side cost too, so check all!)
                    for i in 0..self.cnt[x] as usize {
                        let m = self.maj_at[x][i];
                        for &dst in slack_nodes {
                            let mut shift_delta = 0i64;
                            let rx = x * n;
                            let rd = dst * n;
                            let d_xd = self.dist[rx + dst] as i64;
                            for &(nb, w) in &prob.adj[m] {
                                let p = self.pos[nb];
                                if side[p] == my_side {
                                    shift_delta +=
                                        (w as i64) * (self.dist[rd + p] as i64 - self.dist[rx + p] as i64);
                                } else {
                                    // Crossing edge: m was at x (dist 0 to x), now at dst (dist d_xd to x)
                                    shift_delta += (w as i64) * d_xd;
                                }
                            }
                            let tot = df_base + shift_delta;
                            if tot < best_delta {
                                best_delta = tot;
                                best_x = x;
                                best_shift = Some((m, dst));
                            }
                        }
                    }
                }
            }
            (best_delta, best_x, best_shift)
        };

        let (da, best_x, shift_a) = best_side(&order_a, &fa, old_fa, &slack_a, 0);
        let (db, best_y, shift_b) = best_side(&order_b, &fb, old_fb, &slack_b, 1);

        // Make sure if we didn't improve on a side, we pick the original endpoint a (or b)
        let (da, best_x, shift_a) = if da < 0 {
            (da, best_x, shift_a)
        } else {
            (0, a, None)
        };
        let (db, best_y, shift_b) = if db < 0 {
            (db, best_y, shift_b)
        } else {
            (0, b, None)
        };

        (da + db, best_x, shift_a, best_y, shift_b)
    }

    pub fn apply_spr(
        &mut self,
        a: usize,
        b: usize,
        x: usize,
        shift_a: Option<(usize, usize)>,
        y: usize,
        shift_b: Option<(usize, usize)>,
    ) {
        self.remove_edge(a, b);
        if let Some((m, dst)) = shift_a {
            self.apply_move_maj(m, dst);
        }
        if let Some((m, dst)) = shift_b {
            self.apply_move_maj(m, dst);
        }
        self.add_edge(x, y);
        self.recompute_dist();
    }

    /// List all n-1 edges (u, v) with u < v.
    pub fn edges_list(&self) -> Vec<(usize, usize)> {
        let mut res = Vec::with_capacity(self.n - 1);
        for u in 0..self.n {
            for i in 0..self.deg[u] as usize {
                let v = self.adj[u][i];
                if u < v {
                    res.push((u, v));
                }
            }
        }
        res
    }

    /// Exact NNI move on edge (a, b): swap neighbor u (!= b) of a with neighbor v (!= a) of b.
    /// Degrees of ALL vertices are 100% preserved!
    pub fn apply_nni(&mut self, a: usize, b: usize, u: usize, v: usize) {
        self.remove_edge(a, u);
        self.remove_edge(b, v);
        self.add_edge(a, v);
        self.add_edge(b, u);
        self.recompute_dist();
    }

    /// Exact delta for NNI on edge (a, b) swapping subtree of u (neighbor of a) with subtree of v (neighbor of b):
    ///Wait: let's compute exact delta in O(n) via edge-crossing! Or even faster:
    /// Partition into 4 components: S_u (behind u), S_v (behind v), S_a (rest of a's side), S_b (rest of b's side).
    /// Distance between S_u and S_a increases by +1!
    /// Distance between S_u and S_b decreases by -1!
    /// Distance between S_v and S_b increases by +1!
    /// Distance between S_v and S_a decreases by -1!
    /// Distance between S_u and S_v is UNCHANGED! Distance between S_a and S_b is UNCHANGED!
    /// WAIT A SECOND! CHECK THAT!
    /// Before: S_u - a - b - S_v (and S_a attached to a, S_b attached to b):
    ///   - (S_u, S_a): goes through a (0 hops on a-b) -> After (S_u attached to b): goes through b-a (+1!)
    ///   - (S_u, S_b): goes through a-b (1 hop on a-b) -> After (S_u attached to b): goes through b (-1!)
    ///   - (S_v, S_b): goes through b (0 hops) -> After (S_v attached to a): goes through a-b (+1!)
    ///   - (S_v, S_a): goes through b-a (1 hop) -> After (S_v attached to a): goes through a (-1!)
    ///   - (S_u, S_v): goes through a-b (1 hop) -> After: still goes through b-a (1 hop, 0!)
    ///   - (S_a, S_b): goes through a-b (1 hop) -> After: still goes through a-b (1 hop, 0!)
    /// OH!! THAT'S EXACT AND TAKES ONLY ONE PASS OVER EDGES (or even faster over vertices in S_u and S_v)!!
    pub fn delta_nni(&self, prob: &SingleSpinProblem, a: usize, b: usize, u: usize, v: usize) -> i64 {
        let n = self.n;
        // Component labels: 0 = S_a, 1 = S_b, 2 = S_u, 3 = S_v
        let mut comp = vec![0u8; n];
        let mark = |start: usize, forbid: usize, label: u8, comp: &mut [u8]| {
            let mut stack = vec![(start, forbid)];
            while let Some((x, p)) = stack.pop() {
                comp[x] = label;
                for i in 0..self.deg[x] as usize {
                    let y = self.adj[x][i];
                    if y != p {
                        stack.push((y, x));
                    }
                }
            }
        };
        // First mark S_b (all of b's side), then overwrite S_u and S_v
        mark(b, a, 1, &mut comp);
        mark(u, a, 2, &mut comp);
        mark(v, b, 3, &mut comp);

        // Sum only over edges with at least one endpoint in S_u (2) or S_v (3)!
        let mut delta = 0i64;
        for &(m1, m2, w) in &prob.edges {
            let c1 = comp[self.pos[m1]];
            let c2 = comp[self.pos[m2]];
            if c1 == c2 {
                continue;
            }
            let (lo, hi) = if c1 < c2 { (c1, c2) } else { (c2, c1) };
            match (lo, hi) {
                (0, 2) | (1, 3) => delta += w as i64, // (S_a, S_u) or (S_b, S_v): +1
                (1, 2) | (0, 3) => delta -= w as i64, // (S_b, S_u) or (S_a, S_v): -1
                _ => {}
            }
        }
        delta
    }

    /// Bypass a degree-2 vertex `v` (connecting its two neighbors p, q) and splice `v` into edge (x, y)!
    /// Degrees of ALL vertices are 100% preserved!
    pub fn apply_splice_deg2(&mut self, v: usize, x: usize, y: usize) {
        debug_assert_eq!(self.deg[v], 2);
        let p = self.adj[v][0];
        let q = self.adj[v][1];
        debug_assert!(x != v && y != v);
        self.remove_edge(v, p);
        self.remove_edge(v, q);
        self.add_edge(p, q);
        self.remove_edge(x, y);
        self.add_edge(x, v);
        self.add_edge(v, y);
        self.recompute_dist();
    }

    /// Swap the entire Majorana sets of vertices u and v (must satisfy deg[u]+cnt[v]<=4 and deg[v]+cnt[u]<=4).
    pub fn delta_swap_vertices(&self, prob: &SingleSpinProblem, u: usize, v: usize) -> i64 {
        if u == v || self.deg[u] + self.cnt[v] > 4 || self.deg[v] + self.cnt[u] > 4 {
            return i64::MAX / 4;
        }
        let n = self.n;
        let ru = u * n;
        let rv = v * n;
        let mut delta = 0i64;
        for i in 0..self.cnt[u] as usize {
            let m = self.maj_at[u][i];
            for &(nb, w) in &prob.adj[m] {
                let p = self.pos[nb];
                if p != u && p != v {
                    delta += (w as i64) * (self.dist[rv + p] as i64 - self.dist[ru + p] as i64);
                }
            }
        }
        for i in 0..self.cnt[v] as usize {
            let m = self.maj_at[v][i];
            for &(nb, w) in &prob.adj[m] {
                let p = self.pos[nb];
                if p != u && p != v {
                    delta += (w as i64) * (self.dist[ru + p] as i64 - self.dist[rv + p] as i64);
                }
            }
        }
        // Notice: edges with both endpoints in {u, v}:
        // - Both at u -> both at v (dist 0 -> 0)
        // - Both at v -> both at u (dist 0 -> 0)
        // - One at u, one at v -> one at v, one at u (dist(u,v) -> dist(v,u), unchanged!)
        delta
    }

    pub fn apply_swap_vertices(&mut self, u: usize, v: usize) {
        if u == v {
            return;
        }
        let cu = self.cnt[u];
        let cv = self.cnt[v];
        let mu = self.maj_at[u];
        let mv = self.maj_at[v];
        self.cnt[u] = cv;
        self.maj_at[u] = mv;
        self.cnt[v] = cu;
        self.maj_at[v] = mu;
        for i in 0..cv as usize {
            self.pos[self.maj_at[u][i]] = u;
        }
        for i in 0..cu as usize {
            self.pos[self.maj_at[v][i]] = v;
        }
    }

    /// Best NON-TRIVIAL SPR reconnection for deleting edge (a, b) — allows delta >= 0 for Metropolis SA!
    /// Returns Option<(delta, x_in_A, shift_a, y_in_B, shift_b)> where (x, y) != (a, b).
    pub fn best_nontrivial_spr_for_edge(
        &self,
        prob: &SingleSpinProblem,
        a: usize,
        b: usize,
    ) -> Option<(i64, usize, Option<(usize, usize)>, usize, Option<(usize, usize)>)> {
        let n = self.n;
        let mut side = vec![0u8; n];
        let mut parent = vec![usize::MAX; n];
        let mut order_a = Vec::with_capacity(n);
        let mut order_b = Vec::with_capacity(n);

        {
            let mut stack = vec![(a, b)];
            parent[a] = usize::MAX;
            while let Some((u, p)) = stack.pop() {
                side[u] = 0;
                order_a.push(u);
                for i in 0..self.deg[u] as usize {
                    let v = self.adj[u][i];
                    if v != p {
                        parent[v] = u;
                        stack.push((v, u));
                    }
                }
            }
        }
        {
            let mut stack = vec![(b, a)];
            parent[b] = usize::MAX;
            while let Some((u, p)) = stack.pop() {
                side[u] = 1;
                order_b.push(u);
                for i in 0..self.deg[u] as usize {
                    let v = self.adj[u][i];
                    if v != p {
                        parent[v] = u;
                        stack.push((v, u));
                    }
                }
            }
        }

        let mut cross_w = vec![0i64; n];
        let mut total_cross = 0i64;
        for &(m1, m2, w) in &prob.edges {
            let u1 = self.pos[m1];
            let u2 = self.pos[m2];
            if side[u1] != side[u2] {
                let wi = w as i64;
                cross_w[u1] += wi;
                cross_w[u2] += wi;
                total_cross += wi;
            }
        }
        if total_cross == 0 {
            return None;
        }

        let compute_f = |order: &[usize], root: usize| -> Vec<i64> {
            let mut sub_c = vec![0i64; n];
            let mut f = vec![0i64; n];
            let mut f_root = 0i64;
            let row = root * n;
            for &u in order {
                f_root += cross_w[u] * (self.dist[row + u] as i64);
                sub_c[u] = cross_w[u];
            }
            for &u in order.iter().rev() {
                let p = parent[u];
                if p != usize::MAX {
                    sub_c[p] += sub_c[u];
                }
            }
            f[root] = f_root;
            for &u in &order[1..] {
                let p = parent[u];
                f[u] = f[p] + (total_cross - 2 * sub_c[u]);
            }
            f
        };

        let fa = compute_f(&order_a, a);
        let fb = compute_f(&order_b, b);
        let old_fa = fa[a];
        let old_fb = fb[b];

        let mut slack_a = Vec::with_capacity(4);
        for &u in &order_a {
            if u == a || self.slack(u) >= 1 {
                slack_a.push(u);
            }
        }
        let mut slack_b = Vec::with_capacity(4);
        for &u in &order_b {
            if u == b || self.slack(u) >= 1 {
                slack_b.push(u);
            }
        }

        let best_alt = |order: &[usize],
                        orig: usize,
                        f: &[i64],
                        old_f: i64,
                        slack_nodes: &[usize],
                        my_side: u8|
         -> Option<(i64, usize, Option<(usize, usize)>)> {
            let mut best: Option<(i64, usize, Option<(usize, usize)>)> = None;
            for &x in order {
                if x == orig {
                    continue;
                }
                let df_base = f[x] - old_f;
                if slack_nodes.contains(&x) {
                    if best.map_or(true, |b| df_base < b.0) {
                        best = Some((df_base, x, None));
                    }
                } else if self.cnt[x] > 0 {
                    for i in 0..self.cnt[x] as usize {
                        let m = self.maj_at[x][i];
                        for &dst in slack_nodes {
                            let mut shift_delta = 0i64;
                            let rx = x * n;
                            let rd = dst * n;
                            let d_xd = self.dist[rx + dst] as i64;
                            for &(nb, w) in &prob.adj[m] {
                                let p = self.pos[nb];
                                if side[p] == my_side {
                                    shift_delta += (w as i64)
                                        * (self.dist[rd + p] as i64 - self.dist[rx + p] as i64);
                                } else {
                                    shift_delta += (w as i64) * d_xd;
                                }
                            }
                            let tot = df_base + shift_delta;
                            if best.map_or(true, |b| tot < b.0) {
                                best = Some((tot, x, Some((m, dst))));
                            }
                        }
                    }
                }
            }
            best
        };

        let alt_a = best_alt(&order_a, a, &fa, old_fa, &slack_a, 0);
        let alt_b = best_alt(&order_b, b, &fb, old_fb, &slack_b, 1);

        let mut best_all: Option<(i64, usize, Option<(usize, usize)>, usize, Option<(usize, usize)>)> = None;
        if let Some((da, x, sa)) = alt_a {
            best_all = Some((da, x, sa, b, None));
        }
        if let Some((db, y, sb)) = alt_b {
            if best_all.map_or(true, |cur| db < cur.0) {
                best_all = Some((db, a, None, y, sb));
            }
        }
        if let (Some((da, x, sa)), Some((db, y, sb))) = (alt_a, alt_b) {
            if best_all.map_or(true, |cur| da + db < cur.0) {
                best_all = Some((da + db, x, sa, y, sb));
            }
        }
        best_all
    }

    /// Fast O(n + |E1|*depth) exact evaluation of splicing a degree-2 vertex `v` into EVERY non-incident edge (x, y).
    /// Returns (best_delta, best_x, best_y).
    pub fn best_splice_for_deg2(&self, prob: &SingleSpinProblem, v: usize) -> (i64, usize, usize) {
        debug_assert_eq!(self.deg[v], 2);
        let n = self.n;
        let p = self.adj[v][0];
        let q = self.adj[v][1];

        // Root the tree at v, compute parent, depth, side (0 for T_p, 1 for T_q), and order
        let mut parent = vec![usize::MAX; n];
        let mut depth = vec![0u16; n];
        let mut side = vec![2u8; n]; // 0 = T_p, 1 = T_q, 2 = v
        let mut order = Vec::with_capacity(n);

        parent[v] = usize::MAX;
        order.push(v);
        {
            let mut stack = vec![(p, v, 0u8), (q, v, 1u8)];
            while let Some((u, par, s)) = stack.pop() {
                parent[u] = par;
                depth[u] = depth[par] + 1;
                side[u] = s;
                order.push(u);
                for i in 0..self.deg[u] as usize {
                    let w = self.adj[u][i];
                    if w != par {
                        stack.push((w, u, s));
                    }
                }
            }
        }

        // Compute cut_excl_v[u] = cut weight of edge (u, parent[u]) ignoring edges incident to v!
        // Using simple path-climbing LCA (depth <= ~12 in balanced trees, tiny!).
        let mut diff = vec![0i64; n];
        for &(m1, m2, w) in &prob.edges {
            let mut u1 = self.pos[m1];
            let mut u2 = self.pos[m2];
            if u1 == v || u2 == v || u1 == u2 {
                continue;
            }
            let wi = w as i64;
            diff[u1] += wi;
            diff[u2] += wi;
            // Find LCA(u1, u2)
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
        // Accumulate bottom-up to get cut_excl_v[u] for every u != v
        for &u in order.iter().rev() {
            let par = parent[u];
            if par != usize::MAX {
                diff[par] += diff[u];
            }
        }
        let cut_vp = diff[p]; // equal to diff[q] because all crossing edges go through both (v,p) and (v,q)!

        // Pre-collect incident edges of Majoranas at v (at most 10 edges!)
        let mut v_inc: Vec<(usize, i64)> = Vec::with_capacity(12);
        for i in 0..self.cnt[v] as usize {
            let m = self.maj_at[v][i];
            for &(nb, w) in &prob.adj[m] {
                let u = self.pos[nb];
                if u != v {
                    v_inc.push((u, w as i64));
                }
            }
        }

        let mut best_d = 0i64;
        let mut best_xy = (0usize, 0usize);

        // Evaluate splicing v into every edge (y, x) where x = parent[y], y != v, x != v!
        let rv = v * n;
        for &y in &order {
            if y == v || y == p || y == q {
                continue;
            }
            let x = parent[y];
            let sy = side[y]; // 0 if in T_p, 1 if in T_q
            let near_root = if sy == 0 { p } else { q };

            let mut d = diff[y] - cut_vp;
            let rx = x * n;
            let ry = y * n;
            let d_x_near = self.dist[rx + near_root] as i64;

            for &(u, w) in &v_inc {
                let old_d = self.dist[rv + u] as i64;
                let new_d = if side[u] == sy {
                    let dxu = self.dist[rx + u] as i64;
                    let dyu = self.dist[ry + u] as i64;
                    dxu.min(dyu) + 1
                } else {
                    old_d + d_x_near + 1
                };
                d += w * (new_d - old_d);
            }

            if d < best_d {
                best_d = d;
                best_xy = (x, y);
            }
        }

        (best_d, best_xy.0, best_xy.1)
    }

    pub fn print_diagnostics(&self, prob: &SingleSpinProblem, label: &str) {
        let mut deg_hist = [0usize; 5];
        let mut cnt_hist = [0usize; 5];
        for u in 0..self.n {
            deg_hist[self.deg[u] as usize] += 1;
            cnt_hist[self.cnt[u] as usize] += 1;
        }
        let mut paired_sites = 0usize;
        let mut num_cost = 0i64;
        let mut hop_cost = 0i64;
        let mut hop_cnt = 0i64;
        let mut max_hop = 0i64;
        for &(m1, m2, w) in &prob.edges {
            let wt = self.dist_uv(self.pos[m1], self.pos[m2]) + 1;
            if w == 2 {
                num_cost += 2 * wt;
                if self.pos[m1] == self.pos[m2] {
                    paired_sites += 1;
                }
            } else {
                hop_cost += wt;
                hop_cnt += 1;
                if wt > max_hop {
                    max_hop = wt;
                }
            }
        }
        let mut diam = 0u16;
        for &d in &self.dist {
            if d > diam {
                diam = d;
            }
        }
        println!(
            "[DIAG {}] single={} (2x={}) | deg1..4={:?} cnt0..3={:?} | paired={}/{} | num(2x)={} hop={} (avg={:.3}, max={}) | diam={}",
            label,
            num_cost + hop_cost,
            2 * (num_cost + hop_cost),
            &deg_hist[1..5],
            &cnt_hist[0..4],
            paired_sites,
            prob.n_sites,
            num_cost,
            hop_cost,
            hop_cost as f64 / hop_cnt as f64,
            max_hop,
            diam
        );
    }

    pub fn save_tre<P: AsRef<Path>>(&self, path: P) -> std::io::Result<()> {
        let mut f = fs::File::create(path)?;
        writeln!(f, "{}", self.n)?;
        for (u, v) in self.edges_list() {
            writeln!(f, "{} {}", u, v)?;
        }
        for m in 0..self.n_maj {
            writeln!(f, "{}", self.pos[m])?;
        }
        Ok(())
    }

    pub fn load_tre<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
        let mut lines = text.lines().map(|s| s.trim()).filter(|s| !s.is_empty());
        let n: usize = lines
            .next()
            .ok_or("empty tree file")?
            .parse()
            .map_err(|_| "bad n")?;
        let mut t = Self::new_empty(n);
        for _ in 0..(n - 1) {
            let line = lines.next().ok_or("missing edge")?;
            let mut it = line.split_whitespace();
            let u: usize = it.next().ok_or("u")?.parse().map_err(|_| "bad u")?;
            let v: usize = it.next().ok_or("v")?.parse().map_err(|_| "bad v")?;
            t.add_edge(u, v);
        }
        for m in 0..(2 * n) {
            let u: usize = lines
                .next()
                .ok_or("missing pos")?
                .parse()
                .map_err(|_| "bad pos")?;
            t.add_maj(u, m);
        }
        t.recompute_dist();
        t.verify_invariants()?;
        Ok(t)
    }

    /// Tiled 4x4 Hierarchical Tree Initializer (for L divisible by 4: L=8, L=16):
    /// Tiles (L/4) x (L/4) copies of an optimized 4x4 patch tree `patch4` (16 vertices each),
    /// orienting each patch by random/boundary-aligned rotations & reflections, and connects
    /// the patches into a single valid unrooted degree-4 tree along a macro-tree on (L/4)x(L/4)!
    pub fn init_tiled_4x4(l: usize, patch4: &UnrootedTree, rng: &mut Rng) -> Self {
        assert_eq!(l % 4, 0);
        assert_eq!(patch4.n, 16);
        let g = l / 4; // 2 for L=8, 4 for L=16
        let n = l * l;
        let mut t = Self::new_empty(n);

        // Place each (pr, pc) patch with random dihedral symmetry (rotation/flip of the 4x4 block)
        for pr in 0..g {
            for pc in 0..g {
                let p_idx = pr * g + pc;
                let v_off = p_idx * 16;
                // Copy internal edges of patch4
                for u in 0..16 {
                    for i in 0..patch4.deg[u] as usize {
                        let v = patch4.adj[u][i];
                        if u < v {
                            t.add_edge(v_off + u, v_off + v);
                        }
                    }
                }
                let rot = rng.gen_usize(4);
                let flip = rng.gen_usize(2) == 1;
                for r4 in 0..4 {
                    for c4 in 0..4 {
                        // Transform (r4, c4) by dihedral symmetry
                        let (mut tr, mut tc) = (r4, c4);
                        if flip {
                            tc = 3 - tc;
                        }
                        for _ in 0..rot {
                            let nr = tc;
                            let nc = 3 - tr;
                            tr = nr;
                            tc = nc;
                        }
                        let global_r = pr * 4 + tr;
                        let global_c = pc * 4 + tc;
                        let local_site = r4 * 4 + c4;
                        for k in 0..2 {
                            let local_m = 2 * local_site + k;
                            let global_m = single_maj_index(l, global_r, global_c, k);
                            let local_u = patch4.pos[local_m];
                            t.add_maj(v_off + local_u, global_m);
                        }
                    }
                }
            }
        }

        // Build a macro-tree on the g x g patches!
        // Note: each 4x4 patch has 2 slack units!
        // If we connect the g x g patches using a snake/Hamiltonian path (max macro-deg 2!),
        // every patch needs at most 2 macro-edges, which ALWAYS fits in its 2 slack units with 2 slack left over!
        let mut macro_order = Vec::with_capacity(g * g);
        for pr in 0..g {
            if pr % 2 == 0 {
                for pc in 0..g {
                    macro_order.push(pr * g + pc);
                }
            } else {
                for pc in (0..g).rev() {
                    macro_order.push(pr * g + pc);
                }
            }
        }
        // Optionally build a branching macro-tree if rng chooses (using a deg<=2 check or shifting 1 maj if needed)
        for i in 0..(macro_order.len() - 1) {
            let p1 = macro_order[i];
            let p2 = macro_order[i + 1];
            let off1 = p1 * 16;
            let off2 = p2 * 16;
            // Pick slack vertex in p1 closest (by avg grid coords of its Majoranas) to p2's boundary!
            let p1_r = (p1 / g) as isize * 4 + 2;
            let p1_c = (p1 % g) as isize * 4 + 2;
            let p2_r = (p2 / g) as isize * 4 + 2;
            let p2_c = (p2 % g) as isize * 4 + 2;
            let pick_best_slack = |t: &UnrootedTree, off: usize, target_r: isize, target_c: isize| -> usize {
                let mut best_u = off;
                let mut best_sc = i64::MAX;
                for u in off..(off + 16) {
                    if t.slack(u) >= 1 {
                        let mut sc = 0i64;
                        if t.cnt[u] > 0 {
                            for j in 0..t.cnt[u] as usize {
                                let s = t.maj_at[u][j] >> 1;
                                let sr = (s / l) as isize;
                                let sc_col = (s % l) as isize;
                                sc += ((sr - target_r).abs() + (sc_col - target_c).abs()) as i64;
                            }
                            sc = sc * 10 / (t.cnt[u] as i64);
                        }
                        if sc < best_sc {
                            best_sc = sc;
                            best_u = u;
                        }
                    }
                }
                best_u
            };
            let u1 = pick_best_slack(&t, off1, p2_r, p2_c);
            let u2 = pick_best_slack(&t, off2, p1_r, p1_c);
            t.add_edge(u1, u2);
        }

        t.recompute_dist();
        t
    }

    /// Perimeter-Spine + Interior-Tree Hybrid Initializer (exploits Theorem 4: extending a 1D perimeter spine
    /// of paired deg-2 vertices cuts num+hub by -4 per spine vertex while keeping hopping cuts low!).
    pub fn init_perimeter_spine(l: usize, spine_len: usize, rng: &mut Rng) -> Self {
        let n = l * l;
        let mut t = Self::new_empty(n);

        // Spiral order from outer perimeter inward!
        let mut spiral = Vec::with_capacity(n);
        let (mut r0, mut r1, mut c0, mut c1) = (0usize, l, 0usize, l);
        while r0 < r1 && c0 < c1 {
            for c in c0..c1 {
                spiral.push(r0 * l + c);
            }
            r0 += 1;
            for r in r0..r1 {
                spiral.push(r * l + (c1 - 1));
            }
            if c1 > c0 {
                c1 -= 1;
            }
            if r0 < r1 {
                for c in (c0..c1).rev() {
                    spiral.push((r1 - 1) * l + c);
                }
                r1 -= 1;
            }
            if c0 < c1 {
                for r in (r0..r1).rev() {
                    spiral.push(r * l + c0);
                }
                c0 += 1;
            }
        }
        debug_assert_eq!(spiral.len(), n);

        let s_len = spine_len.min(n - 1).max(2);
        // Build a 1D path for vertices 0..s_len
        for i in 0..(s_len - 1) {
            t.add_edge(i, i + 1);
        }
        // Attach remaining interior vertices s_len..n as a balanced ternary/binary subtree rooted at s_len-1
        let rem = n - s_len;
        if rem > 0 {
            let attach_at = s_len - 1;
            t.add_edge(attach_at, s_len);
            let arity = if rng.gen_usize(2) == 0 { 2 } else { 3 };
            for idx in 0..rem {
                let u = s_len + idx;
                for k in 1..=arity {
                    let c_idx = arity * idx + k;
                    if c_idx < rem {
                        t.add_edge(u, s_len + c_idx);
                    }
                }
            }
        }
        t.recompute_dist();

        // Assign first s_len sites (paired!) along the spine 0..s_len (except last vertex if deg>2)
        let mut cap: Vec<usize> = (0..n).map(|u| 4 - t.deg[u] as usize).collect();
        // Reserve 2 slack: 1 at vertex 0 (spine tip), 1 at another vertex with cap >= 1
        cap[0] -= 1;
        let mut slack_rem = 1;
        for u in (0..n).rev() {
            if slack_rem > 0 && cap[u] > 0 {
                cap[u] -= 1;
                slack_rem -= 1;
            }
        }

        let mut slots = Vec::with_capacity(2 * n);
        for u in 0..n {
            for _ in 0..cap[u] {
                slots.push(u);
            }
        }
        debug_assert_eq!(slots.len(), 2 * n);

        for (i, &site) in spiral.iter().enumerate() {
            t.add_maj(slots[2 * i], 2 * site);
            t.add_maj(slots[2 * i + 1], 2 * site + 1);
        }
        t
    }

    /// Reconstruct exact UnrootedTree from any single-spin ternary-tree PauliEncoding!
    /// Returns Err if the PauliEncoding is not a ternary tree.
    pub fn from_pauli_ternary_tree(enc: &PauliEncoding) -> Result<Self, String> {
        let n = enc.n_qubits;
        let m_tot = enc.n_maj;
        // Count how many Majoranas act non-trivially on each qubit q
        let mut supp_cnt = vec![0usize; n];
        for q in 0..n {
            for m in 0..m_tot {
                if enc.get_pauli(m, q) != 0 {
                    supp_cnt[q] += 1;
                }
            }
        }
        let mut t = Self::new_empty(n);
        // For each Majorana m, its vertex pos[m] is the qubit in P_m with minimum supp_cnt[q]!
        let mut maj_on_q: Vec<Vec<usize>> = vec![Vec::new(); n];
        for m in 0..m_tot {
            let mut best_q = usize::MAX;
            let mut best_cnt = usize::MAX;
            for q in 0..n {
                if enc.get_pauli(m, q) != 0 {
                    maj_on_q[q].push(m);
                    if supp_cnt[q] < best_cnt {
                        best_cnt = supp_cnt[q];
                        best_q = q;
                    }
                }
            }
            if best_q == usize::MAX {
                return Err(format!("Identity Majorana {}", m));
            }
            t.add_maj(best_q, m);
        }
        // For each qubit q, find its parent = the qubit p appearing in ALL Majoranas of maj_on_q[q]
        // with smallest supp_cnt[p] > supp_cnt[q] (or equal if ties broken by index)!
        // Specifically, order qubits by (-supp_cnt[q], q) so ancestors strictly precede descendants.
        let mut rank = vec![0usize; n];
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| supp_cnt[b].cmp(&supp_cnt[a]).then(a.cmp(&b)));
        for (idx, &q) in order.iter().enumerate() {
            rank[q] = idx;
        }
        let mut edge_cnt = 0usize;
        for &q in &order[1..] {
            if maj_on_q[q].is_empty() {
                return Err(format!("Qubit {} has empty support", q));
            }
            let sample_m = maj_on_q[q][0];
            let mut best_p = usize::MAX;
            let mut best_rank = 0usize;
            for p in 0..n {
                if p != q && rank[p] < rank[q] && enc.get_pauli(sample_m, p) != 0 {
                    if best_p == usize::MAX || rank[p] > best_rank {
                        best_rank = rank[p];
                        best_p = p;
                    }
                }
            }
            if best_p == usize::MAX {
                return Err(format!("Could not find parent for qubit {}", q));
            }
            if t.deg[q] >= 4 || t.deg[best_p] >= 4 {
                return Err("Degree > 4: not a ternary tree".to_string());
            }
            t.add_edge(best_p, q);
            edge_cnt += 1;
        }
        if edge_cnt != n - 1 {
            return Err("Not a tree".to_string());
        }
        t.recompute_dist();
        t.verify_invariants()?;
        Ok(t)
    }

    /// Exact delta for NON-LOCAL SUBTREE SWAP:
    /// Cut edge (a1, b1) (with subtree S1 behind b1 away from a2) and edge (a2, b2) (with S2 behind b2 away from a1).
    /// Reconnect (a1, b2) and (a2, b1)!
    /// Preserves degrees of ALL vertices 100%!
    /// Precondition: dist(a1, a2) < dist(b1, a2) && dist(a2, a1) < dist(b2, a1) && a1 != a2.
    pub fn delta_subtree_swap(
        &self,
        prob: &SingleSpinProblem,
        a1: usize,
        b1: usize,
        a2: usize,
        b2: usize,
    ) -> i64 {
        let n = self.n;
        let mut comp = vec![0u8; n]; // 0 = outside, 1 = S1, 2 = S2
        let mark = |start: usize, forbid: usize, label: u8, comp: &mut [u8]| {
            let mut stack = vec![(start, forbid)];
            while let Some((x, p)) = stack.pop() {
                comp[x] = label;
                for i in 0..self.deg[x] as usize {
                    let y = self.adj[x][i];
                    if y != p {
                        stack.push((y, x));
                    }
                }
            }
        };
        mark(b1, a1, 1, &mut comp);
        mark(b2, a2, 2, &mut comp);

        let ra1 = a1 * n;
        let ra2 = a2 * n;
        let mut delta = 0i64;
        for &(m1, m2, w) in &prob.edges {
            let u1 = self.pos[m1];
            let u2 = self.pos[m2];
            let c1 = comp[u1];
            let c2 = comp[u2];
            if c1 == c2 {
                continue;
            }
            if c1 == 1 && c2 == 0 {
                delta += (w as i64) * (self.dist[ra2 + u2] as i64 - self.dist[ra1 + u2] as i64);
            } else if c2 == 1 && c1 == 0 {
                delta += (w as i64) * (self.dist[ra2 + u1] as i64 - self.dist[ra1 + u1] as i64);
            } else if c1 == 2 && c2 == 0 {
                delta += (w as i64) * (self.dist[ra1 + u2] as i64 - self.dist[ra2 + u2] as i64);
            } else if c2 == 2 && c1 == 0 {
                delta += (w as i64) * (self.dist[ra1 + u1] as i64 - self.dist[ra2 + u1] as i64);
            }
            // Note: (1, 2) or (2, 1) has ZERO distance change!
        }
        delta
    }

    pub fn apply_subtree_swap(&mut self, a1: usize, b1: usize, a2: usize, b2: usize) {
        self.remove_edge(a1, b1);
        self.remove_edge(a2, b2);
        self.add_edge(a1, b2);
        self.add_edge(a2, b1);
        self.recompute_dist();
    }

    /// Tiled 8x8 -> 16x16 Hierarchical Quadrant Tree:
    /// Tiles 4 copies of an optimal 8x8 tree (`patch8`, e.g. single=1054 -> 4*1054 = 4216!)
    /// into a 16x16 tree (only 32 inter-quadrant bonds = 64 hopping terms!), testing
    /// optimal dihedral orientations & seam connections (using either slack vertices OR
    /// shifting 1 Majorana to free a seam-midpoint attachment port!).
    pub fn init_tiled_8x8(patch8: &UnrootedTree, prob16: &SingleSpinProblem, rng: &mut Rng) -> Self {
        assert_eq!(patch8.n, 64);
        assert_eq!(prob16.l, 16);

        let build_one = |rots: [usize; 4], flips: [bool; 4], macro_edges: [(usize, usize); 3]| -> UnrootedTree {
            let mut t = Self::new_empty(256);
            for p_idx in 0..4 {
                let pr = p_idx / 2;
                let pc = p_idx % 2;
                let v_off = p_idx * 64;
                for u in 0..64 {
                    for i in 0..patch8.deg[u] as usize {
                        let v = patch8.adj[u][i];
                        if u < v {
                            t.add_edge(v_off + u, v_off + v);
                        }
                    }
                }
                let rot = rots[p_idx];
                let flip = flips[p_idx];
                for r8 in 0..8 {
                    for c8 in 0..8 {
                        let (mut tr, mut tc) = (r8, c8);
                        if flip {
                            tc = 7 - tc;
                        }
                        for _ in 0..rot {
                            let nr = tc;
                            let nc = 7 - tr;
                            tr = nr;
                            tc = nc;
                        }
                        let gr = pr * 8 + tr;
                        let gc = pc * 8 + tc;
                        let ls = r8 * 8 + c8;
                        for k in 0..2 {
                            let lm = 2 * ls + k;
                            let gm = single_maj_index(16, gr, gc, k);
                            t.add_maj(v_off + patch8.pos[lm], gm);
                        }
                    }
                }
            }
            // Connect the 3 macro-edges! Each patch starts with 2 slack units.
            // For each macro-edge (p1, p2), pick the slack vertex in p1 closest to the shared seam with p2
            // (or if connecting at the center seam, pick the slack vertex closest to the seam midpoint!).
            for &(p1, p2) in &macro_edges {
                let off1 = p1 * 64;
                let off2 = p2 * 64;
                // Midpoint of shared seam between p1 and p2
                let r1 = (p1 / 2) as isize * 8 + 4;
                let c1 = (p1 % 2) as isize * 8 + 4;
                let r2 = (p2 / 2) as isize * 8 + 4;
                let c2 = (p2 % 2) as isize * 8 + 4;
                let seam_r = (r1 + r2) / 2;
                let seam_c = (c1 + c2) / 2;
                let best_slack = |t: &UnrootedTree, off: usize| -> usize {
                    let mut bu = off;
                    let mut bsc = i64::MAX;
                    for u in off..(off + 64) {
                        if t.slack(u) >= 1 {
                            let mut sc = 0i64;
                            if t.cnt[u] > 0 {
                                for j in 0..t.cnt[u] as usize {
                                    let s = t.maj_at[u][j] >> 1;
                                    let sr = (s / 16) as isize;
                                    let sc_c = (s % 16) as isize;
                                    sc += ((sr - seam_r).abs() + (sc_c - seam_c).abs()) as i64;
                                }
                                sc = sc * 10 / (t.cnt[u] as i64);
                            }
                            if sc < bsc {
                                bsc = sc;
                                bu = u;
                            }
                        }
                    }
                    bu
                };
                let u1 = best_slack(&t, off1);
                let u2 = best_slack(&t, off2);
                t.add_edge(u1, u2);
            }
            t.recompute_dist();
            t
        };

        // Try 64 random dihedral combos + all 4 macro-path shapes, keep the best one!
        let macro_shapes: [[(usize, usize); 3]; 4] = [
            [(0, 1), (1, 3), (3, 2)],
            [(0, 2), (2, 3), (3, 1)],
            [(1, 0), (0, 2), (2, 3)],
            [(2, 0), (0, 1), (1, 3)],
        ];
        let mut best_t = build_one([0, 0, 0, 0], [false; 4], macro_shapes[0]);
        let mut best_c = best_t.single_spin_cost(prob16);
        for trial in 0..64 {
            let rots = [
                rng.gen_usize(4),
                rng.gen_usize(4),
                rng.gen_usize(4),
                rng.gen_usize(4),
            ];
            let flips = [
                rng.gen_usize(2) == 1,
                rng.gen_usize(2) == 1,
                rng.gen_usize(2) == 1,
                rng.gen_usize(2) == 1,
            ];
            let cand = build_one(rots, flips, macro_shapes[trial % 4]);
            let c = cand.single_spin_cost(prob16);
            if c < best_c {
                best_c = c;
                best_t = cand;
            }
        }
        best_t
    }
}
