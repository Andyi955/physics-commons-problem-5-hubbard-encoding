// Independent zero-dependency Rust verifier & exact 4-corner + boundary-budget
// laminar-DP ternary-tree lower bound solver for L = 2, 3, 4, 8, 16!
use std::time::Instant;

fn grid_min_edge_boundary(l: usize, k: usize) -> i32 {
    let n = l * l;
    let k = k.min(n - k);
    if k == 0 {
        return 0;
    }
    let mut best = if k % l == 0 { l } else { l + 1 };
    for a in 1..l {
        let b = (k + a - 1) / a;
        if b < l && a + b < best {
            best = a + b;
        }
    }
    best as i32
}

fn compute_budget_psi(l: usize) -> Vec<Vec<i32>> {
    let n = l * l;
    let bmax = 8 * l;
    let phi: Vec<i32> = (0..=n).map(|k| grid_min_edge_boundary(l, k)).collect();
    let mut psi_plain = vec![0i32; 2 * n + 1];
    for m in 0..=2 * n {
        let mut best = i32::MAX / 2;
        let lo = m.saturating_sub(n);
        let hi = m.min(n);
        for m1 in lo..=hi {
            let m2 = m - m1;
            let val = phi[m1] + phi[m2] + 2 * (m1 as i32 - m2 as i32).abs();
            if val < best {
                best = val;
            }
        }
        psi_plain[m] = best;
    }
    let mut int_phi = vec![0i32; n + 1];
    for k in 1..=n {
        let s = (2.0 * (k as f64).sqrt()).ceil() as i32;
        int_phi[k] = 2 * s;
    }
    let mut int_psi = vec![0i32; 2 * n + 1];
    for m in 0..=2 * n {
        let mut best = i32::MAX / 2;
        let lo = m.saturating_sub(n);
        let hi = m.min(n);
        for m1 in lo..=hi {
            let m2 = m - m1;
            let val = int_phi[m1] + int_phi[m2] + 2 * (m1 as i32 - m2 as i32).abs();
            if val < best {
                best = val;
            }
        }
        int_psi[m] = best;
    }
    let mut psi_b = vec![vec![0i32; bmax + 1]; 2 * n + 1];
    for m in 0..=2 * n {
        for b in 0..=bmax {
            let s1 = int_psi[m] - b as i32;
            let s2 = int_psi[2 * n - m] - (bmax - b) as i32;
            psi_b[m][b] = psi_plain[m].max(s1.max(s2));
        }
    }
    psi_b
}

fn exact_corner_budget_dp(l: usize) -> (i32, i32, f64) {
    let t0 = Instant::now();
    let n = l * l;
    let bmax = 8 * l;
    let bw = bmax + 1;
    let rmax = 8usize;
    let rw = rmax + 1;
    let stride = rw * bw;
    let inf: i32 = 100_000_000;

    let psi_b = compute_budget_psi(l);

    let mut dp0 = vec![inf; (n + 1) * stride];
    let mut dp1 = vec![inf; (n + 1) * stride];
    let mut c0 = vec![inf; (n + 1) * stride];
    let mut c1 = vec![inf; (n + 1) * stride];
    let mut pair0 = vec![inf; (n + 1) * stride];

    // Base s = 0
    c0[0 * bw + 0] = 0; // interior Majorana (r=0, b=0)
    c0[0 * bw + 1] = 0; // edge Majorana (r=0, b=1)
    c0[1 * bw + 2] = 0; // corner Majorana (r=1, b=2)
    c1[0 * bw + 0] = 0; // vacuum leaf (r=0, b=0)

    // Track per-k active (r, b) lists for sparse min-plus convolution!
    let mut act_c0: Vec<Vec<(usize, usize, i32)>> = vec![Vec::new(); n + 1];
    let mut act_c1: Vec<Vec<(usize, usize, i32)>> = vec![Vec::new(); n + 1];
    act_c0[0] = vec![(0, 0, 0), (0, 1, 0), (1, 2, 0)];
    act_c1[0] = vec![(0, 0, 0)];

    #[inline(always)]
    fn min_conv_sparse(
        u_act: &[(usize, usize, i32)],
        v: &[i32],
        out: &mut [i32],
        rw: usize,
        bw: usize,
    ) {
        for &(ri, bi, uval) in u_act {
            let max_dr = rw - ri;
            let max_db = bw - bi;
            for dr in 0..max_dr {
                let v_row = &v[dr * bw..dr * bw + max_db];
                let o_row = &mut out[(ri + dr) * bw + bi..(ri + dr) * bw + bw];
                for db in 0..max_db {
                    let cand = uval + v_row[db];
                    if cand < o_row[db] {
                        o_row[db] = cand;
                    }
                }
            }
        }
    }

    // pair0[0] = conv(c0[0], c0[0])
    min_conv_sparse(&act_c0[0], &c0[0..stride], &mut pair0[0..stride], rw, bw);

    let mut best_root = inf;
    for k in 1..=n {
        let rem = k - 1;
        if k == n {
            for a in 0..=rem {
                let p_slice = &pair0[(rem - a) * stride..(rem - a + 1) * stride];
                for &(ri, bi, uval) in &act_c1[a] {
                    let r2 = rmax - ri;
                    let b2 = bmax - bi;
                    let cand = uval + p_slice[r2 * bw + b2];
                    if cand < best_root {
                        best_root = cand;
                    }
                }
            }
            break;
        }

        let dp0_k = &mut dp0[k * stride..(k + 1) * stride];
        let dp1_k = &mut dp1[k * stride..(k + 1) * stride];
        for a in 0..=rem {
            let p_slice = &pair0[(rem - a) * stride..(rem - a + 1) * stride];
            min_conv_sparse(&act_c0[a], p_slice, dp0_k, rw, bw);
            min_conv_sparse(&act_c1[a], p_slice, dp1_k, rw, bw);
        }

        // Build c0[k], c1[k] and active lists
        let m0 = 2 * k + 1;
        let m1 = 2 * k;
        let c0_k = &mut c0[k * stride..(k + 1) * stride];
        let c1_k = &mut c1[k * stride..(k + 1) * stride];
        let mut a0 = Vec::new();
        let mut a1 = Vec::new();
        for r in 0..rw {
            for b in 0..bw {
                let idx = r * bw + b;
                if dp0_k[idx] < inf {
                    let val = dp0_k[idx] + psi_b[m0][b];
                    c0_k[idx] = val;
                    a0.push((r, b, val));
                }
                if dp1_k[idx] < inf {
                    let val = dp1_k[idx] + psi_b[m1][b];
                    c1_k[idx] = val;
                    a1.push((r, b, val));
                }
            }
        }
        act_c0[k] = a0;
        act_c1[k] = a1;

        // Compute pair0[k]
        let p_k = &mut pair0[k * stride..(k + 1) * stride];
        for a in 0..=(k / 2) {
            let v_slice = &c0[(k - a) * stride..(k - a + 1) * stride];
            min_conv_sparse(&act_c0[a], v_slice, p_k, rw, bw);
        }
    }

    let base = (6 * n - 4 * l) as i32;
    (2 * (base + best_root), best_root, t0.elapsed().as_secs_f64())
}

fn main() {
    println!("=== INDEPENDENT RUST EXACT (4-CORNER + BOUNDARY-BUDGET) LAMINAR-DP LOWER BOUNDS ===");
    for &l in &[2usize, 3, 4, 8, 16] {
        let (lb, cut, dt) = exact_corner_budget_dp(l);
        println!("  L={:2}: EXACT 4-Corner+Budget Tree LB = {:5} (1-spin DP cut = {:4}, {:.3}s)", l, lb, cut, dt);
    }
}
