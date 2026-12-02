mod clifford;
mod opt_coupled;
mod opt_single;
mod problem;
mod rng;
mod tree;

use std::env;
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicI64, Ordering},
};

use clifford::CliffordEngine;
use problem::{PauliEncoding, SingleSpinProblem};
use rng::Rng;
use tree::UnrootedTree;

fn run_tests() {
    println!("=== Running Exact Verification Tests ===");
    for &(l, expected_jw) in &[(8usize, 2720i64), (16usize, 19264i64)] {
        let jw = PauliEncoding::jw_full(l);
        jw.verify_valid().expect("JW must be valid");
        let cost = jw.full_cost(l);
        println!("L={}: JW full_cost = {} (expected {})", l, cost, expected_jw);
        assert_eq!(cost, expected_jw);

        // Check single-spin JW tree -> Pauli -> glue -> full_cost
        let prob = SingleSpinProblem::new(l);
        let t_jw = UnrootedTree::init_jw_row_major(l);
        t_jw.verify_invariants().expect("t_jw invariants");
        let c_tree = t_jw.single_spin_cost(&prob);
        let p1 = t_jw.to_pauli_encoding(None);
        p1.verify_valid().expect("p1 valid");
        let c_pauli = p1.single_spin_cost(&prob);
        assert_eq!(c_tree, c_pauli, "Tree cost must match Pauli single-spin cost");
        let full = PauliEncoding::glue_spin_separated(l, &p1, &p1);
        full.verify_valid().expect("Glued JW must be valid");
        let c_full = full.full_cost(l);
        println!(
            "L={}: Tree JW single={} (2x={}), Pauli full_cost={}",
            l,
            c_tree,
            2 * c_tree,
            c_full
        );
        assert_eq!(c_full, expected_jw);
        assert_eq!(c_full, 2 * c_tree);
    }

    // Test diverse initializers + local_polish + CliffordEngine exactness on L=8
    let l = 8usize;
    let prob = SingleSpinProblem::new(l);
    let mut rng = Rng::new(42);
    for idx in 0..7 {
        let mut t = opt_single::make_diverse_init(l, idx, &mut rng);
        t.verify_invariants().expect("init invariants");
        let c0 = t.single_spin_cost(&prob);
        // Verify best_splice_for_deg2 exactness!
        for v in 0..t.n {
            if t.deg[v] == 2 {
                let (d, x, y) = t.best_splice_for_deg2(&prob, v);
                if d < 0 {
                    let mut t2 = t.clone();
                    t2.apply_splice_deg2(v, x, y);
                    let exact_d = t2.single_spin_cost(&prob) - c0;
                    assert_eq!(d, exact_d, "best_splice_for_deg2 delta mismatch!");
                }
                break;
            }
        }
        let c1 = opt_single::local_polish(&mut t, &prob, true);
        t.verify_invariants().expect("polished invariants");
        let p1 = t.to_pauli_encoding(Some(&mut rng));
        p1.verify_valid().expect("polished Pauli valid");
        assert_eq!(c1, p1.single_spin_cost(&prob));

        let mut eng = CliffordEngine::new_single_spin(p1.clone(), &prob);
        assert_eq!(eng.total_cost, c1, "CliffordEngine init cost mismatch");
        // Verify eval_3q, eval_swap_maj_single, eval_4maj_single exactness!
        {
            let mut e_test = eng.clone();
            let d3 = e_test.eval_3q(0, 1, 2, 0, 1, 2);
            e_test.apply_3q(0, 1, 2, 0, 1, 2);
            e_test.enc.verify_valid().expect("3q valid");
            assert_eq!(e_test.total_cost, c1 + d3);
            assert_eq!(e_test.total_cost, e_test.enc.single_spin_cost(&prob));

            let ds = e_test.eval_swap_maj_single(0, 5);
            let prev = e_test.total_cost;
            e_test.apply_swap_maj_single(0, 5);
            e_test.enc.verify_valid().expect("swap_maj valid");
            assert_eq!(e_test.total_cost, prev + ds);
            assert_eq!(e_test.total_cost, e_test.enc.single_spin_cost(&prob));

            let d4 = e_test.eval_4maj_single([0, 1, 2, 3]);
            let prev2 = e_test.total_cost;
            e_test.apply_4maj_single([0, 1, 2, 3]);
            e_test.enc.verify_valid().expect("4maj valid");
            assert_eq!(e_test.total_cost, prev2 + d4);
            assert_eq!(e_test.total_cost, e_test.enc.single_spin_cost(&prob));
        }
        let c2 = eng.greedy_2q_descent();
        eng.enc.verify_valid().expect("post-Clifford valid");
        assert_eq!(c2, eng.enc.single_spin_cost(&prob), "post-Clifford cost mismatch");

        let full = PauliEncoding::glue_spin_separated(l, &eng.enc, &eng.enc);
        full.verify_valid().expect("glued post-Clifford valid");
        let cf = full.full_cost(l);
        assert_eq!(cf, 2 * c2);
        println!(
            "Init #{}: raw_single={} -> tree_polish={} -> 2q_clifford={} (full={})",
            idx, c0, c1, c2, cf
        );
    }
    println!("=== ALL TESTS PASSED! ===");
}

fn post_tree_clifford_polish(
    l: usize,
    tree: &UnrootedTree,
    prob: &SingleSpinProblem,
    threads: usize,
    sa_steps: usize,
    seed: u64,
) -> (i64, PauliEncoding) {
    let best_c1 = Arc::new(AtomicI64::new(i64::MAX));
    let best_enc1: Arc<Mutex<Option<PauliEncoding>>> = Arc::new(Mutex::new(None));

    // Try multiple randomized root + {X,Y,Z} branch labellings in parallel, then run single-spin Clifford SA + greedy!
    std::thread::scope(|s| {
        for tid in 0..threads {
            let best_c1 = Arc::clone(&best_c1);
            let best_enc1 = Arc::clone(&best_enc1);
            s.spawn(move || {
                let mut rng = Rng::new(seed ^ ((tid as u64 + 17).wrapping_mul(0x517cc1b727220a95)));
                let p1 = tree.to_pauli_encoding(Some(&mut rng));
                let mut eng = CliffordEngine::new_single_spin(p1, prob);
                let c_greedy = eng.greedy_2q_descent();
                let t0 = if l <= 8 { 2.5 } else { 3.5 };
                let c_sa = eng.clifford_sa_polish(sa_steps, t0, 0.08, &mut rng);
                let c = c_sa.min(c_greedy);
                if c < best_c1.load(Ordering::Relaxed) {
                    let mut g = best_enc1.lock().unwrap();
                    if c < best_c1.load(Ordering::Relaxed) {
                        best_c1.store(c, Ordering::Relaxed);
                        *g = Some(eng.enc.clone());
                        println!(
                            "[clifford-1spin L={} tid={}] single={} (2x={})",
                            l,
                            tid,
                            c,
                            2 * c
                        );
                    }
                }
            });
        }
    });

    let best_single = best_enc1.lock().unwrap().take().unwrap();
    let c1 = best_single.single_spin_cost(prob);
    println!(
        "Best single-spin post-Clifford for L={}: {} (glued 2x = {})",
        l,
        c1,
        2 * c1
    );

    // Glue and run full spinful cross-spin greedy + short SA Clifford compression
    let glued = PauliEncoding::glue_spin_separated(l, &best_single, &best_single);
    let mut full_eng = CliffordEngine::new_full_spinful(glued, l);
    let cf0 = full_eng.total_cost;
    let cf1 = full_eng.greedy_2q_descent();
    let mut rng = Rng::new(seed ^ 0xdeadbeefcafebabe);
    let full_sa_steps = if l <= 8 { 80_000 } else { 40_000 };
    let cf2 = full_eng.clifford_sa_polish(full_sa_steps, 2.0, 0.08, &mut rng);
    println!(
        "Full spinful cross-spin Clifford for L={}: glued={} -> greedy={} -> sa={}",
        l, cf0, cf1, cf2
    );
    full_eng
        .enc
        .verify_valid()
        .expect("Full encoding must be valid");
    let exact = full_eng.enc.full_cost(l);
    assert_eq!(exact, cf2);
    (exact, full_eng.enc)
}

fn run_probe() {
    println!("=== PROBE: Exact Tree vs General Non-Tree Clifford on L = 2, 3, 4 ===");
    for &l in &[3usize, 4, 5, 6] {
        let prob = SingleSpinProblem::new(l);
        let (c_tree, best_tree) = opt_single::optimize_single_spin(&prob, 10, 4, 100 + l as u64);
        best_tree.print_diagnostics(&prob, &format!("probe-tree-L{}", l));

        // Now run general non-tree Clifford PT from RANDOM Clifford scrambles (NOT trapped in tree!)
        let mut starts = Vec::new();
        let mut rng = Rng::new(999 + l as u64);
        let p_tree = best_tree.to_pauli_encoding(Some(&mut rng));
        starts.push(p_tree.clone());
        let p_jw = UnrootedTree::init_jw_row_major(l).to_pauli_encoding(None);
        starts.push(p_jw.clone());
        for k in 0..12 {
            let mut eng = CliffordEngine::new_single_spin(
                if k % 2 == 0 { p_jw.clone() } else { p_tree.clone() },
                &prob,
            );
            // Heavy random Clifford scramble (2q + 3q + 4maj) to completely leave the tree class!
            let n_scram = 20 + k * 8;
            for _ in 0..n_scram {
                let a = rng.gen_usize(eng.n_qubits);
                let mut b = rng.gen_usize(eng.n_qubits - 1);
                if b >= a {
                    b += 1;
                }
                let (a, b) = if a < b { (a, b) } else { (b, a) };
                eng.apply_2q(a, b, rng.gen_usize(9));
            }
            for _ in 0..4 {
                let mut arr = [0usize; 4];
                for x in 0..4 {
                    loop {
                        let cand = rng.gen_usize(eng.n_maj);
                        if !arr[..x].contains(&cand) {
                            arr[x] = cand;
                            break;
                        }
                    }
                }
                eng.apply_4maj_single(arr);
            }
            starts.push(eng.enc);
        }

        let (c_cliff, best_cliff) =
            CliffordEngine::deep_nontree_pt_single(starts, &prob, 14, 12, 777 + l as u64);

        // Compute hop vs num breakdown of best_cliff
        let mut hop = 0i64;
        let mut num = 0i64;
        let mut num_hist = [0usize; 10];
        let mut hop_hist = [0usize; 10];
        for &(m1, m2, w) in &prob.edges {
            let mut wt = 0usize;
            for k in 0..best_cliff.words {
                let xv = best_cliff.x[m1 * best_cliff.words + k] ^ best_cliff.x[m2 * best_cliff.words + k];
                let zv = best_cliff.z[m1 * best_cliff.words + k] ^ best_cliff.z[m2 * best_cliff.words + k];
                wt += (xv | zv).count_ones() as usize;
            }
            if w == 2 {
                num += 2 * wt as i64;
                num_hist[wt.min(9)] += 1;
            } else {
                hop += wt as i64;
                hop_hist[wt.min(9)] += 1;
            }
        }
        let mut max_maj_wt = 0usize;
        for m in 0..best_cliff.n_maj {
            let mut wt = 0usize;
            for k in 0..best_cliff.words {
                wt += (best_cliff.x[m * best_cliff.words + k] | best_cliff.z[m * best_cliff.words + k])
                    .count_ones() as usize;
            }
            max_maj_wt = max_maj_wt.max(wt);
        }
        println!(
            "*** PROBE L={}: tree_single={} (2x={}) vs GENERAL_CLIFF_single={} (2x={}) | DIFF={} ({:.2}%) ***",
            l,
            c_tree,
            2 * c_tree,
            c_cliff,
            2 * c_cliff,
            c_cliff - c_tree,
            100.0 * (c_cliff - c_tree) as f64 / c_tree as f64
        );
        println!(
            "    cliff breakdown: hop={} num(2x)={} (num_wt_sum={}, 2n-D={}) max_maj_wt={} | num_hist={:?} hop_hist={:?}",
            hop,
            num,
            num / 2,
            2 * prob.n_sites as isize - max_maj_wt as isize,
            max_maj_wt,
            &num_hist[1..7],
            &hop_hist[1..7]
        );
        if c_cliff < c_tree && l <= 3 {
            println!("    EXACT NON-TREE PAULIS for L={}:", l);
            for m in 0..best_cliff.n_maj {
                let mut s = String::new();
                for q in 0..best_cliff.n_qubits {
                    s.push(match best_cliff.get_pauli(m, q) {
                        0 => 'I',
                        1 => 'X',
                        2 => 'Z',
                        3 => 'Y',
                        _ => '?',
                    });
                }
                println!("      m={:2} (site {}, k={}): {}", m, m / 2, m % 2, s);
            }
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--test") {
        run_tests();
        return;
    }
    if args.iter().any(|a| a == "--probe") {
        run_probe();
        return;
    }

    let mut l = 8usize;
    let mut threads = 14usize;
    let mut secs = 30u64;
    let mut cliff_steps = 100_000usize;
    let mut seed = 123456789u64;
    let mut out_path = String::new();
    let mut tree_only = false;
    let mut use_rr = false;
    let mut use_surgical = false;
    let mut coupled_secs = 0u64;
    let mut nontree_secs = 0u64;
    let mut barrier_ils_secs = 0u64;
    let mut init_path = String::new();

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--L" => {
                i += 1;
                l = args[i].parse().unwrap();
            }
            "--threads" => {
                i += 1;
                threads = args[i].parse().unwrap();
            }
            "--secs" => {
                i += 1;
                secs = args[i].parse().unwrap();
            }
            "--coupled-secs" => {
                i += 1;
                coupled_secs = args[i].parse().unwrap();
            }
            "--nontree-secs" => {
                i += 1;
                nontree_secs = args[i].parse().unwrap();
            }
            "--barrier-ils-secs" => {
                i += 1;
                barrier_ils_secs = args[i].parse().unwrap();
            }
            "--init" => {
                i += 1;
                init_path = args[i].clone();
            }
            "--cliff-steps" => {
                i += 1;
                cliff_steps = args[i].parse().unwrap();
            }
            "--seed" => {
                i += 1;
                seed = args[i].parse().unwrap();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            "--tree-only" => {
                tree_only = true;
            }
            "--rr" => {
                use_rr = true;
            }
            "--surgical" => {
                use_surgical = true;
            }
            other => {
                eprintln!("Unknown arg: {}", other);
            }
        }
        i += 1;
    }

    if out_path.is_empty() {
        out_path = format!("best_L{}.txt", l);
    }

    let prob = SingleSpinProblem::new(l);
    let tre_path = format!("best_tree_L{}.tre", l);
    let mut warm_trees: Vec<UnrootedTree> = Vec::new();
    if let Ok(wt) = UnrootedTree::load_tre(&tre_path) {
        println!(
            "Warm-start loaded from {} (single={}, 2x={})",
            tre_path,
            wt.single_spin_cost(&prob),
            2 * wt.single_spin_cost(&prob)
        );
        warm_trees.push(wt);
    }
    let pauli_warm_candidates = [
        format!("best_L{}.txt", l),
        format!("..\\verify\\best_submission\\majoranas_L{}.txt", l),
        format!("..\\rust_clifford\\best_L{}.txt", l),
        format!("..\\theory\\candidates\\dk_disentangled_L{}.txt", l),
    ];
    for p in &pauli_warm_candidates {
        if let Ok(full_e) = PauliEncoding::read_from_file(p, 2 * l * l) {
            if let Ok(s0) = full_e.extract_spin0(l) {
                if let Ok(wt) = UnrootedTree::from_pauli_ternary_tree(&s0) {
                    let c_tree = wt.single_spin_cost(&prob);
                    let c_pauli = s0.single_spin_cost(&prob);
                    if c_tree == c_pauli {
                        println!(
                            "Warm-start tree reconstructed from {} (single={}, 2x={})",
                            p,
                            c_tree,
                            2 * c_tree
                        );
                        wt.print_diagnostics(&prob, p);
                        warm_trees.push(wt);
                    }
                }
            }
        }
    }
    // For L=16, ALSO build 2 tiled-8x8 quadrant trees from our saved optimal L=8 tree (best_tree_L8.tre = 1054)!
    if l == 16 {
        if let Ok(p8) = UnrootedTree::load_tre("best_tree_L8.tre") {
            let mut rng_t8 = Rng::new(seed ^ 0x88888888);
            for k in 0..2 {
                let mut t16 = UnrootedTree::init_tiled_8x8(&p8, &prob, &mut rng_t8);
                let raw_c = t16.single_spin_cost(&prob);
                let pol_c = opt_single::local_polish(&mut t16, &prob, true);
                println!(
                    "Tiled-8x8 (from best_tree_L8.tre) #{}: raw={} (2x={}) -> polished={} (2x={})",
                    k, raw_c, 2 * raw_c, pol_c, 2 * pol_c
                );
                t16.print_diagnostics(&prob, &format!("tiled-8x8-#{}", k));
                warm_trees.push(t16);
            }
        }
    }

    // Direct Barrier-ILS non-tree mode starting from an existing file!
    if !init_path.is_empty() && barrier_ils_secs > 0 && secs == 0 {
        println!(
            "=== rust_trees High-Barrier Non-Tree ILS (2q+targeted3q+4maj) from {} (L={}, threads={}, secs={}) ===",
            init_path, l, threads, barrier_ils_secs
        );
        let init_full = PauliEncoding::read_from_file(&init_path, 2 * l * l).expect("read init");
        init_full.verify_valid().expect("init valid");
        let init_s0 = init_full.extract_spin0(l).expect("extract spin0");
        println!(
            "Loaded init: full_cost={}, spin0_cost={}",
            init_full.full_cost(l),
            init_s0.single_spin_cost(&prob)
        );
        let (best_c1, best_s0) =
            CliffordEngine::nontree_barrier_ils_single(init_s0, &prob, threads, barrier_ils_secs, seed);
        let final_enc = PauliEncoding::glue_spin_separated(l, &best_s0, &best_s0);
        final_enc.verify_valid().expect("final barrier-ILS valid");
        let final_cost = final_enc.full_cost(l);
        assert_eq!(final_cost, 2 * best_c1);

        let mut should_write = true;
        if let Ok(existing) = PauliEncoding::read_from_file(&out_path, 2 * l * l) {
            let ex_cost = existing.full_cost(l);
            if ex_cost <= final_cost {
                println!(
                    "Keeping existing {} (cost={} <= new cost={})",
                    out_path, ex_cost, final_cost
                );
                should_write = false;
            }
        }
        if should_write {
            final_enc
                .write_to_file(
                    &out_path,
                    &format!("Non-tree Barrier-ILS (2q+3q+4maj) from {}, L={}, cost={}", init_path, l, final_cost),
                )
                .expect("write out_path");
            println!("NEW BEST SAVED to {} (cost={})", out_path, final_cost);
        }
        return;
    }

    // Direct non-tree PT mode starting from an existing file!
    if !init_path.is_empty() && nontree_secs > 0 && secs == 0 {
        println!(
            "=== rust_trees non-tree Clifford+3q+4maj PT from {} (L={}, threads={}, secs={}) ===",
            init_path, l, threads, nontree_secs
        );
        let init_full = PauliEncoding::read_from_file(&init_path, 2 * l * l).expect("read init");
        init_full.verify_valid().expect("init valid");
        let init_s0 = init_full.extract_spin0(l).expect("extract spin0");
        println!(
            "Loaded init: full_cost={}, spin0_cost={}",
            init_full.full_cost(l),
            init_s0.single_spin_cost(&prob)
        );
        // Create diverse starts: the loaded spin-0 encoding + slightly 4-maj/2q perturbed copies!
        let mut starts = vec![init_s0.clone()];
        let mut rng = Rng::new(seed);
        for k in 1..threads {
            let mut eng = CliffordEngine::new_single_spin(init_s0.clone(), &prob);
            if k % 3 == 1 {
                // Random 2-qubit Clifford perturbations
                for _ in 0..(2 + (k % 5)) {
                    let a = rng.gen_usize(eng.n_qubits);
                    let mut b = rng.gen_usize(eng.n_qubits - 1);
                    if b >= a {
                        b += 1;
                    }
                    let (a, b) = if a < b { (a, b) } else { (b, a) };
                    eng.apply_2q(a, b, rng.gen_usize(9));
                }
            } else if k % 3 == 2 {
                // Random 4-Majorana transvections to immediately jump out of the ternary-tree class!
                for _ in 0..(1 + (k % 3)) {
                    let s = rng.gen_usize(prob.n_sites - 1);
                    eng.apply_4maj_single([2 * s, 2 * s + 1, 2 * (s + 1), 2 * (s + 1) + 1]);
                }
            }
            starts.push(eng.enc);
        }
        let (best_c1, best_s0) =
            CliffordEngine::deep_nontree_pt_single(starts, &prob, threads, nontree_secs, seed);
        let final_enc = PauliEncoding::glue_spin_separated(l, &best_s0, &best_s0);
        final_enc.verify_valid().expect("final nontree valid");
        let final_cost = final_enc.full_cost(l);
        assert_eq!(final_cost, 2 * best_c1);

        let mut should_write = true;
        if let Ok(existing) = PauliEncoding::read_from_file(&out_path, 2 * l * l) {
            let ex_cost = existing.full_cost(l);
            if ex_cost <= final_cost {
                println!(
                    "Keeping existing {} (cost={} <= new cost={})",
                    out_path, ex_cost, final_cost
                );
                should_write = false;
            }
        }
        if should_write {
            final_enc
                .write_to_file(
                    &out_path,
                    &format!("Non-tree 2q+3q+4maj Clifford PT from {}, L={}, cost={}", init_path, l, final_cost),
                )
                .expect("write out_path");
            println!("NEW BEST SAVED to {} (cost={})", out_path, final_cost);
        }
        return;
    }
    let (best_c1, best_tree) = if use_surgical {
        println!(
            "=== rust_trees Surgical Localized Anneal + Global Polish: L={}, threads={}, secs={}, seed={} ===",
            l, threads, secs, seed
        );
        opt_single::optimize_surgical_local(&prob, warm_trees, threads, secs, seed)
    } else if use_rr {
        println!(
            "=== rust_trees Cut-Bottleneck Ruin-and-Recreate + SlowAnneal ILS: L={}, threads={}, secs={}, seed={} ===",
            l, threads, secs, seed
        );
        opt_single::optimize_rr_ils(&prob, warm_trees, threads, secs, seed)
    } else {
        println!(
            "=== rust_trees single-spin optimizer: L={}, threads={}, secs={}, seed={} ===",
            l, threads, secs, seed
        );
        opt_single::optimize_single_spin_warm(&prob, threads, secs, seed, warm_trees)
    };
    best_tree
        .verify_invariants()
        .expect("Best tree invariants must hold");
    // Save .tre if better than any existing .tre
    let save_tre_now = match UnrootedTree::load_tre(&tre_path) {
        Ok(old_t) => best_c1 < old_t.single_spin_cost(&prob),
        Err(_) => true,
    };
    if save_tre_now {
        best_tree.save_tre(&tre_path).expect("save .tre");
        println!("Saved best tree topology to {} (single={})", tre_path, best_c1);
    }
    println!(
        "=== Tree optimization finished: L={}, best single-spin={}, 2x={} ===",
        l,
        best_c1,
        2 * best_c1
    );

    // Also save pure tree encoding first (so even if Clifford doesn't beat it, or to hand to rust-clifford)
    let tree_pauli_1 = best_tree.to_pauli_encoding(None);
    let mut best_full_enc = PauliEncoding::glue_spin_separated(l, &tree_pauli_1, &tree_pauli_1);
    best_full_enc.verify_valid().expect("Tree full encoding valid");
    let mut best_full_cost = best_full_enc.full_cost(l);
    assert_eq!(best_full_cost, 2 * best_c1);
    let mut best_note = format!(
        "Pure single-spin ternary tree (unrooted degree-4 PT), L={}, cost={}",
        l, best_full_cost
    );

    if coupled_secs > 0 {
        let cprob = opt_coupled::CoupledProblem::new(l);
        println!(
            "=== Launching coupled 2N-qubit ternary tree PT: L={}, secs={} ===",
            l, coupled_secs
        );
        let (cc, ctree) =
            opt_coupled::optimize_coupled(&cprob, &best_tree, threads, coupled_secs, seed ^ 0x55aa55aa);
        if cc < best_full_cost {
            let mut rng = Rng::new(seed ^ 0x11223344);
            let mut cp = ctree.to_pauli_encoding(Some(&mut rng));
            cp.verify_valid().expect("Coupled Pauli valid");
            assert_eq!(cp.full_cost(l), cc);
            // Try greedy 2-qubit Clifford on coupled tree too!
            let mut eng = CliffordEngine::new_full_spinful(cp, l);
            let cc_cliff = eng.greedy_2q_descent();
            eng.enc.verify_valid().expect("Coupled+Clifford valid");
            assert_eq!(eng.enc.full_cost(l), cc_cliff);
            println!(
                "Coupled 2N-qubit tree BEAT spin-separated! {} -> {} (post-greedy-Clifford: {})",
                best_full_cost, cc, cc_cliff
            );
            best_full_cost = cc_cliff;
            best_full_enc = eng.enc;
            best_note = format!(
                "Coupled 2N-qubit ternary tree ({}) + Clifford, L={}, cost={}",
                cc, l, cc_cliff
            );
        } else {
            println!(
                "Coupled 2N-qubit tree finished at {} (spin-separated was {})",
                cc, best_full_cost
            );
        }
    }

    let (final_cost, final_enc, note) = if tree_only {
        (best_full_cost, best_full_enc, best_note)
    } else {
        let (c_cliff, enc_cliff) =
            post_tree_clifford_polish(l, &best_tree, &prob, threads, cliff_steps, seed ^ 0xabcdef);
        if c_cliff < best_full_cost {
            (
                c_cliff,
                enc_cliff,
                format!(
                    "Ternary tree ({}) + post-tree Clifford compression, L={}, cost={}",
                    2 * best_c1, l, c_cliff
                ),
            )
        } else {
            (best_full_cost, best_full_enc, best_note)
        }
    };
    let tree_full_cost = 2 * best_c1;

    // Also write pure tree file alongside if different
    let tree_out = format!("best_tree_L{}.txt", l);
    let tree_pauli_1b = best_tree.to_pauli_encoding(None);
    let tree_full_b = PauliEncoding::glue_spin_separated(l, &tree_pauli_1b, &tree_pauli_1b);
    tree_full_b
        .write_to_file(
            &tree_out,
            &format!("Pure ternary tree L={}, cost={}", l, tree_full_cost),
        )
        .expect("write tree_out");

    // Never overwrite out_path if an existing valid file already has a lower cost!
    let mut should_write = true;
    if let Ok(existing) = PauliEncoding::read_from_file(&out_path, 2 * l * l) {
        let ex_cost = existing.full_cost(l);
        if ex_cost <= final_cost {
            println!(
                "Keeping existing {} (cost={} <= new cost={})",
                out_path, ex_cost, final_cost
            );
            should_write = false;
        }
    }
    if should_write {
        final_enc
            .write_to_file(&out_path, &note)
            .expect("write out_path");
        println!(
            "NEW BEST SAVED to {} (cost={}) and pure tree to {} (cost={})",
            out_path, final_cost, tree_out, tree_full_cost
        );
    }
}
