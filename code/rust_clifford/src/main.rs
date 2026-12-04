mod audit;
mod init;
mod problem;
mod rng;
mod search;
mod sp6;
mod state;

use crate::audit::run_exact_clifford_audit;

use crate::init::{
    init_balanced_ternary, init_bk, init_bk_2d_rowcol, init_jw, init_paired_binary_ternary,
    init_random_ternary, Order2D,
};
use crate::problem::{Mode, Problem};
use crate::rng::Rng;
use crate::search::{greedy_sp6_sweep, hybrid_polish, run_worker_v3, WorkerAlgo};
use crate::sp6::Sp6Table;
use crate::state::{lift_single_to_full, State};
use std::env;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicI32, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

struct Args {
    l: usize,
    mode: String, // "single", "full", "both", "polish", "sp6", "audit-clifford", "diag"
    time_secs: f64,
    full_time_secs: Option<f64>,
    threads: usize,
    init_paths: Vec<PathBuf>,
    out_path: PathBuf,
    seed: u64,
    run_tests: bool,
}

fn parse_args() -> Args {
    let mut args = Args {
        l: 8,
        mode: "both".to_string(),
        time_secs: 30.0,
        full_time_secs: None,
        threads: 14,
        init_paths: Vec::new(),
        out_path: PathBuf::from("best_L8.txt"),
        seed: 20261104,
        run_tests: false,
    };
    let mut out_set = false;
    let argv: Vec<String> = env::args().collect();
    let mut i = 1;
    while i < argv.len() {
        match argv[i].as_str() {
            "--L" | "-L" => {
                i += 1;
                args.l = argv[i].parse().expect("invalid --L");
            }
            "--mode" => {
                i += 1;
                args.mode = argv[i].clone();
            }
            "--time" | "-t" => {
                i += 1;
                args.time_secs = argv[i].parse().expect("invalid --time");
            }
            "--full-time" => {
                i += 1;
                args.full_time_secs = Some(argv[i].parse().expect("invalid --full-time"));
            }
            "--threads" | "-j" => {
                i += 1;
                args.threads = argv[i].parse().expect("invalid --threads");
            }
            "--init" => {
                i += 1;
                args.init_paths.push(PathBuf::from(&argv[i]));
            }
            "--out" | "-o" => {
                i += 1;
                args.out_path = PathBuf::from(&argv[i]);
                out_set = true;
            }
            "--seed" => {
                i += 1;
                args.seed = argv[i].parse().expect("invalid --seed");
            }
            "--test" => {
                args.run_tests = true;
            }
            "--audit-clifford" => {
                args.mode = "audit-clifford".to_string();
            }
            other => {
                eprintln!("Unknown arg: {other}");
                std::process::exit(1);
            }
        }
        i += 1;
    }
    if !out_set {
        args.out_path = PathBuf::from(format!("best_L{}.txt", args.l));
    }
    args
}

fn build_diverse_init<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    worker_id: usize,
    seed: u64,
) -> State<NW, TW, MW> {
    let mut rng = Rng::from_seed(seed ^ ((worker_id as u64).wrapping_mul(0x517cc1b727220a95)));
    let interleave = prob.mode == Mode::FullSpin && (worker_id % 3 == 0);
    match worker_id % 14 {
        0 => init_balanced_ternary(prob, Order2D::Hilbert, interleave),
        1 => init_balanced_ternary(prob, Order2D::Morton, interleave),
        2 => init_balanced_ternary(prob, Order2D::Block4x4Snake, interleave),
        3 => init_paired_binary_ternary(prob, Order2D::Hilbert, interleave),
        4 => init_paired_binary_ternary(prob, Order2D::Morton, interleave),
        5 => init_bk(prob, Order2D::Hilbert, interleave),
        6 => init_bk(prob, Order2D::Morton, interleave),
        7 => init_bk_2d_rowcol(prob, false),
        8 => init_bk_2d_rowcol(prob, true),
        9 => init_jw(prob, Order2D::Hilbert, interleave),
        10 => init_jw(prob, Order2D::Snake, interleave),
        11 => init_jw(prob, Order2D::Block2x2Snake, interleave),
        12 => init_jw(prob, Order2D::Diagonal, interleave),
        _ => init_random_ternary(prob, Order2D::Hilbert, interleave, &mut rng),
    }
}

fn run_parallel_search<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    sp6: &Sp6Table,
    warm_starts: &[State<NW, TW, MW>],
    threads: usize,
    duration: Duration,
    seed: u64,
    label: &str,
    save_fn: Option<&(dyn Fn(&State<NW, TW, MW>) + Sync)>,
) -> State<NW, TW, MW> {
    let t0 = Instant::now();
    let best_cost = AtomicI32::new(i32::MAX);
    let best_state: Mutex<Option<State<NW, TW, MW>>> = Mutex::new(None);

    let on_new_best = |cand: &State<NW, TW, MW>| {
        let c = cand.cost;
        let prev = best_cost.load(Ordering::Relaxed);
        if c < prev {
            let mut guard = best_state.lock().unwrap();
            let cur_best = best_cost.load(Ordering::Relaxed);
            if c < cur_best {
                let mut verified = cand.clone();
                verified.sync_to_maj_view(prob);
                match verified.verify_exact(prob) {
                    Ok(exact_c) => {
                        verified.sync_to_qubit_view();
                        best_cost.store(exact_c, Ordering::Relaxed);
                        let elapsed = t0.elapsed().as_secs_f64();
                        let full_equiv = match prob.mode {
                            Mode::SingleSpin => format!(" (full_equiv={})", exact_c * 2),
                            Mode::FullSpin => String::new(),
                        };
                        println!(
                            "[{:7.2}s] [{label}] NEW BEST cost={exact_c}{full_equiv}",
                            elapsed
                        );
                        if let Some(sf) = save_fn {
                            sf(&verified);
                        }
                        *guard = Some(verified);
                    }
                    Err(e) => {
                        eprintln!("VERIFICATION FAILED on candidate cost={c}: {e}");
                    }
                }
            }
        }
    };

    let get_global_best = || -> Option<State<NW, TW, MW>> {
        let guard = best_state.lock().unwrap();
        guard.clone()
    };

    std::thread::scope(|s| {
        for tid in 0..threads {
            let init_st = if !warm_starts.is_empty() && (label.contains("slow") || tid < warm_starts.len() || tid % 3 != 2) {
                let mut st = warm_starts[tid % warm_starts.len()].clone();
                if tid >= warm_starts.len() && !(label.contains("slow") && tid < 6) {
                    let mut prng = Rng::from_seed(seed ^ ((tid as u64 + 1) * 0x9e3779b97f4a7c15));
                    crate::search::apply_kick(&mut st, prob, tid, 2 + (tid % 4) * 2, &mut prng);
                }
                st
            } else {
                build_diverse_init::<NW, TW, MW>(prob, tid, seed)
            };

            // Portfolio: if label contains "slow", run 100% SlowAnnealHybrid with tuned ceilings!
            let (algo, ceiling_margin) = if label.contains("slow") {
                let cm = match tid % 6 {
                    0 => 50,
                    1 => 80,
                    2 => 120,
                    3 => 180,
                    4 => 250,
                    _ => 350,
                };
                (WorkerAlgo::SlowAnnealHybrid, cm)
            } else {
                let a = match tid % 5 {
                    0 | 1 => WorkerAlgo::PatchRuinRecreate,
                    2 => WorkerAlgo::SlowAnnealHybrid,
                    3 => WorkerAlgo::Sp6NonTreeExplorer,
                    _ => WorkerAlgo::TabuCoEvolve,
                };
                let base_ceil = if prob.n_qubits <= 128 { 40 } else { 100 };
                let cm = match tid % 4 {
                    0 => base_ceil * 2,
                    1 => base_ceil * 4,
                    2 => base_ceil * 6,
                    _ => base_ceil * 8,
                };
                (a, cm)
            };

            let t_seed = seed.wrapping_add((tid as u64 + 1).wrapping_mul(0xbf58476d1ce4e5b9));
            let on_nb = &on_new_best;
            let get_gb = &get_global_best;

            s.spawn(move || {
                let _ = run_worker_v3(
                    prob,
                    sp6,
                    init_st,
                    t_seed,
                    duration,
                    algo,
                    ceiling_margin,
                    on_nb,
                    get_gb,
                );
            });
        }
    });

    let mut guard = best_state.lock().unwrap();
    guard.take().expect("at least one valid state found")
}

fn run_for_size<
    const NW1: usize,
    const TW1: usize,
    const MW1: usize,
    const NW2: usize,
    const TW2: usize,
    const MW2: usize,
>(
    args: &Args,
) {
    let single_prob = Problem::new(args.l, Mode::SingleSpin);
    let full_prob = Problem::new(args.l, Mode::FullSpin);

    let save_full = |st: &State<NW2, TW2, MW2>| {
        if let Err(e) = st.save_to_file(&args.out_path) {
            eprintln!("Failed to save {:?}: {e}", args.out_path);
        }
    };

    let save_lifted_single = |st: &State<NW1, TW1, MW1>| {
        let full_st = lift_single_to_full::<NW1, TW1, MW1, NW2, TW2, MW2>(st, &full_prob);
        if let Ok(exact_c) = full_st.verify_exact(&full_prob) {
            assert_eq!(exact_c, st.cost * 2);
            if let Err(e) = full_st.save_to_file(&args.out_path) {
                eprintln!("Failed to save {:?}: {e}", args.out_path);
            }
        }
    };

    if args.mode == "diag" {
        let mut rng = Rng::from_seed(args.seed);
        println!("=== DIAGNOSTIC L={} SingleSpin (n={}) ===", args.l, single_prob.n_qubits);
        for id in 0..14 {
            let mut st = build_diverse_init::<NW1, TW1, MW1>(&single_prob, id, args.seed);
            let c0 = st.cost;
            hybrid_polish(&mut st, &single_prob, &mut rng, true);
            println!("  init {:2}: {:5} -> polished {:5} (full_equiv={})", id, c0, st.cost, st.cost * 2);
        }
        println!("--- 20 completely random scrambled Sp(2n, F2) starts ---");
        let mut best_rand = i32::MAX;
        for r in 0..20 {
            let mut st = init_jw::<NW1, TW1, MW1>(&single_prob, Order2D::RowMajor, false);
            let n = st.n_qubits;
            for _ in 0..(n * 5) {
                let a = rng.usize(n);
                let mut b = rng.usize(n);
                while b == a { b = rng.usize(n); }
                st.apply_clifford_2q(a, b, rng.usize(3) as u8, rng.usize(3) as u8);
            }
            let c0 = st.cost;
            hybrid_polish(&mut st, &single_prob, &mut rng, false);
            if st.cost < best_rand { best_rand = st.cost; }
            if r < 10 || st.cost == best_rand {
                println!("  rand {:2}: scrambled {:5} -> polished {:5} (full_equiv={})", r, c0, st.cost, st.cost * 2);
            }
        }
        println!("Best from 20 pure random Clifford starts: {} (full={})", best_rand, best_rand * 2);
        return;
    }

    let sp6 = Sp6Table::build();

    if args.mode == "audit-clifford" {
        let p = args
            .init_paths
            .first()
            .expect("--audit-clifford requires --init <path>");
        run_exact_clifford_audit::<NW2, TW2, MW2>(&full_prob, &sp6, p, args.threads);
        return;
    }

    if args.mode == "sp6" {
        let p = args.init_paths.first().expect("--mode sp6 requires --init <path>");
        let mut st = State::<NW2, TW2, MW2>::load_from_file(&full_prob, p)
            .expect("failed to load --init file");
        let c0 = st.verify_exact(&full_prob).expect("init file invalid");
        println!("Loaded {:?} (L={}, exact cost={c0}). Running exhaustive Sp(6, F2) 1120-coset sweep...", p, args.l);
        let t0 = Instant::now();
        let mut rng = Rng::from_seed(args.seed);
        loop {
            let before = st.cost;
            let d = greedy_sp6_sweep(&mut st, &sp6, false);
            if d < 0 {
                println!("  [{:.2}s] Sp(6) sweep improved: {before} -> {} (delta={d})", t0.elapsed().as_secs_f64(), st.cost);
                hybrid_polish(&mut st, &full_prob, &mut rng, true);
            } else {
                break;
            }
        }
        st.sync_to_maj_view(&full_prob);
        let c1 = st.verify_exact(&full_prob).expect("sp6 state invalid");
        println!("DONE Sp(6) polish in {:.2}s: {c0} -> {c1} (delta={})", t0.elapsed().as_secs_f64(), c1 - c0);
        st.save_to_file(&args.out_path).expect("save failed");
        return;
    }

    if args.mode == "polish" {
        let p = args.init_paths.first().expect("--mode polish requires --init <path>");
        let mut st = State::<NW2, TW2, MW2>::load_from_file(&full_prob, p)
            .expect("failed to load --init file");
        let c0 = st.verify_exact(&full_prob).expect("init file invalid");
        println!("Loaded {:?} (L={}, exact cost={c0})", p, args.l);
        let mut rng = Rng::from_seed(args.seed);
        hybrid_polish(&mut st, &full_prob, &mut rng, true);
        let c1 = st.verify_exact(&full_prob).expect("polished state invalid");
        println!("Deep hybrid polish: {c0} -> {c1} (delta={})", c1 - c0);
        st.save_to_file(&args.out_path).expect("save failed");
        println!("Saved {:?}", args.out_path);
        return;
    }

    // Load optional warm starts (automatically extracts spin-0 for SingleSpin mode!)
    let mut single_warms: Vec<State<NW1, TW1, MW1>> = Vec::new();
    let mut full_warms: Vec<State<NW2, TW2, MW2>> = Vec::new();
    for p in &args.init_paths {
        if args.mode == "single" || args.mode == "both" || args.mode == "slow" {
            match State::<NW1, TW1, MW1>::load_spin0_from_full_file(&single_prob, p) {
                Ok(st) => {
                    println!("Loaded SingleSpin warm start from {:?}: single={} (full_equiv={})", p, st.cost, st.cost * 2);
                    single_warms.push(st);
                }
                Err(e) => eprintln!("Note: could not extract spin-0 from {:?}: {e}", p),
            }
        }
        if args.mode == "full" || args.mode == "both" {
            let st = State::<NW2, TW2, MW2>::load_from_file(&full_prob, p)
                .expect("failed to load FullSpin --init file");
            let c0 = st.verify_exact(&full_prob).expect("FullSpin --init invalid");
            println!("Loaded FullSpin warm start from {:?}: cost={c0}", p);
            full_warms.push(st);
        }
    }

    match args.mode.as_str() {
        "single" | "slow" => {
            let lbl = if args.mode == "slow" {
                format!("L{}-single-slow", args.l)
            } else {
                format!("L{}-single", args.l)
            };
            println!(
                "Starting SingleSpin L={} (n={}, terms={}, {} warm starts, mode={}) with {} threads for {:.1}s...",
                args.l, single_prob.n_qubits, single_prob.terms.len(), single_warms.len(), args.mode, args.threads, args.time_secs
            );
            let best_s = run_parallel_search::<NW1, TW1, MW1>(
                &single_prob,
                &sp6,
                &single_warms,
                args.threads,
                Duration::from_secs_f64(args.time_secs),
                args.seed,
                &lbl,
                Some(&save_lifted_single),
            );
            let full_st = lift_single_to_full::<NW1, TW1, MW1, NW2, TW2, MW2>(&best_s, &full_prob);
            let final_c = full_st.verify_exact(&full_prob).expect("lifted verify failed");
            full_st.save_to_file(&args.out_path).expect("save failed");
            println!(
                "DONE L={} (single->lifted): single={}, verified full={final_c}, saved {:?}",
                args.l, best_s.cost, args.out_path
            );
        }
        "full" => {
            println!(
                "Starting FullSpin L={} (n={}, terms={}, {} warm starts) with {} threads for {:.1}s...",
                args.l, full_prob.n_qubits, full_prob.terms.len(), full_warms.len(), args.threads, args.time_secs
            );
            let best_f = run_parallel_search::<NW2, TW2, MW2>(
                &full_prob,
                &sp6,
                &full_warms,
                args.threads,
                Duration::from_secs_f64(args.time_secs),
                args.seed,
                &format!("L{}-full", args.l),
                Some(&save_full),
            );
            let final_c = best_f.verify_exact(&full_prob).expect("final verify failed");
            best_f.save_to_file(&args.out_path).expect("save failed");
            println!("DONE L={} (full): verified cost={final_c}, saved {:?}", args.l, args.out_path);
        }
        _ => {
            let s_time = args.time_secs;
            let f_time = args.full_time_secs.unwrap_or((args.time_secs * 0.5).max(10.0));
            println!(
                "Stage 1/2: SingleSpin L={} (n={}, {} warm starts) {} threads for {:.1}s...",
                args.l, single_prob.n_qubits, single_warms.len(), args.threads, s_time
            );
            let best_s = run_parallel_search::<NW1, TW1, MW1>(
                &single_prob,
                &sp6,
                &single_warms,
                args.threads,
                Duration::from_secs_f64(s_time),
                args.seed,
                &format!("L{}-single", args.l),
                Some(&save_lifted_single),
            );
            let lifted = lift_single_to_full::<NW1, TW1, MW1, NW2, TW2, MW2>(&best_s, &full_prob);
            let lifted_c = lifted.verify_exact(&full_prob).expect("lifted verify failed");
            println!(
                "Stage 1 complete: single={} -> lifted full={lifted_c}. Starting Stage 2/2 FullSpin cross-spin optimization for {:.1}s...",
                best_s.cost, f_time
            );
            let mut f_starts = vec![lifted.clone()];
            f_starts.extend(full_warms);
            let best_f = run_parallel_search::<NW2, TW2, MW2>(
                &full_prob,
                &sp6,
                &f_starts,
                args.threads,
                Duration::from_secs_f64(f_time),
                args.seed.wrapping_add(1337),
                &format!("L{}-full-cross", args.l),
                Some(&save_full),
            );
            let final_st = if best_f.cost < lifted.cost { best_f } else { lifted };
            let final_c = final_st.verify_exact(&full_prob).expect("final verify failed");
            final_st.save_to_file(&args.out_path).expect("save failed");
            println!(
                "DONE L={} (both): lifted={lifted_c} -> final={final_c}, saved {:?}",
                args.l, args.out_path
            );
        }
    }
}

fn run_unit_tests() {
    println!("Running exact algebraic & delta consistency unit tests...");
    let p8_full = Problem::new(8, Mode::FullSpin);
    assert_eq!(p8_full.terms.len(), 640);
    let jw8 = init_jw::<2, 10, 4>(&p8_full, Order2D::RowMajor, false);
    assert_eq!(jw8.verify_exact(&p8_full).unwrap(), 2720);

    let p16_full = Problem::new(16, Mode::FullSpin);
    assert_eq!(p16_full.terms.len(), 2688);
    let jw16 = init_jw::<8, 42, 16>(&p16_full, Order2D::RowMajor, false);
    assert_eq!(jw16.verify_exact(&p16_full).unwrap(), 19264);

    let p8_single = Problem::new(8, Mode::SingleSpin);
    let jw8_s = init_jw::<1, 6, 2>(&p8_single, Order2D::RowMajor, false);
    assert_eq!(jw8_s.verify_exact(&p8_single).unwrap(), 1360);
    let lifted8 = lift_single_to_full::<1, 6, 2, 2, 10, 4>(&jw8_s, &p8_full);
    assert_eq!(lifted8.verify_exact(&p8_full).unwrap(), 2720);

    let bk2d = init_bk_2d_rowcol::<1, 6, 2>(&p8_single, true);
    let c_bk2d = bk2d.verify_exact(&p8_single).unwrap();

    let mut rng = Rng::from_seed(42);
    let mut st = init_balanced_ternary::<1, 6, 2>(&p8_single, Order2D::Hilbert, false);
    st.verify_exact(&p8_single).unwrap();
    for step in 0..500 {
        let a = rng.usize(st.n_qubits);
        let mut b = rng.usize(st.n_qubits);
        while b == a {
            b = rng.usize(st.n_qubits);
        }
        let d9 = st.eval_pair_9(a, b);
        let p = rng.usize(3) as u8;
        let q = rng.usize(3) as u8;
        let pred = d9[p as usize][q as usize];
        let before = st.cost;
        st.apply_clifford_2q(a, b, p, q);
        assert_eq!(pred, st.cost - before, "step {step}");
    }
    st.sync_to_maj_view(&p8_single);
    assert_eq!(st.verify_exact(&p8_single).unwrap(), st.cost);
    st.sync_to_qubit_view();

    // Test 200 random k=3,4,5-qubit transvections for exact delta & symplectic validity!
    for step in 0..200 {
        let k = 3 + (step % 3);
        let mut qs = Vec::with_capacity(k);
        let mut ps = Vec::with_capacity(k);
        while qs.len() < k {
            let q = rng.usize(st.n_qubits);
            if !qs.contains(&q) {
                qs.push(q);
                ps.push(rng.usize(3) as u8);
            }
        }
        let pred = st.eval_transvection_k(&qs, &ps);
        let before = st.cost;
        let act = st.apply_transvection_k(&qs, &ps);
        assert_eq!(pred, act, "transvection delta mismatch at step {step}");
        assert_eq!(st.cost, before + act);
    }
    st.sync_to_maj_view(&p8_single);
    assert_eq!(st.verify_exact(&p8_single).unwrap(), st.cost);

    // Test Sp(6, F2) 1,120-coset table build & exact delta matching!
    let sp6 = Sp6Table::build();
    st.sync_to_qubit_view();
    for _ in 0..30 {
        let a = rng.usize(st.n_qubits);
        let mut b = rng.usize(st.n_qubits);
        while b == a { b = rng.usize(st.n_qubits); }
        let mut c = rng.usize(st.n_qubits);
        while c == a || c == b { c = rng.usize(st.n_qubits); }
        let (pred_d, idx) = sp6.eval_triple_all(&st, a, b, c);
        if idx != 0 {
            let before = st.cost;
            sp6.apply_coset(&mut st, a, b, c, idx);
            assert_eq!(st.cost - before, pred_d, "Sp6 coset {idx} delta mismatch!");
        }
    }
    st.sync_to_maj_view(&p8_single);
    assert_eq!(st.verify_exact(&p8_single).unwrap(), st.cost);

    let tmp = Path::new("test_rt.txt");
    jw8.save_to_file(tmp).unwrap();
    assert_eq!(State::<2, 10, 4>::load_from_file(&p8_full, tmp).unwrap().verify_exact(&p8_full).unwrap(), 2720);
    let _ = std::fs::remove_file(tmp);
    println!("ALL UNIT TESTS PASSED! (BK-2D-RowCol L=8 single = {c_bk2d}, full = {})", c_bk2d * 2);
}

fn main() {
    let args = parse_args();
    if args.run_tests {
        run_unit_tests();
        return;
    }
    match args.l {
        2 | 3 | 4 | 8 => run_for_size::<1, 6, 2, 2, 10, 4>(&args),
        16 => run_for_size::<4, 23, 8, 8, 42, 16>(&args),
        other => {
            eprintln!("Unsupported L={other}; supported: 2, 3, 4, 8, 16");
            std::process::exit(1);
        }
    }
}
