use crate::problem::{Mode, Problem};
use crate::sp6::Sp6Table;
use crate::state::State;
use std::collections::HashSet;
use std::path::Path;
use std::time::Instant;

fn pauli_masks(p: u8) -> (u64, u64) {
    match p {
        0 => (!0u64, 0u64),
        1 => (!0u64, !0u64),
        _ => (0u64, !0u64),
    }
}

fn pauli_char(p: u8) -> char {
    match p {
        0 => 'X',
        1 => 'Y',
        _ => 'Z',
    }
}

/// Check whether a set of Majorana strings (given as `(x, z)` bitsets) over `qubits`
/// forms a valid ternary tree (recursively finding a root qubit active on all strings
/// whose X, Y, Z branches have pairwise disjoint remaining qubit supports).
fn is_ternary_tree_rec<const NW: usize>(
    strings: &[([u64; NW], [u64; NW])],
    qubits: &[usize],
) -> bool {
    if strings.len() <= 1 {
        return true;
    }
    for &q in qubits {
        let w = q >> 6;
        let bit = 1u64 << (q & 63);
        let mut all_active = true;
        for &(x, z) in strings {
            if ((x[w] | z[w]) & bit) == 0 {
                all_active = false;
                break;
            }
        }
        if !all_active {
            continue;
        }
        let mut g: [Vec<([u64; NW], [u64; NW])>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut sup = [[0u64; NW]; 3];
        for &(mut x, mut z) in strings {
            let xb = (x[w] >> (q & 63)) & 1;
            let zb = (z[w] >> (q & 63)) & 1;
            let branch = match (xb, zb) {
                (1, 0) => 0,
                (1, 1) => 1,
                _ => 2,
            };
            x[w] &= !bit;
            z[w] &= !bit;
            for ww in 0..NW {
                sup[branch][ww] |= x[ww] | z[ww];
            }
            g[branch].push((x, z));
        }
        let mut disjoint = true;
        for ww in 0..NW {
            if (sup[0][ww] & sup[1][ww]) != 0
                || (sup[0][ww] & sup[2][ww]) != 0
                || (sup[1][ww] & sup[2][ww]) != 0
            {
                disjoint = false;
                break;
            }
        }
        if !disjoint {
            continue;
        }
        let mut ok = true;
        for b in 0..3 {
            let sub_q: Vec<usize> = qubits
                .iter()
                .copied()
                .filter(|&qq| (sup[b][qq >> 6] >> (qq & 63)) & 1 != 0)
                .collect();
            if !is_ternary_tree_rec(&g[b], &sub_q) {
                ok = false;
                break;
            }
        }
        if ok {
            return true;
        }
    }
    false
}

/// Extract the ternary tree edges (unordered pairs `(u, v)` with `u < v`) for a spin sector,
/// returning `Some(edges)` if the sector is a ternary tree or `None` otherwise.
fn extract_ternary_tree_edges_rec<const NW: usize>(
    strings: &[([u64; NW], [u64; NW])],
    qubits: &[usize],
    edges: &mut HashSet<(usize, usize)>,
) -> Option<Option<usize>> {
    if strings.len() <= 1 {
        return Some(None);
    }
    for &q in qubits {
        let w = q >> 6;
        let bit = 1u64 << (q & 63);
        let mut all_active = true;
        for &(x, z) in strings {
            if ((x[w] | z[w]) & bit) == 0 {
                all_active = false;
                break;
            }
        }
        if !all_active {
            continue;
        }
        let mut g: [Vec<([u64; NW], [u64; NW])>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut sup = [[0u64; NW]; 3];
        for &(mut x, mut z) in strings {
            let xb = (x[w] >> (q & 63)) & 1;
            let zb = (z[w] >> (q & 63)) & 1;
            let branch = match (xb, zb) {
                (1, 0) => 0,
                (1, 1) => 1,
                _ => 2,
            };
            x[w] &= !bit;
            z[w] &= !bit;
            for ww in 0..NW {
                sup[branch][ww] |= x[ww] | z[ww];
            }
            g[branch].push((x, z));
        }
        let mut disjoint = true;
        for ww in 0..NW {
            if (sup[0][ww] & sup[1][ww]) != 0
                || (sup[0][ww] & sup[2][ww]) != 0
                || (sup[1][ww] & sup[2][ww]) != 0
            {
                disjoint = false;
                break;
            }
        }
        if !disjoint {
            continue;
        }
        let mut local_edges = HashSet::new();
        let mut ok = true;
        for b in 0..3 {
            let sub_q: Vec<usize> = qubits
                .iter()
                .copied()
                .filter(|&qq| (sup[b][qq >> 6] >> (qq & 63)) & 1 != 0)
                .collect();
            match extract_ternary_tree_edges_rec(&g[b], &sub_q, &mut local_edges) {
                Some(Some(child_root)) => {
                    let e = if q < child_root {
                        (q, child_root)
                    } else {
                        (child_root, q)
                    };
                    local_edges.insert(e);
                }
                Some(None) => {}
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            edges.extend(local_edges);
            return Some(Some(q));
        }
    }
    None
}

fn sector_tree_edges<const NW: usize, const TW: usize, const MW: usize>(
    st: &State<NW, TW, MW>,
    prob: &Problem,
    spin: usize,
    sector_qs: &[usize],
) -> Option<HashSet<(usize, usize)>> {
    let sites = prob.l * prob.l;
    let mut mask = [0u64; NW];
    for &q in sector_qs {
        mask[q >> 6] |= 1u64 << (q & 63);
    }
    let mut strings = Vec::with_capacity(2 * sites);
    for site in 0..sites {
        for k in 0..2 {
            let m = (site * 2 + spin) * 2 + k;
            let mut x = [0u64; NW];
            let mut z = [0u64; NW];
            for w in 0..NW {
                x[w] = st.mx[m][w] & mask[w];
                z[w] = st.mz[m][w] & mask[w];
            }
            strings.push((x, z));
        }
    }
    let mut edges = HashSet::new();
    extract_ternary_tree_edges_rec(&strings, sector_qs, &mut edges).map(|_| edges)
}

/// Check whether the spin sector (`spin` in {0, 1}) restricted to its qubit block `sector_qs`
/// forms a ternary tree.
fn sector_is_ternary_tree<const NW: usize, const TW: usize, const MW: usize>(
    st: &State<NW, TW, MW>,
    prob: &Problem,
    spin: usize,
    sector_qs: &[usize],
) -> bool {
    let sites = prob.l * prob.l;
    let mut mask = [0u64; NW];
    for &q in sector_qs {
        mask[q >> 6] |= 1u64 << (q & 63);
    }
    let mut strings = Vec::with_capacity(2 * sites);
    for site in 0..sites {
        for k in 0..2 {
            let m = (site * 2 + spin) * 2 + k;
            let mut x = [0u64; NW];
            let mut z = [0u64; NW];
            for w in 0..NW {
                x[w] = st.mx[m][w] & mask[w];
                z[w] = st.mz[m][w] & mask[w];
            }
            strings.push((x, z));
        }
    }
    is_ternary_tree_rec(&strings, sector_qs)
}

/// Check whether two qubits `a` and `b` share at least one Hamiltonian term in `st`.
#[inline]
fn qubits_co_occur<const NW: usize, const TW: usize, const MW: usize>(
    st: &State<NW, TW, MW>,
    a: usize,
    b: usize,
) -> bool {
    let mut mask = st.q_wmask[a] & st.q_wmask[b];
    while mask != 0 {
        let w = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        if ((st.qx[a][w] | st.qz[a][w]) & (st.qx[b][w] | st.qz[b][w])) != 0 {
            return true;
        }
    }
    false
}

/// Check whether 2-qubit Clifford C(P_a, Q_b) leaves EVERY Hamiltonian term Pauli string unchanged
/// (i.e., commutes with every Hamiltonian term) and also count how many Hamiltonian terms change
/// support or Pauli string.
fn classify_2q_term_action<const NW: usize, const TW: usize, const MW: usize>(
    st: &State<NW, TW, MW>,
    a: usize,
    b: usize,
    p: u8,
    q: u8,
) -> (usize, usize, usize, bool, bool) {
    let (pax, paz) = pauli_masks(p);
    let (qbx, qbz) = pauli_masks(q);
    let mut active = st.q_wmask[a] | st.q_wmask[b];
    let mut terms_changed_pauli = 0usize;
    let mut terms_wt_inc = 0usize;
    let mut terms_wt_dec = 0usize;
    let mut any_anti_a = false;
    let mut any_anti_b = false;

    while active != 0 {
        let w = active.trailing_zeros() as usize;
        active &= active - 1;
        let xa = st.qx[a][w];
        let za = st.qz[a][w];
        let xb = st.qx[b][w];
        let zb = st.qz[b][w];

        let anti_a = (xa & paz) ^ (za & pax);
        let anti_b = (xb & qbz) ^ (zb & qbx);
        if anti_a != 0 {
            any_anti_a = true;
        }
        if anti_b != 0 {
            any_anti_b = true;
        }

        let nxa = xa ^ (anti_b & pax);
        let nza = za ^ (anti_b & paz);
        let nxb = xb ^ (anti_a & qbx);
        let nzb = zb ^ (anti_a & qbz);

        let diff = (xa ^ nxa) | (za ^ nza) | (xb ^ nxb) | (zb ^ nzb);
        terms_changed_pauli += diff.count_ones() as usize;

        let old_a = xa | za;
        let new_a = nxa | nza;
        let old_b = xb | zb;
        let new_b = nxb | nzb;
        // Weight change per term on qubit a + qubit b
        let inc_a = !old_a & new_a;
        let dec_a = old_a & !new_a;
        let inc_b = !old_b & new_b;
        let dec_b = old_b & !new_b;
        let net_inc = (inc_a & !dec_b) | (inc_b & !dec_a);
        let net_dec = (dec_a & !inc_b) | (dec_b & !inc_a);
        terms_wt_inc += net_inc.count_ones() as usize;
        terms_wt_dec += net_dec.count_ones() as usize;
    }

    (
        terms_changed_pauli,
        terms_wt_inc,
        terms_wt_dec,
        !any_anti_a,
        !any_anti_b,
    )
}

#[derive(Default, Clone, Copy)]
struct Counts {
    total: u64,
    neg: u64,
    zero: u64,
    pos: u64,
    min_delta: i32,
}

impl Counts {
    fn new() -> Self {
        Self {
            total: 0,
            neg: 0,
            zero: 0,
            pos: 0,
            min_delta: i32::MAX,
        }
    }
    fn record(&mut self, d: i32) {
        self.total += 1;
        if d < self.min_delta {
            self.min_delta = d;
        }
        if d < 0 {
            self.neg += 1;
        } else if d == 0 {
            self.zero += 1;
        } else {
            self.pos += 1;
        }
    }
}

pub fn run_exact_clifford_audit<const NW: usize, const TW: usize, const MW: usize>(
    prob: &Problem,
    sp6: &Sp6Table,
    path: &Path,
    threads: usize,
) {
    assert_eq!(prob.mode, Mode::FullSpin, "Audit requires FullSpin mode");
    let t_start = Instant::now();
    let mut st = State::<NW, TW, MW>::load_from_file(prob, path)
        .expect("failed to load mapping file for audit");
    let exact_cost = st.verify_exact(prob).expect("mapping failed exact validity check");
    st.sync_to_qubit_view();

    let l = prob.l;
    let n = prob.n_qubits;
    let n1 = l * l;
    let n_majs = prob.n_majs;

    println!("================================================================================");
    println!("EXACT CLIFFORD & MAJORANA NEIGHBORHOOD AUDIT");
    println!("  File: {:?}  |  L = {}  |  n = {} qubits  |  K = {} terms  |  cost = {}", path, l, n, prob.terms.len(), exact_cost);
    println!("================================================================================");

    // 0. Spin-sector detection and basic statistics
    let mut q_spin = vec![1usize; n];
    let mut spin0_qs = Vec::new();
    let mut spin1_qs = Vec::new();
    for q in 0..n {
        let w = q >> 6;
        let bit = 1u64 << (q & 63);
        let mut touched_s0 = false;
        for site in 0..n1 {
            for k in 0..2 {
                let m = (site * 2) * 2 + k;
                if ((st.mx[m][w] | st.mz[m][w]) & bit) != 0 {
                    touched_s0 = true;
                    break;
                }
            }
            if touched_s0 {
                break;
            }
        }
        if touched_s0 {
            q_spin[q] = 0;
            spin0_qs.push(q);
        } else {
            q_spin[q] = 1;
            spin1_qs.push(q);
        }
    }
    let spin_separated = spin0_qs.len() == n1 && spin1_qs.len() == n1;
    let mut tree_edges_all: HashSet<(usize, usize)> = HashSet::new();
    if let Some(e0) = if spin_separated {
        sector_tree_edges(&st, prob, 0, &spin0_qs)
    } else {
        None
    } {
        tree_edges_all.extend(e0);
    }
    if let Some(e1) = if spin_separated {
        sector_tree_edges(&st, prob, 1, &spin1_qs)
    } else {
        None
    } {
        tree_edges_all.extend(e1);
    }
    let s0_tree = spin_separated && sector_is_ternary_tree(&st, prob, 0, &spin0_qs);
    let s1_tree = spin_separated && sector_is_ternary_tree(&st, prob, 1, &spin1_qs);

    // Term breakdown (hop, num, hub) & weight-1 number count & max Maj weight
    let mut hop_cost = 0i32;
    let mut num_cost = 0i32;
    let mut hub_cost = 0i32;
    let mut n_hop_terms = 0usize;
    let mut max_hop_wt = 0i32;
    let mut wt1_num_s0 = 0usize;
    let mut wt1_num_s1 = 0usize;
    for (ti, term) in prob.terms.iter().enumerate() {
        let wt = st.twt[ti];
        if term.len == 4 {
            hub_cost += wt;
        } else {
            let m0 = term.majs[0] as usize;
            let m1 = term.majs[1] as usize;
            if (m0 >> 1) == (m1 >> 1) {
                num_cost += wt;
                let spin = (m0 >> 1) & 1;
                if wt == 1 {
                    if spin == 0 {
                        wt1_num_s0 += 1;
                    } else {
                        wt1_num_s1 += 1;
                    }
                }
            } else {
                hop_cost += wt;
                n_hop_terms += 1;
                if wt > max_hop_wt {
                    max_hop_wt = wt;
                }
            }
        }
    }
    let mut max_s0_maj_wt = 0u32;
    for site in 0..n1 {
        for k in 0..2 {
            let m = (site * 2) * 2 + k;
            let mut wt = 0u32;
            for w in 0..NW {
                wt += (st.mx[m][w] | st.mz[m][w]).count_ones();
            }
            if wt > max_s0_maj_wt {
                max_s0_maj_wt = wt;
            }
        }
    }
    // Check single-Pauli qubits on Hamiltonian terms
    let mut single_pauli_qs = Vec::new();
    for q in 0..n {
        let c = st.q_cnt[q];
        let nonzero_types = (c[0] > 0) as usize + (c[1] > 0) as usize + (c[2] > 0) as usize;
        if nonzero_types <= 1 {
            single_pauli_qs.push((q, q_spin[q], c));
        }
    }

    println!("[0] STRUCTURE SUMMARY:");
    println!(
        "    spin_separated = {} (|Q_0|={}, |Q_1|={}) | is_ternary_tree(Q_0) = {}, is_ternary_tree(Q_1) = {}",
        spin_separated,
        spin0_qs.len(),
        spin1_qs.len(),
        s0_tree,
        s1_tree
    );
    println!(
        "    cost breakdown: total = {} = hop {} + num {} + hub {} | avg_hop = {:.4}, max_hop = {}",
        exact_cost,
        hop_cost,
        num_cost,
        hub_cost,
        hop_cost as f64 / n_hop_terms as f64,
        max_hop_wt
    );
    println!(
        "    wt(N_u)=1 counts: spin0 = {}/{}, spin1 = {}/{} | max single-spin Majorana wt D = {}",
        wt1_num_s0, n1, wt1_num_s1, n1, max_s0_maj_wt
    );
    println!(
        "    qubits using <= 1 Pauli type across all Hamiltonian terms ({}): {:?}",
        single_pauli_qs.len(),
        single_pauli_qs
    );

    // =========================================================================
    // 1. ALL C(n, 2) x 9 TWO-QUBIT CLIFFORD ENTANGLING MOVES
    // =========================================================================
    let mut c2_all = Counts::new();
    let mut c2_within = Counts::new();
    let mut c2_within_s0 = Counts::new();
    let mut c2_within_s1 = Counts::new();
    let mut c2_cross = Counts::new();

    // Detailed classification of delta == 0 two-qubit moves
    let mut z2_term_identity_within = 0u64;
    let mut z2_term_identity_cross = 0u64;
    let mut z2_active_tree_pres_within = 0u64;
    let mut z2_active_nontree_within = 0u64;
    let mut z2_tree_edge_within = 0u64;
    let mut z2_non_tree_edge_within = 0u64;
    let mut z2_active_cross = 0u64;
    let mut z2_cooccur_within = 0u64;
    let mut z2_non_cooccur_within = 0u64;
    let mut z2_one_pauli_only_within = 0u64;
    let mut z2_moves_sample: Vec<(usize, usize, u8, u8, bool, bool, usize, usize, bool)> = Vec::new();

    for a in 0..n {
        for b in (a + 1)..n {
            let d9 = st.eval_pair_9(a, b);
            let same_spin = q_spin[a] == q_spin[b];
            for p in 0..3u8 {
                for q in 0..3u8 {
                    let d = d9[p as usize][q as usize];
                    c2_all.record(d);
                    if same_spin {
                        c2_within.record(d);
                        if q_spin[a] == 0 {
                            c2_within_s0.record(d);
                        } else {
                            c2_within_s1.record(d);
                        }
                    } else {
                        c2_cross.record(d);
                    }
                    if d == 0 {
                        let co = qubits_co_occur(&st, a, b);
                        let (n_chg, n_inc, n_dec, comm_a, comm_b) =
                            classify_2q_term_action(&st, a, b, p, q);
                        assert_eq!(n_inc, n_dec, "delta=0 must have equal weight inc/dec");
                        let term_id = n_chg == 0;
                        if same_spin {
                            if tree_edges_all.contains(&(a, b)) {
                                z2_tree_edge_within += 1;
                            } else {
                                z2_non_tree_edge_within += 1;
                            }
                            if co {
                                z2_cooccur_within += 1;
                            } else {
                                z2_non_cooccur_within += 1;
                            }
                            if comm_a || comm_b {
                                z2_one_pauli_only_within += 1;
                            }
                            if term_id {
                                z2_term_identity_within += 1;
                            } else {
                                let mut tmp = st.clone();
                                tmp.apply_clifford_2q(a, b, p, q);
                                tmp.sync_to_maj_view(prob);
                                assert_eq!(tmp.cost, exact_cost);
                                let sector_qs = if q_spin[a] == 0 { &spin0_qs } else { &spin1_qs };
                                let still_tree = sector_is_ternary_tree(&tmp, prob, q_spin[a], sector_qs);
                                if still_tree {
                                    z2_active_tree_pres_within += 1;
                                } else {
                                    z2_active_nontree_within += 1;
                                }
                                if z2_moves_sample.len() < 12 {
                                    z2_moves_sample.push((
                                        a, b, p, q, same_spin, co, n_chg, n_inc, still_tree,
                                    ));
                                }
                            }
                        } else {
                            if term_id {
                                z2_term_identity_cross += 1;
                            } else {
                                z2_active_cross += 1;
                            }
                            if z2_moves_sample.len() < 12 {
                                z2_moves_sample.push((
                                    a, b, p, q, same_spin, co, n_chg, n_inc, false,
                                ));
                            }
                        }
                    }
                }
            }
        }
    }

    println!("\n[1] ALL C(n,2) x 9 TWO-QUBIT CLIFFORD ENTANGLING MOVES:");
    println!(
        "    ALL       : total = {:>9} | delta<0 = {:>4} | delta==0 = {:>6} | delta>0 = {:>9} | min_delta = {:+}",
        c2_all.total, c2_all.neg, c2_all.zero, c2_all.pos, c2_all.min_delta
    );
    println!(
        "    Within-sp : total = {:>9} | delta<0 = {:>4} | delta==0 = {:>6} | delta>0 = {:>9} | min_delta = {:+} (spin0 zero={}, spin1 zero={})",
        c2_within.total, c2_within.neg, c2_within.zero, c2_within.pos, c2_within.min_delta,
        c2_within_s0.zero, c2_within_s1.zero
    );
    println!(
        "    Cross-spin: total = {:>9} | delta<0 = {:>4} | delta==0 = {:>6} | delta>0 = {:>9} | min_delta = {:+}",
        c2_cross.total, c2_cross.neg, c2_cross.zero, c2_cross.pos, c2_cross.min_delta
    );
    println!("    Equal-cost (delta==0) algebraic breakdown:");
    println!(
        "      Within-spin ({}): term-identity = {}, active tree-preserving = {}, active non-tree = {}",
        c2_within.zero, z2_term_identity_within, z2_active_tree_pres_within, z2_active_nontree_within
    );
    println!(
        "        (adjacent tree edges = {}, non-adjacent pairs = {}, co-occurring = {}, non-co-occurring = {}, single-Pauli qubit = {})",
        z2_tree_edge_within, z2_non_tree_edge_within, z2_cooccur_within, z2_non_cooccur_within, z2_one_pauli_only_within
    );
    println!(
        "      Cross-spin  ({}): term-identity (commutes with all H terms) = {}, active = {}",
        c2_cross.zero, z2_term_identity_cross, z2_active_cross
    );
    for &(a, b, p, q, same, co, n_chg, n_inc, tree) in &z2_moves_sample {
        println!(
            "        example: ({},{}) CP({},{}) same_spin={} co_occur={} changed_terms={} wt_swaps=+/-{} still_tree={}",
            a, b, pauli_char(p), pauli_char(q), same, co, n_chg, n_inc, tree
        );
    }

    // =========================================================================
    // 2. ALL CONNECTED 3-QUBIT TRIPLES IN EXACT TERM CO-OCCURRENCE GRAPH G_co
    //    x ALL 1,119 NON-TRIVIAL COSETS OF Sp(6, F2) / (Local^3 x S_3)
    // =========================================================================
    let n_1gate = sp6.cosets.iter().skip(1).filter(|c| c.gates.len() == 1).count();
    let n_3q_cosets = sp6.cosets.iter().skip(1).filter(|c| c.gates.len() >= 2).count();
    assert_eq!(sp6.cosets.len(), 1120);
    assert_eq!(n_1gate, 27);
    assert_eq!(n_3q_cosets, 1092);

    // Build exact term co-occurrence graph G_co
    let mut adj_mat = vec![false; n * n];
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut n_edges_co = 0usize;
    let mut n_edges_within = 0usize;
    let mut n_edges_cross = 0usize;
    for a in 0..n {
        for b in (a + 1)..n {
            if qubits_co_occur(&st, a, b) {
                adj_mat[a * n + b] = true;
                adj_mat[b * n + a] = true;
                adj[a].push(b);
                adj[b].push(a);
                n_edges_co += 1;
                if q_spin[a] == q_spin[b] {
                    n_edges_within += 1;
                } else {
                    n_edges_cross += 1;
                }
            }
        }
    }

    // Enumerate ALL unique connected triples {a < b < c} in G_co (induced subgraph has >= 2 edges)
    let mut conn_triples: Vec<(usize, usize, usize)> = Vec::new();
    let mut n_triangles = 0u64;
    let mut n_wedges = 0u64;
    let mut n_tri_within = 0u64;
    let mut n_tri_cross = 0u64;
    for a in 0..n {
        for b in (a + 1)..n {
            let e_ab = adj_mat[a * n + b];
            if e_ab {
                // Any c > b adjacent to a OR b forms a connected triple
                for c in (b + 1)..n {
                    let e_ac = adj_mat[a * n + c];
                    let e_bc = adj_mat[b * n + c];
                    if e_ac || e_bc {
                        conn_triples.push((a, b, c));
                        if e_ac && e_bc {
                            n_triangles += 1;
                        } else {
                            n_wedges += 1;
                        }
                        if q_spin[a] == q_spin[b] && q_spin[b] == q_spin[c] {
                            n_tri_within += 1;
                        } else {
                            n_tri_cross += 1;
                        }
                    }
                }
            } else {
                // If (a,b) is not an edge, need c > b adjacent to BOTH a and b
                // (Wait: what if the center of the wedge is a or b? Handled when a < b < c has e_ab=true or when center is a with e_ab,e_ac!)
                // Check all 3 edges: e_ab=false => connected iff e_ac && e_bc!
                let nb_a = &adj[a];
                for &c in nb_a {
                    if c > b && adj_mat[b * n + c] {
                        conn_triples.push((a, b, c));
                        n_wedges += 1;
                        if q_spin[a] == q_spin[b] && q_spin[b] == q_spin[c] {
                            n_tri_within += 1;
                        } else {
                            n_tri_cross += 1;
                        }
                    }
                }
            }
        }
    }

    let t_sp6 = Instant::now();
    let n_tri = conn_triples.len();
    let n_thr = threads.max(1).min(n_tri.max(1));
    let chunk_size = (n_tri + n_thr - 1) / n_thr;

    #[derive(Default)]
    struct Sp6Agg {
        min_all: i32,
        neg_all: u64,
        zero_all: u64,
        pos_all: u64,
        min_3q: i32,
        neg_3q: u64,
        zero_3q: u64,
        pos_3q: u64,
        zero_all_within: u64,
        zero_all_cross: u64,
        zero_3q_within: u64,
        zero_3q_cross: u64,
        triples_with_zero_all: u64,
        triples_with_zero_3q: u64,
        zero_3q_triples: Vec<(usize, usize, usize)>,
    }

    let mut partials: Vec<Sp6Agg> = (0..n_thr)
        .map(|_| Sp6Agg {
            min_all: i32::MAX,
            min_3q: i32::MAX,
            ..Default::default()
        })
        .collect();

    std::thread::scope(|s| {
        for (tid, agg) in partials.iter_mut().enumerate() {
            let start = tid * chunk_size;
            let end = (start + chunk_size).min(n_tri);
            let slice = &conn_triples[start..end];
            let st_ref = &st;
            let q_spin_ref = &q_spin;
            s.spawn(move || {
                for &(a, b, c) in slice {
                    let (ma, na, za, pa, m3, n3, z3, p3) = sp6.audit_triple_all(st_ref, a, b, c);
                    if ma < agg.min_all {
                        agg.min_all = ma;
                    }
                    agg.neg_all += na;
                    agg.zero_all += za;
                    agg.pos_all += pa;
                    if m3 < agg.min_3q {
                        agg.min_3q = m3;
                    }
                    agg.neg_3q += n3;
                    agg.zero_3q += z3;
                    agg.pos_3q += p3;
                    let within = q_spin_ref[a] == q_spin_ref[b] && q_spin_ref[b] == q_spin_ref[c];
                    if within {
                        agg.zero_all_within += za;
                        agg.zero_3q_within += z3;
                    } else {
                        agg.zero_all_cross += za;
                        agg.zero_3q_cross += z3;
                    }
                    if za > 0 {
                        agg.triples_with_zero_all += 1;
                    }
                    if z3 > 0 {
                        agg.triples_with_zero_3q += 1;
                        agg.zero_3q_triples.push((a, b, c));
                    }
                }
            });
        }
    });

    let mut tot = Sp6Agg {
        min_all: i32::MAX,
        min_3q: i32::MAX,
        ..Default::default()
    };
    for p in partials {
        tot.min_all = tot.min_all.min(p.min_all);
        tot.neg_all += p.neg_all;
        tot.zero_all += p.zero_all;
        tot.pos_all += p.pos_all;
        tot.min_3q = tot.min_3q.min(p.min_3q);
        tot.neg_3q += p.neg_3q;
        tot.zero_3q += p.zero_3q;
        tot.pos_3q += p.pos_3q;
        tot.zero_all_within += p.zero_all_within;
        tot.zero_all_cross += p.zero_all_cross;
        tot.zero_3q_within += p.zero_3q_within;
        tot.zero_3q_cross += p.zero_3q_cross;
        tot.triples_with_zero_all += p.triples_with_zero_all;
        tot.triples_with_zero_3q += p.triples_with_zero_3q;
        tot.zero_3q_triples.extend(p.zero_3q_triples);
    }

    // Classify every equal-cost genuine 3-qubit coset (gates.len() >= 2):
    // does it preserve ternary-tree structure and does it act on a connected 3-node subtree?
    let mut z3_tree_pres = 0u64;
    let mut z3_nontree = 0u64;
    let mut z3_subtree_connected = 0u64;
    let mut z3_subtree_disconnected = 0u64;
    for &(a, b, c) in &tot.zero_3q_triples {
        let same_spin = q_spin[a] == q_spin[b] && q_spin[b] == q_spin[c];
        let e_cnt = (tree_edges_all.contains(&(a, b)) as usize)
            + (tree_edges_all.contains(&(a, c)) as usize)
            + (tree_edges_all.contains(&(b, c)) as usize);
        let is_subtree = e_cnt == 2;
        for (idx, coset) in sp6.cosets.iter().enumerate().skip(1) {
            if coset.gates.len() < 2 {
                continue;
            }
            let mut tmp = st.clone();
            sp6.apply_coset(&mut tmp, a, b, c, idx);
            if tmp.cost == exact_cost {
                if is_subtree {
                    z3_subtree_connected += 1;
                } else {
                    z3_subtree_disconnected += 1;
                }
                if same_spin {
                    tmp.sync_to_maj_view(prob);
                    let sector_qs = if q_spin[a] == 0 { &spin0_qs } else { &spin1_qs };
                    if sector_is_ternary_tree(&tmp, prob, q_spin[a], sector_qs) {
                        z3_tree_pres += 1;
                    } else {
                        z3_nontree += 1;
                    }
                } else {
                    z3_nontree += 1;
                }
            }
        }
    }

    let total_all_evals = (n_tri as u64) * 1119;
    let total_3q_evals = (n_tri as u64) * 1092;
    assert_eq!(tot.neg_all + tot.zero_all + tot.pos_all, total_all_evals);
    assert_eq!(tot.neg_3q + tot.zero_3q + tot.pos_3q, total_3q_evals);

    println!("\n[2] ALL CONNECTED 3-QUBIT TRIPLES IN EXACT TERM CO-OCCURRENCE GRAPH G_co x Sp(6, F2)/(Local^3 x S_3):");
    println!(
        "    G_co edges: {} total ({} within-spin, {} cross-spin)",
        n_edges_co, n_edges_within, n_edges_cross
    );
    println!(
        "    Connected triples {{a<b<c}}: {} total ({} triangles, {} 2-edge wedges; {} within-spin, {} cross-spin) [{:.2}s]",
        n_tri, n_triangles, n_wedges, n_tri_within, n_tri_cross, t_sp6.elapsed().as_secs_f64()
    );
    println!(
        "    All 1,119 non-trivial cosets : total = {:>12} | delta<0 = {:>4} | delta==0 = {:>8} | delta>0 = {:>12} | min_delta = {:+}",
        total_all_evals, tot.neg_all, tot.zero_all, tot.pos_all, tot.min_all
    );
    println!(
        "      (within-spin zero = {}, cross-spin zero = {}; triples having >=1 zero coset = {})",
        tot.zero_all_within, tot.zero_all_cross, tot.triples_with_zero_all
    );
    println!(
        "    Genuine 3q (1,092 cosets)    : total = {:>12} | delta<0 = {:>4} | delta==0 = {:>8} | delta>0 = {:>12} | min_delta = {:+}",
        total_3q_evals, tot.neg_3q, tot.zero_3q, tot.pos_3q, tot.min_3q
    );
    println!(
        "      (within-spin zero = {}, cross-spin zero = {}; triples having >=1 zero genuine-3q coset = {})",
        tot.zero_3q_within, tot.zero_3q_cross, tot.triples_with_zero_3q
    );
    println!(
        "      (genuine-3q equal-cost breakdown: tree-preserving = {}, non-tree = {}; on 3-node tree path = {}, non-path = {})",
        z3_tree_pres, z3_nontree, z3_subtree_connected, z3_subtree_disconnected
    );

    // For L = 8 (n = 128), C(128, 3) = 341,376 is also fast enough to check ALL triples!
    if n <= 128 {
        let t_all3 = Instant::now();
        let mut all_triples: Vec<(usize, usize, usize)> = Vec::with_capacity(n * (n - 1) * (n - 2) / 6);
        for a in 0..n {
            for b in (a + 1)..n {
                for c in (b + 1)..n {
                    all_triples.push((a, b, c));
                }
            }
        }
        let na_tri = all_triples.len();
        let n_thr2 = threads.max(1).min(na_tri.max(1));
        let cs2 = (na_tri + n_thr2 - 1) / n_thr2;
        let mut p2: Vec<(i32, u64, u64, u64, u64, u64, u64)> = vec![(i32::MAX, 0, 0, 0, 0, 0, 0); n_thr2];
        std::thread::scope(|s| {
            for (tid, slot) in p2.iter_mut().enumerate() {
                let start = tid * cs2;
                let end = (start + cs2).min(na_tri);
                let sl = &all_triples[start..end];
                let st_ref = &st;
                s.spawn(move || {
                    for &(a, b, c) in sl {
                        let (ma, na, za, pa, _m3, n3, z3, p3) = sp6.audit_triple_all(st_ref, a, b, c);
                        if ma < slot.0 {
                            slot.0 = ma;
                        }
                        slot.1 += na;
                        slot.2 += za;
                        slot.3 += pa;
                        slot.4 += n3;
                        slot.5 += z3;
                        slot.6 += p3;
                    }
                });
            }
        });
        let (mut ma, mut na, mut za, mut pa, mut n3, mut z3, mut p3) = (i32::MAX, 0, 0, 0, 0, 0, 0);
        for s in p2 {
            ma = ma.min(s.0);
            na += s.1;
            za += s.2;
            pa += s.3;
            n3 += s.4;
            z3 += s.5;
            p3 += s.6;
        }
        println!(
            "    [BONUS L={l}] ALL C({n},3) = {} triples x 1,119 cosets = {} evals [{:.2}s]: delta<0 = {}, delta==0 = {} (3q-only {}), delta>0 = {}, min_delta = {:+}",
            na_tri, (na_tri as u64) * 1119, t_all3.elapsed().as_secs_f64(), na, za, z3, pa, ma
        );
        let _ = (n3, p3);
    }

    // =========================================================================
    // 3. OTHER NEIGHBORHOODS: MAJORANA SWAPS, MODE SWAPS, 4-MAJ REFLECTIONS,
    //    AND TERM-GUIDED k-QUBIT SYMPLECTIC TRANSVECTIONS
    // =========================================================================
    st.sync_to_maj_view(prob);

    // 3a. Single-mode Majorana swaps (gamma <-> gamma')
    let mut c_single_maj = Counts::new();
    for u in 0..prob.n_modes {
        let d = st.eval_even_reflection(prob, &[2 * u, 2 * u + 1]);
        c_single_maj.record(d);
    }

    // 3b. Bond-adjacent Majorana pair swaps (both spins)
    let mut c_bond_maj = Counts::new();
    for &(u, v) in &prob.bonds {
        for sp in 0..2 {
            let bu = (u * 2 + sp) * 2;
            let bv = (v * 2 + sp) * 2;
            for ku in 0..2 {
                for kv in 0..2 {
                    let d = st.eval_even_reflection(prob, &[bu + ku, bv + kv]);
                    c_bond_maj.record(d);
                }
            }
        }
    }

    // 3c. All pairwise Majorana swaps C(4L^2, 2)
    let mut c_all_maj = Counts::new();
    for m1 in 0..n_majs {
        for m2 in (m1 + 1)..n_majs {
            let d = st.eval_even_reflection(prob, &[m1, m2]);
            c_all_maj.record(d);
        }
    }

    // 3d. Adjacent-bond mode swaps (untwisted + twisted) + same-site spin swaps
    let mut c_local_mode = Counts::new();
    let mut tmp_st = st.clone();
    for &(u, v) in &prob.bonds {
        for sp in 0..2 {
            let mu = u * 2 + sp;
            let mv = v * 2 + sp;
            for &twist in &[false, true] {
                let d1 = tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
                let d2 = tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
                let d = d1 + d2;
                c_local_mode.record(d);
                tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
                tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
            }
        }
    }
    for u in 0..n1 {
        let mu = u * 2;
        let mv = u * 2 + 1;
        for &twist in &[false, true] {
            let d1 = tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
            let d2 = tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
            let d = d1 + d2;
            c_local_mode.record(d);
            tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
            tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
        }
    }

    // 3e. All-pairs mode swaps (untwisted + twisted): 2 * C(2L^2, 2)
    let mut c_all_mode = Counts::new();
    for mu in 0..prob.n_modes {
        for mv in (mu + 1)..prob.n_modes {
            for &twist in &[false, true] {
                let d1 = tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
                let d2 = tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
                let d = d1 + d2;
                c_all_mode.record(d);
                tmp_st.apply_even_reflection(prob, &[2 * mu + 1, if twist { 2 * mv } else { 2 * mv + 1 }]);
                tmp_st.apply_even_reflection(prob, &[2 * mu, if twist { 2 * mv + 1 } else { 2 * mv }]);
            }
        }
    }
    assert_eq!(tmp_st.cost, exact_cost);

    // 3f. 4-Majorana reflections: on-site, bond (both spins), and plaquette (both spins, all 16 corner choices)
    let mut c_4maj_site = Counts::new();
    for u in 0..n1 {
        let b = u * 4;
        c_4maj_site.record(st.eval_even_reflection(prob, &[b, b + 1, b + 2, b + 3]));
    }
    let mut c_4maj_bond = Counts::new();
    for &(u, v) in &prob.bonds {
        for sp in 0..2 {
            let bu = (u * 2 + sp) * 2;
            let bv = (v * 2 + sp) * 2;
            c_4maj_bond.record(st.eval_even_reflection(prob, &[bu, bu + 1, bv, bv + 1]));
        }
    }
    let mut c_4maj_plaq = Counts::new();
    for &[u0, u1, u2, u3] in &prob.plaquettes {
        for sp in 0..2 {
            let b0 = (u0 * 2 + sp) * 2;
            let b1 = (u1 * 2 + sp) * 2;
            let b2 = (u2 * 2 + sp) * 2;
            let b3 = (u3 * 2 + sp) * 2;
            for bits in 0..16usize {
                let s = [
                    b0 + (bits & 1),
                    b1 + ((bits >> 1) & 1),
                    b2 + ((bits >> 2) & 1),
                    b3 + ((bits >> 3) & 1),
                ];
                c_4maj_plaq.record(st.eval_even_reflection(prob, &s));
            }
        }
    }

    // 3g. Term-guided k-qubit symplectic transvections (deduplicated unique Pauli generators V!)
    // - Full-term transvections (3 <= w <= 12, flip 1 qubit to alternate Pauli: 2*w per term)
    // - 3-qubit sub-support transvections (all C(w, 3) x 6 per term with w >= 3)
    // - 4-qubit sub-support transvections (all C(w, 4) x 8 per term with w >= 4)
    let mut c_trans_full = Counts::new();
    let mut c_trans_sub3 = Counts::new();
    let mut c_trans_sub4 = Counts::new();
    let mut seen_full: HashSet<Vec<(usize, u8)>> = HashSet::new();
    let mut seen_sub3: HashSet<[(usize, u8); 3]> = HashSet::new();
    let mut seen_sub4: HashSet<[(usize, u8); 4]> = HashSet::new();

    let mut sq = Vec::with_capacity(32);
    let mut sp = Vec::with_capacity(32);
    let mut vq = [0usize; 16];
    let mut vp = [0u8; 16];

    for t in 0..st.n_terms {
        st.term_support_qview(t, &mut sq, &mut sp);
        let w = sq.len();
        if w < 3 {
            continue;
        }
        if w <= 12 {
            for j in 0..w {
                vq[j] = sq[j];
                vp[j] = sp[j];
            }
            for flip in 0..w {
                let orig = sp[flip];
                for alt in 0..3u8 {
                    if alt == orig {
                        continue;
                    }
                    vp[flip] = alt;
                    let key: Vec<(usize, u8)> = (0..w).map(|j| (vq[j], vp[j])).collect();
                    if seen_full.insert(key) {
                        c_trans_full.record(st.eval_transvection_k(&vq[..w], &vp[..w]));
                    }
                }
                vp[flip] = orig;
            }
        }
        for i in 0..w {
            for j in (i + 1)..w {
                for k in (j + 1)..w {
                    let qs = [sq[i], sq[j], sq[k]];
                    let base = [sp[i], sp[j], sp[k]];
                    for flip in 0..3 {
                        for alt in 0..3u8 {
                            if alt == base[flip] {
                                continue;
                            }
                            let mut ps = base;
                            ps[flip] = alt;
                            let key = [(qs[0], ps[0]), (qs[1], ps[1]), (qs[2], ps[2])];
                            if seen_sub3.insert(key) {
                                c_trans_sub3.record(st.eval_transvection_k(&qs, &ps));
                            }
                        }
                    }
                }
            }
        }
        if w >= 4 {
            for i in 0..w {
                for j in (i + 1)..w {
                    for k in (j + 1)..w {
                        for r in (k + 1)..w {
                            let qs = [sq[i], sq[j], sq[k], sq[r]];
                            let base = [sp[i], sp[j], sp[k], sp[r]];
                            for flip in 0..4 {
                                for alt in 0..3u8 {
                                    if alt == base[flip] {
                                        continue;
                                    }
                                    let mut ps = base;
                                    ps[flip] = alt;
                                    let key = [
                                        (qs[0], ps[0]),
                                        (qs[1], ps[1]),
                                        (qs[2], ps[2]),
                                        (qs[3], ps[3]),
                                    ];
                                    if seen_sub4.insert(key) {
                                        c_trans_sub4.record(st.eval_transvection_k(&qs, &ps));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    println!("\n[3] MAJORANA-SIDE & TERM-GUIDED TRANSVECTION NEIGHBORHOODS:");
    let print_row = |name: &str, c: Counts| {
        println!(
            "    {:<36}: total = {:>8} | delta<0 = {:>4} | delta==0 = {:>6} | delta>0 = {:>8} | min_delta = {:+}",
            name, c.total, c.neg, c.zero, c.pos, c.min_delta
        );
    };
    print_row("Single-mode Majorana swaps (g<->g')", c_single_maj);
    print_row("Bond-adjacent Majorana swaps", c_bond_maj);
    print_row("All pairwise Majorana swaps C(4N,2)", c_all_maj);
    print_row("Local bond + same-site mode swaps", c_local_mode);
    print_row("All-pairs mode swaps 2*C(2N,2)", c_all_mode);
    print_row("4-Majorana on-site reflections", c_4maj_site);
    print_row("4-Majorana bond reflections", c_4maj_bond);
    print_row("4-Majorana plaquette reflections", c_4maj_plaq);
    print_row("Term-guided full-term transv (3<=w<=12)", c_trans_full);
    print_row("Term-guided 3q sub-support transv", c_trans_sub3);
    print_row("Term-guided 4q sub-support transv", c_trans_sub4);

    println!(
        "\nAudit completed in {:.2}s.",
        t_start.elapsed().as_secs_f64()
    );
}
