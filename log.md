# Work Log — Problem 5 (`hubbard-encoding-cost`)

Date: 2026-12-02 (revision 2026-12-04; strictly adhering to task source cutoff 2026-11-04; all code written from scratch in zero-dependency Rust and Python standard library).

---

## 1. Verified Cost Progression (`tests/check.py`, `records_version: 649e7db404ac`)

| Stage | Method / Source | $L=8$ Cost | $L=16$ Cost | Milestone | Checker Score ($V$) | Judge Points |
|---|---|---:|---:|---|---:|---:|
| Baseline ($C_b$) | Spin-blocked row-major Jordan–Wigner | 2,720 | 19,264 | L0 | 0.0000 | 0.0000 |
| Published mean | Yang et al. (arXiv:2604.17630 Table S3, 100-seed mean) | 2,534.4 | 13,254.3 | — | — | — |
| Theory zero-search | Hilbert balanced ternary tree (0 search) | 2,388 | 11,060 | L1 | 21.86 | — |
| Theory zero-SA | Outside-in disentangled Derby–Klassen | 2,160 | 10,526 | L1 | 28.6220 | 15.0000 |
| Task record ($C^*$) | Task builders' ternary-tree SA baseline | 2,127 | 10,336 | L2 | 30.0000 | 20.0000 |
| **Verified #1** | `rust_trees` initial unrooted deg-4 tree PT + 2q polish | **2,108** | 10,234 | **L3** | 32.9600 | 23.3829 |
| **Verified #2** | `rust_clifford` initial 2q Clifford + Majorana-orbit sweep | **2,108** | **10,132** | **L3** | 34.5304 | 25.1776 |
| **Verified #3** | `rust_trees` tightened Parallel Tempering (`5063 x 2`) | **2,108** | **10,126** | **L3** | 34.6233 | 25.2838 |
| **Verified #4** | `rust_trees` v4 (non-local subtree swaps + deg-2 splices + DK warm start) | **2,108** | **10,108** | **L3** | 34.9023 | 25.6026 |
| **Verified #5** | `rust_clifford` v4 (SlowAnneal + patch R&R + `Sp(6,F2)` + Tabu) | **2,108** | **10,104** | **L3** | 34.9643 | 25.6735 |
| **Verified #6** | `rust_trees` Surgical Localized Subtree Annealing (round 1) | **2,108** | **10,098** | **L3** | 35.0574 | 25.7799 |
| **Verified #7 (Final)** | `rust_trees` Surgical Localized Subtree Annealing (final) + `rust_clifford --audit-clifford` exact neighborhood audit | **2,108** | **10,094** | **L3** | **35.1196** | **25.8510** |

---

## 2. Chronological Summary of What Worked and What Didn't

### Phase 1: Package Intake & Baseline Verification
- Downloaded `tasks/hubbard-encoding-cost` (excluding `solution/**`) from `OpenPhysics-Bench/openphysics-bench`.
- Built isolated verification harness running `python3 -I check.py` in a fresh temporary directory; reproduced the exact JW baseline (`2720`, `19264`, `L0`, `score=0.0`) in `0.27 s`.

### Phase 2: Parallel Construction of Theory, Tree-Space, and Full-Clifford Engines
- **Unrooted Degree-4 Tree Engine (`code/rust_trees/`)**:
  - Formulated single-spin ternary trees as unrooted degree-$\le 4$ trees with exact $O(1)$ leaf/site/vertex swap deltas, exact $O(n)$ rerooting-DP Subtree Prune-and-Regraft (SPR), $O(n)$ degree-2 splices, and non-local subtree swaps.
  - First sweep immediately broke $C^*$ on both sizes: **`2108`** ($L=8$, `-19`) and **`10234`** ($L=16$, `-102`), verified `L3`.
- **Full-Clifford Bitset Engine (`code/rust_clifford/`)**:
  - Const-generic qubit-major `u64` bitset representation with `q_wmask` overlap skipping, $O(n)$ steepest-descent & heuristic Tabu search over all 9 two-qubit Clifford cosets, term-guided $k$-qubit symplectic transvections ($k \le 12$), and $2/4/8$-Majorana reflections $T_{u_S}$.
  - Independently matched `2108` on $L=8$ and pushed $L=16$ to **`10132`** (`-204` below $C^*$).
- **Theoretical Analysis (`code/theory/`)**:
  - Proved exact on-site minimum $4L^2$, anticommutation star/plaquette lower bounds, exact $\Omega(L^3)$ isoperimetric barrier under the all-weight-one hypothesis $\text{wt}(N_{u,s})=1$ for all $u, s$ (proved lower bounds `>= 372` / `>= 2408` / `>= 16596`; transitive-degree reference sums `400` / `2560` / `17280`), exact ternary-tree on-site barrier $\sum \text{wt}(N_u) \ge 2n_1 - D$, exact cross-spin 2-qubit Clifford barrier for single and disjoint products of cross-spin 2-qubit Cliffords on any spin-separated encoding ($\Delta C \ge 0$, strictly $\ge +2$ generically for a single gate), and constructive **$O(L^2)$ ancilla-free scaling** verified to $L = 128$ ($32{,}768$ qubits, $C/K = 4.589$).
  - Built **Outside-In Disentangled Derby–Klassen** (`derby_klassen_disentangler.py`), achieving `2160` ($L=8$) and `10526` ($L=16$) with zero SA—and observed spontaneous collapse into ternary trees.

### Phase 3: Heuristic Non-Tree & Coupled-Spin Searches (Negative Empirical Results)
1. **Heuristic Non-Tree Clifford Searches on $L = 3, 4, 8, 16$**:
   - Heuristic SA / ILS searches on $L=3, 4$ over Generalized Bravyi–Kitaev $(B, A)$ and full $\text{Sp}(2n_1, \mathbb{F}_2)$ never beat or tied the spin-separated ternary-tree optima `180` / `384` (best strictly non-tree found: `+4` on $L=3$, `+6` on $L=4$).
   - Exact BFS enumeration of all $1{,}119$ non-trivial cosets of $\text{Sp}(6, \mathbb{F}_2)/(\text{Local}^3 \rtimes S_3)$ over all connected 3-qubit triples confirmed **0 strictly improving moves** on `384` ($L=4$), `2108` ($L=8$), `10126`, `10104`, and `10094` ($L=16$).
   - Random-gauge heuristic Derby–Klassen disentangling produced genuine non-tree encodings, but at far higher cost (`842–1002` on $L=4$, `24k+` on $L=8$), and local Clifford descent drove them straight back into ternary trees.
2. **Heuristic Coupled-Spin Searches**:
   - Heuristic full $2L^2$-qubit coupled ternary-tree PT on $L=8$ (using the exact 4-body Steiner weight formula) did not beat `2108`.
   - Heuristic full spin-coupled SA/ILS (symmetric and $90^\circ$-rotated asymmetric spin trees + 2q/3q cross-spin transvections + $T_{H_u}$) on $L=2, 3, 4$ did not beat $2 \times C_{\text{1-spin}}$ (`56, 180, 384`).
   - Coordinated multi-pair cross-spin CNOTs (a disjoint product of cross-spin 2q Cliffords) on heavy $\text{wt}(N_u)=6$ sites of `2108` achieved exact `0` net on-site change (`hub -12`, `num +12`) while inflating hopping by `+137`.
3. **Gluing Four $L=8$ (`2108`) Quadrants into $L=16$**:
   - Exact enumeration over all $8^4 \times 2^4 = 65{,}536$ dihedral and orientation gluings of four copies of `2108` yielded minimum `12444`—chaining four $D=21$ trees incurs excessive cross-border distance compared to a single global $D = 27$ Corner-to-Corner Double-Funnel spine.

### Phase 4: Exact 4-Corner Laminar-DP Lower Bounds & Final Surgical Breakthrough
- Derived and machine-audited (`verify_lb_proof.py` + `exact_lb_4corner.rs`) the exact boundary-budget + 4-corner laminar-DP lower bound over all **spin-separated ternary trees**:
  - Proved exact optimality within the spin-separated ternary-tree class for $L=2$ (`56`), $L=3$ (`180`), and $L=4$ (`384`).
  - Proved exact spin-separated ternary-tree floors **`2096`** ($L=8$) and **`9938`** ($L=16$), establishing mathematically that $C_s = 1701 / 8268$ is unattainable within the spin-separated ternary-tree class.
- Audited every single internal edge of `2108` (`63/63` edges zero-surplus!) and `10104` (`249/255` edges zero-surplus, pinpointing 6 exact bloated cuts).
- Guided by this cut-profile audit, switched `rust_trees` from global heating to **Surgical Localized Subtree Annealing** (freezing zero-surplus regions while slow-annealing local bottleneck subtrees and spatial windows), breaking through **`10104 -> 10100 -> 10098 -> 10096 -> 10094`** (`250/255` edges zero-surplus, fixed-tree budget LB `10074`).
- Final isolated `tests/check.py` run on `submission/` passed in `0.26 s`: `valid=true`, `milestone=L3`, `score=35.1196`, `costs={8: 2108, 16: 10094}`.

### Phase 5: Revision Audit & Small-Lattice Witnesses (2026-12-04)
- Added exact reproducible neighborhood audit mode (`code/rust_clifford/src/audit.rs`, `--audit-clifford`) and ran it on both `submission/majoranas_L8.txt` (`2108`) and `submission/majoranas_L16.txt` (`10094`), confirming **0 strictly improving moves** across every checked neighborhood and reporting exact equal-cost ($\Delta C = 0$) counts:
  - **$L=8$ (`2108`)**: `48` equal-cost 2-qubit Cliffords out of `73,152` (`48` within-spin adjacent-tree-edge rotations, `0` cross-spin, all cross-spin $\ge +6$); `768` equal-cost moves out of `13,184,058` (`11,782` connected triples $\times$ `1,119` non-trivial $\text{Sp}(6,\mathbb{F}_2)$ cosets), decomposing into `80` genuine 3-qubit within-spin tree-path rotations (`0` cross-spin, `0` non-tree) + `688` embedded 2-qubit moves. (All $\binom{128}{3}=341{,}376$ triples $\times 1{,}119$ cosets = `381,999,744` evals also gave `0` improving moves and `6,128` equal-cost moves = `80` genuine 3q + `6,048` embedded 2q.)
  - **$L=16$ (`10094`)**: `116` equal-cost 2-qubit Cliffords out of `1,177,344` (`116` within-spin adjacent-tree-edge rotations, `0` cross-spin, all cross-spin $\ge +6$); `2,762` equal-cost moves out of `148,294,356` (`132,524` connected triples $\times$ `1,119` non-trivial $\text{Sp}(6,\mathbb{F}_2)$ cosets), decomposing into `226` genuine 3-qubit within-spin tree-path rotations (`0` cross-spin, `0` non-tree) + `2,536` embedded 2-qubit moves.
  - Confirmed `0` improving moves across single-mode Majorana swaps, all pairwise Majorana swaps, all-pairs mode swaps, on-site/bond/plaquette 4-Majorana reflections, and term-guided full/3q/4q symplectic transvections.
- Generated and independently verified attaining spin-separated ternary-tree witness mappings for $L = 2, 3, 4$ (`small_lattices/majoranas_L{2,3,4}.txt`, exact costs `56, 180, 384`) with `small_lattices/verify_small_lattices.py`.
- Tightened theorem statements and documentation across `README.md`, `log.md`, `code/theory/THEORY_REPORT.md`, and `code/theory/test_clifford_and_bounds.py` to keep Theorem 3 strictly under its proved all-weight-one ($N_{u,s} = Z_{u,s}$ for all $u, s$) hypothesis, label `400`/`2560`/`17280` as transitive-degree reference sums, scope $L=2,3,4$ exact optimality to spin-separated ternary trees, and label broader Clifford and coupled-spin searches as heuristic.
