# Work Log — Problem 5 (`hubbard-encoding-cost`)

Date: 2026-12-02 (strictly adhering to task source cutoff 2026-11-04; all code written from scratch in zero-dependency Rust and Python standard library).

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
| **Verified #7 (Final)** | `rust_trees` Surgical Localized Subtree Annealing (final) + `rust_clifford` 2q/`Sp(6,F2)` local-optimality certification | **2,108** | **10,094** | **L3** | **35.1196** | **25.8510** |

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
  - Const-generic qubit-major `u64` bitset representation with `q_wmask` overlap skipping, $O(n)$ steepest-descent & Tabu search over all 9 two-qubit Clifford cosets, term-guided $k$-qubit symplectic transvections ($k \le 12$), and $2/4/8$-Majorana reflections $T_{u_S}$.
  - Independently matched `2108` on $L=8$ and pushed $L=16$ to **`10132`** (`-204` below $C^*$).
- **Theoretical Analysis (`code/theory/`)**:
  - Proved exact on-site minimum $4L^2$, anticommutation star/plaquette lower bounds, exact $\Omega(L^3)$ isoperimetric barrier for all $\text{wt}(N_u)=1$ encodings (`>= 2408` / `>= 16596`), exact ternary-tree on-site barrier $\sum \text{wt}(N_u) \ge 2n_1 - D$, exact cross-spin 2-qubit Clifford barrier ($\Delta C \ge 0$, strictly $\ge +2$ generically), and constructive **$O(L^2)$ ancilla-free scaling** verified to $L = 128$ ($32{,}768$ qubits, $C/K = 4.589$).
  - Built **Outside-In Disentangled Derby–Klassen** (`derby_klassen_disentangler.py`), achieving `2160` ($L=8$) and `10526` ($L=16$) with zero SA—and observed spontaneous collapse into ternary trees.

### Phase 3: Negative Results (What Did NOT Beat Single-Spin Ternary Trees)
1. **Non-tree Cliffords on $L = 3, 4, 8, 16$**:
   - Exhaustive Generalized Bravyi–Kitaev $(B, A)$ and full $\text{Sp}(2n_1, \mathbb{F}_2)$ searches on $L=3, 4$ never beat or tied the ternary-tree optima `180` / `384` (best strictly non-tree: `+4` on $L=3$, `+6` on $L=4$).
   - Exhaustive BFS enumeration of all $1{,}120$ cosets of $\text{Sp}(6, \mathbb{F}_2)/(\text{Local}^3 \rtimes S_3)$ confirmed **0 improving connected 3-qubit Cliffords** on `384` ($L=4$), `2108` ($L=8$), `10126`, `10104`, and `10094` ($L=16$).
   - Random-gauge Derby–Klassen disentangling produced genuine non-tree encodings, but at far higher cost (`842–1002` on $L=4$, `24k+` on $L=8$), and local Clifford descent drove them straight back into ternary trees.
2. **Coupled-Spin Encodings**:
   - Full $2L^2$-qubit coupled ternary-tree PT on $L=8$ (using the exact 4-body Steiner weight formula) could not beat `2108`.
   - Full spin-coupled SA (symmetric and $90^\circ$-rotated asymmetric spin trees + 2q/3q cross-spin transvections + $T_{H_u}$) on $L=2, 3, 4$ never beat $2 \times C_{\text{1-spin}}$.
   - Coordinated multi-pair cross-spin CNOTs on heavy $\text{wt}(N_u)=6$ sites of `2108` achieved exact `0` net on-site change (`hub -12`, `num +12`) while inflating hopping by `+137`.
3. **Gluing Four $L=8$ (`2108`) Quadrants into $L=16$**:
   - Exhaustive search over all $8^4 \times 2^4 = 65{,}536$ dihedral and orientation gluings of four copies of `2108` yielded minimum `12444`—chaining four $D=21$ trees incurs excessive cross-border distance compared to a single global $D \approx 26\text{–}29$ Corner-to-Corner Double-Funnel spine.

### Phase 4: Exact 4-Corner Laminar-DP Lower Bounds & Final Surgical Breakthrough
- Derived and machine-audited (`verify_lb_proof.py` + `exact_lb_4corner.rs`) the exact boundary-budget + 4-corner laminar-DP lower bound over all single-spin ternary trees:
  - Proved exact global optimality for $L=2$ (`56`), $L=3$ (`180`), and $L=4$ (`384`).
  - Proved exact floors **`2096`** ($L=8$) and **`9938`** ($L=16$), establishing mathematically that $C_s = 1701 / 8268$ is unattainable by single-spin ternary trees.
- Audited every single internal edge of `2108` (`63/63` edges zero-surplus!) and `10104` (`249/255` edges zero-surplus, pinpointing 6 exact bloated cuts).
- Guided by this cut-profile audit, switched `rust_trees` from global heating to **Surgical Localized Subtree Annealing** (freezing zero-surplus regions while slow-annealing local bottleneck subtrees and spatial windows), breaking through **`10104 -> 10100 -> 10098 -> 10096 -> 10094`**.
- Ran final full-Clifford verification via `rust_clifford` on `10094`: `0` improving moves across all $1{,}177{,}344$ two-qubit Cliffords, all $1{,}120$-coset $\text{Sp}(6, \mathbb{F}_2)$ connected triples, term-guided $k$-qubit transvections ($k \le 12$), and 4-Majorana reflections.
- Final isolated `tests/check.py` run on `submission/` passed in `0.26 s`: `valid=true`, `milestone=L3`, `score=35.1196`, `costs={8: 2108, 16: 10094}`.
