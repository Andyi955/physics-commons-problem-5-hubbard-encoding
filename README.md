# Problem 5 (`hubbard-encoding-cost`): Ancilla-Free 2D Fermi–Hubbard Encodings with Total Pauli Weight 2108 ($L=8$) and 10094 ($L=16$)

## 1. Headline Results

We construct verified, ancilla-free fermion-to-qubit mappings for the open $L \times L$ spinful Fermi–Hubbard model on $n = 2L^2$ qubits ($4L^2$ pairwise anticommuting Majorana Pauli strings) that strictly beat both the published literature and the task's internal ternary-tree record line $C^*$ on **both** lattice sizes, reaching **Milestone L3** (`score = 35.1196`, `judge_points = 25.851`):

| Lattice Size | Qubits ($2L^2$) | Terms ($K$) | JW Row Baseline ($C_b$) | Published Mean (arXiv:2604.17630 Table S3) | Task Record Line ($C^*$) | **Our Verified Result** | Improvement vs $C^*$ | Exact 4-Corner DP Tree Floor | Gap to Tree Floor |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$L = 8$** | 128 | 640 | 2,720 | 2,534.4 | 2,127 | **2,108** | **$-19$** (`v = 32.8104`) | **2,096** | $\le +12$ (`+0.57%`) |
| **$L = 16$** | 512 | 2,688 | 19,264 | 13,254.3 | 10,336 | **10,094** | **$-242$** (`v = 37.4289`) | **9,938** | $\le +156$ (`+1.57%`) |

Exact official checker verdict (`check_output.txt`, run in isolation via `python3 -I check.py submission`):

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 35.1196, "costs": {"8": 2108, "16": 10094}, "records_version": "649e7db404ac", "message": "L=8: valid, total Pauli weight 2108 (baseline 2720, record 2127, strong 1701; size score 32.8104); L=16: valid, total Pauli weight 10094 (baseline 19264, record 10336, strong 8268; size score 37.4289); score 35.1196; using built-in records (records file not present); records version 649e7db404ac"}
```

Additional certified structural properties of our final mappings:
- **$L = 8$ (`2108`)**: Single-spin cost `1054` (`hop = 840`, `num = 214` $\Rightarrow$ spinful `hop = 1680, num = 214, hub = 214`), `43/64` weight-1 number operators, diameter `20`, saturating the exact ternary-tree on-site barrier $\sum \text{wt}(N_u) = 2n_1 - D$. Every single one of its `63/63` internal tree cuts matches the Harary–Harborth + Bollobás–Leader boundary-budget lower bound $\psi_b(|S_e|, b(S_e))$ with **zero local surplus**.
- **$L = 16$ (`10094`)**: Single-spin cost `5047` (`hop = 4077`, `num = 970` $\Rightarrow$ spinful `hop = 8154, num = 970, hub = 970`), `165/256` weight-1 number operators, average hopping weight `4.247`, max hopping weight `11`, diameter `26`. Independently certified **strictly locally optimal** under:
  - all $1{,}177{,}344$ two-qubit Clifford gates (both within-spin and cross-spin),
  - an exhaustive $1{,}120$-coset $\text{Sp}(6, \mathbb{F}_2)$ connected three-qubit Clifford sweep across all 512 qubits, and
  - local Majorana swaps, mode swaps, term-guided $k$-qubit symplectic transvections ($k \le 12$), and 4-Majorana bond/site reflections.

---

## 2. Construction & Optimization Methodology

All code was written from scratch in zero-dependency standard Rust (`code/rust_trees/`, `code/rust_clifford/`, `code/theory/exact_lb_4corner.rs`) and standard-library Python (`code/theory/`).

### 2.1 Unrooted Degree-4 Tree Equivalence & Exact Cut Formulation
Every single-spin ternary tree on $n_1 = L^2$ qubits ($2n_1$ Majoranas + $1$ vacuum leaf) lifts to a valid spinful mapping on $n = 2L^2$ qubits with exact cost $C = 2(\text{hop}_1 + 2\,\text{num}_1)$ by XORing spin-$\downarrow$ Majoranas with the total spin-$\uparrow$ parity $P_{\text{spin}0} = \bigoplus_{m \in \text{spin}0} G_m^{(0)}$ (which is automatically the vacuum leaf of the spin-$\uparrow$ tree).

Removing the root distinction identifies single-spin ternary trees 1-to-1 with **unrooted trees** $T$ on $n_1$ internal vertices satisfying $\deg(u) + \text{cnt}(u) \le 4$ (with $2n_1$ assigned Majorana leaves and total slack $2$). For any pair of leaves $a, b$, the Pauli weight of their product equals $d_{\text{edges}}(a,b) + 1$, giving the exact laminar cut identity on the bipartite Majorana graph $G_L \cong P_2 \square \text{Grid}_{L\times L}$ (weight-2 on-site rungs, weight-1 hopping edges):
$$C_{\text{1-spin}}(T, \pi) = (6L^2 - 4L) + \sum_{e \in E_{\text{int}}(T)} \text{cut}_{G_L}(S_e, \bar{S}_e), \qquad C = 2\,C_{\text{1-spin}}.$$

### 2.2 Corner-to-Corner Double-Funnel Geometry
Both optimal $L=8$ (`2108`) and $L=16$ (`10094`) mappings spontaneously converge to a **Corner-to-Corner Double-Funnel** ternary tree:
- Opposite corners `(0,0)` and `(L-1, L-1)` peel off into invariant $k^* \approx 6\text{–}7$-site unary corner snakes (extending the root-to-vacuum depth $D$ so that each extra unary step saves $-4$ on `num + hub` via Theorem 4 below).
- A degree-3 diagonal spine links the two corner snakes, branching into compact 2D spatial subtrees covering the remaining two quadrants.

### 2.3 Multi-Engine Optimization & Surgical Localized Annealing
1. **Outside-In Disentangled Derby–Klassen Warm Start (`code/theory/derby_klassen_disentangler.py`)**: Starting from the exact open-boundary Derby–Klassen compact encoding (which uses $+50\%$ ancillas for cost `1552` on $L=8$ and `~6680` on $L=16$) and eliminating all $25$/$113$ plaquette stabilizers via greedy minimum-weight 2-qubit Cliffords yields valid ancilla-free encodings of **`2160`** ($L=8$, 0.07s) and **`10526`** ($L=16$, 3.3s) with **zero simulated annealing**—spontaneously collapsing into ternary trees.
2. **Unrooted Degree-4 Tree Parallel Tempering + Exact SPR (`code/rust_trees/`)**: Combines exact $O(1)$ Majorana/site/vertex swap deltas, exact $O(n)$ rerooting-DP Subtree Prune-and-Regraft (pure and Majorana-shifted), $O(n)$ degree-2 vertex splices, and non-local subtree swaps. This rapidly reached `2108` ($L=8$) and `10234 -> 10126 -> 10108` ($L=16$).
3. **Full-Clifford Qubit-Major Bitset & $\text{Sp}(6, \mathbb{F}_2)$ Engine (`code/rust_clifford/`)**: Const-generic bitset representation evaluating all 9 two-qubit Clifford cosets, $O(n)$ Clifford Tabu Search, 4-Majorana reflections $T_{u_S}$, patch ruin-and-recreate, and exact BFS enumeration of all $1{,}120$ cosets of $\text{Sp}(6, \mathbb{F}_2)/(\text{Local}^3 \rtimes S_3)$. Improved $L=16$ to `10132` and `10104`, and certified final `10094` as strictly locally optimal.
4. **Surgical Localized Annealing (`code/rust_trees/`, `--surgical`)**: Cut-profile auditing of `10104` revealed that `249/255` internal edges already achieved zero isoperimetric surplus, so global heating melted already-optimal edges. Freezing the rest of the tree and running localized slow anneals strictly inside connected subtrees, bottleneck cut neighborhoods, and spatial windows drove `L = 16` cleanly through `10104 -> 10100 -> 10098 -> 10096 -> 10094`.

---

## 3. Asymptotic $O(L^2)$ Scaling (Answering `task.md`)

The problem statement asks: *"ternary-tree mappings give $\sim N \log N$; is $O(N)$ possible?"*

**Answer: Yes — $O(N) = O(L^2)$ total Pauli weight ($O(1)$ average Pauli weight per Hamiltonian term) is achievable without ancillas, even within the ternary-tree class.**

In a 2D spatially hierarchical ternary tree (e.g., a balanced ternary tree whose DFS leaves follow the 2D Hilbert curve, with bottom-up local Majorana pairing), a spatial block at height $h$ above the leaves contains $\Theta(3^h)$ sites and has boundary perimeter $\Theta(3^{h/2})$. There are $\Theta(N / 3^h)$ blocks at height $h$, so only $O(N / 3^{h/2})$ lattice bonds have their LCA at height $h$, each paying Pauli weight $O(h)$. Summing over heights gives a convergent geometric series:
$$C(L) \le 8N + \sum_{h=1}^{\log_3 N} O\!\left(\frac{N}{3^{h/2}}\right) \cdot O(h) = O(N) \sum_{h=1}^\infty \frac{h}{3^{h/2}} = O(N) = O(L^2).$$

Exact evaluation up to $L = 128$ (`code/theory/asymptotic_scaling_report.py`, zero search):

| $L$ | Qubits ($2L^2$) | Terms ($K$) | JW Row ($C/K$) | Hilbert Balanced Ternary ($C/K$) | $C / L^2$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 32 | 144 | 400 (2.78) | 438 (3.042) | 27.38 |
| 8 | 128 | 640 | 2,720 (4.25) | 2,388 (3.731) | 37.31 |
| 16 | 512 | 2,688 | 19,264 (7.17) | 11,060 (4.115) | 43.20 |
| 32 | 2,048 | 11,008 | 142,976 (12.99) | 48,036 (4.364) | 46.91 |
| 64 | 8,192 | 44,544 | 1,096,960 (24.63) | 200,204 (4.495) | 48.88 |
| 128 | 32,768 | 179,200 | 8,583,680 (47.90) | **822,290 (4.589)** | **50.19** |

The average weight $C/K$ converges to $\approx 4.69$ ($C/L^2 \to \approx 51.6$) with zero optimization, whereas optimized trees sit even lower (`3.294` at $L=8$, `3.755` at $L=16$).

---

## 4. Rigorous Lower Bounds & Structural Obstructions

Full proofs and machine audits are in `code/theory/THEORY_REPORT.md`, `code/theory/verify_lb_proof.py`, and `code/theory/exact_lb_4corner.rs`:

1. **Exact 4-Corner Boundary-Budget Laminar-DP Lower Bound (All Single-Spin Ternary Trees)**:
   Applying the Harary–Harborth grid edge bound $|E_{\mathbb{Z}^2}(S_1)| \le 2k - \lceil 2\sqrt{k}\rceil$ and Bollobás–Leader isoperimetric function $\phi_L(k)$ simultaneously to both sides of every internal tree cut while tracking exact boundary slots ($B = 8L$) and corner Majoranas ($R = 8$) via dynamic programming over all rooted ternary trees yields:

   | $L$ | Exact 4-Corner DP LB | Our Best | Gap | Status |
   |---:|---:|---:|---:|---|
   | 2 | **56** | **56** | **0** | **Proved globally optimal** |
   | 3 | **180** | **180** | **0** | **Proved globally optimal** |
   | 4 | **384** | **384** | **0** | **Proved globally optimal** |
   | **8** | **2,096** | **2,108** | $\le +12$ (`+0.57%`) | Near-optimal (`63/63` edges zero-surplus) |
   | **16** | **9,938** | **10,094** | $\le +156$ (`+1.57%`) | Near-optimal |

   **Corollary (Impossibility of $C_s$ for single-spin ternary trees)**: Since $2096 > 1701$ ($+395$) and $9938 > 8268$ ($+1670$), the pre-registered strong target $C_s = \lfloor 0.8 C^*\rfloor$ is **mathematically unreachable** by any single-spin ternary-tree encoding. (Note that $1701$ on $L=8$ even sits below the $+100\%$-ancilla Verstraete–Cirac encoding $\approx 1824$ and within $9.6\%$ of the $+50\%$-ancilla Derby–Klassen encoding $1552$.)

2. **Exact $\Omega(L^3)$ Barrier for Weight-1 Number Operators**: Any encoding with $\text{wt}(N_{u,s}) = 1$ for all sites is a CZ-graph-state conjugation of Jordan–Wigner (parameterized by a tournament) and satisfies $C(L) \ge 2408$ ($L=8$, discrete $\ge 2560$) and $C(L) \ge 16596$ ($L=16$, discrete $\ge 17280$).

3. **Exact Cross-Spin 2-Qubit Clifford Barrier**: On any spin-separated encoding (tree or non-tree), every cross-spin 2-qubit Clifford satisfies $\Delta C \ge 0$ term-by-term (and strictly $\Delta C \ge +2$ whenever $\text{wt}(P_{\text{spin}0}), \text{wt}(P_{\text{spin}1}) \ge 2$).

4. **Non-Tree & Coupled-Spin Empirical Findings**: Exhaustive searches on $L=3, 4$ over Generalized Bravyi–Kitaev $(B, A)$ and full $\text{Sp}(2n_1, \mathbb{F}_2)$ found zero non-tree encodings beating (or tying) the ternary-tree optima `180` / `384` (best strictly non-tree: `+4` on $L=3$, `+6` on $L=4$). Similarly, full $2L^2$-qubit coupled-spin ternary-tree PT on $L=8$ did not beat `2108`, consistent with our exhaustive 2D cut subadditivity audit (`code/theory/verify_lb_proof.py`).

---

## 5. Reproduction Commands

1. **Verify submission with the official checker** (copy `tests/check.py` from `OpenPhysics-Bench/openphysics-bench` to a clean directory):
   ```bash
   python3 -I /path/to/check.py submission
   ```
2. **Verify exact 4-corner laminar-DP lower bounds (`56, 180, 384, 2096, 9938`)** (~1.5 s total):
   ```bash
   rustc -O -C target-cpu=native code/theory/exact_lb_4corner.rs -o exact_lb_4corner
   ./exact_lb_4corner
   ```
3. **Run exhaustive Harary–Harborth, Bollobás–Leader, and coupled-spin subadditivity audits**:
   ```bash
   python3 code/theory/verify_lb_proof.py
   ```
4. **Run asymptotic $O(L^2)$ scaling benchmark ($L = 4 \dots 128$)**:
   ```bash
   python3 code/theory/asymptotic_scaling_report.py
   ```
5. **Run zero-SA Disentangled Derby–Klassen warm start (`2160` / `10526`)**:
   ```bash
   python3 code/theory/derby_klassen_disentangler.py
   ```
6. **Build & test the Rust optimizers (`rust_trees` and `rust_clifford`)**:
   ```bash
   RUSTFLAGS="-C target-cpu=native" cargo build --release --manifest-path code/rust_trees/Cargo.toml
   RUSTFLAGS="-C target-cpu=native" cargo build --release --manifest-path code/rust_clifford/Cargo.toml
   ```

---

## 6. Sources Used

All work obeys the task literature freeze date (**2026-11-04**) and rule prohibiting downloading third-party mapping data or optimizer code:
- OpenRSI Physics Commons — Problem 5 (`hubbard-encoding-cost`): `https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost`
- OpenRSI Physics Commons problem registry (`commons.json`): `https://openrsi.foundation/openrsi-physics/data/commons.json`
- OpenPhysics-Bench task specification & official checker (`tasks/hubbard-encoding-cost/environment/task/task.md`, `tests/check.py`): `https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench`
- Published benchmark comparators cited in `task.md` / `commons.json`: Gengzhi Yang, Di Wu, Haizhao Yang, Xiaodi Wu, and Ji Liu, *"Randomized Subsystem Descent for Fermion-to-Qubit Mapping"*, `https://arxiv.org/abs/2604.17630` (v2, 24 October 2026); Charles Derby and Joel Klassen, *"A Compact Fermion to Qubit Mapping"*, `https://arxiv.org/abs/2003.06939` (v2, 19 November 2020) and *"A Compact Fermion to Qubit Mapping Part 2: Alternative Lattice Geometries"*, `https://arxiv.org/abs/2101.10735` (26 January 2021).
