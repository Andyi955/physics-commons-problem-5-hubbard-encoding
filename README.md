# Problem 5 (`hubbard-encoding-cost`): Ancilla-Free 2D Fermi–Hubbard Encodings with Total Pauli Weight 2108 ($L=8$) and 10094 ($L=16$)

## 1. Headline Results

We construct verified, ancilla-free fermion-to-qubit mappings for the open $L \times L$ spinful Fermi–Hubbard model on $n = 2L^2$ qubits ($4L^2$ pairwise anticommuting Majorana Pauli strings) that strictly beat both the published literature and the task's internal ternary-tree record line $C^*$ on **both** lattice sizes, reaching **Milestone L3** (`score = 35.1196`, `judge_points = 25.851`):

| Lattice Size | Qubits ($2L^2$) | Terms ($K$) | JW Row Baseline ($C_b$) | Published Mean (arXiv:2604.17630 Table S3) | Task Record Line ($C^*$) | **Our Verified Result** | Improvement vs $C^*$ | Exact 4-Corner DP Floor (Spin-Sep. Ternary Trees) | Gap to Tree Floor |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **$L = 8$** | 128 | 640 | 2,720 | 2,534.4 | 2,127 | **2,108** | **$-19$** (`v = 32.8104`) | **2,096** | $\le +12$ (`+0.57%`) |
| **$L = 16$** | 512 | 2,688 | 19,264 | 13,254.3 | 10,336 | **10,094** | **$-242$** (`v = 37.4289`) | **9,938** | $\le +156$ (`+1.57%`) |

Exact official checker verdict (`check_output.txt`, run in isolation via `python3 -I check.py submission`):

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 35.1196, "costs": {"8": 2108, "16": 10094}, "records_version": "649e7db404ac", "message": "L=8: valid, total Pauli weight 2108 (baseline 2720, record 2127, strong 1701; size score 32.8104); L=16: valid, total Pauli weight 10094 (baseline 19264, record 10336, strong 8268; size score 37.4289); score 35.1196; using built-in records (records file not present); records version 649e7db404ac"}
```

Additional certified structural properties of our final mappings:
- **$L = 8$ (`2108`)**: Single-spin cost `1054` (`hop = 840`, `num = 214` $\Rightarrow$ spinful `hop = 1680, num = 214, hub = 214`), `43/64` weight-1 number operators per spin, average hopping weight `3.750`, max hopping weight `10`, tree edge-diameter `20` (max single-spin Majorana weight $D = 21$), saturating the exact ternary-tree on-site barrier $\sum \text{wt}(N_u) = 2n_1 - D = 107$. Every single one of its `63/63` internal tree cuts matches the Harary–Harborth + Bollobás–Leader boundary-budget lower bound $\psi_b(|S_e|, b(S_e))$ with **zero local surplus**.
- **$L = 16$ (`10094`)**: Single-spin cost `5047` (`hop = 4077`, `num = 970` $\Rightarrow$ spinful `hop = 8154, num = 970, hub = 970`), `165/256` weight-1 number operators per spin, average hopping weight `4.247`, max hopping weight `11`, tree edge-diameter `26` (max single-spin Majorana weight $D = 27$), saturating $\sum \text{wt}(N_u) = 2n_1 - D = 485$. Exactly `250/255` internal tree cuts achieve zero local surplus (`fixed-tree budget LB = 10074`).
- **Exact Clifford and Majorana neighborhood audits (`code/rust_clifford/`, `--audit-clifford`)**: Neither `2108` ($L=8$) nor `10094` ($L=16$) admits any strictly improving move ($\Delta C < 0$) in any of the neighborhoods checked below, while both admit well-characterized equal-cost ($\Delta C = 0$) tree-preserving Clifford moves (see Section 2.4 for complete exact counts).

---

## 2. Construction, Optimization & Neighborhood Audit

All code was written from scratch in zero-dependency standard Rust (`code/rust_trees/`, `code/rust_clifford/`, `code/theory/exact_lb_4corner.rs`) and standard-library Python (`code/theory/`, `small_lattices/verify_small_lattices.py`).

### 2.1 Unrooted Degree-4 Tree Equivalence & Exact Cut Formulation
Every single-spin ternary tree on $n_1 = L^2$ qubits ($2n_1$ Majoranas + $1$ vacuum leaf) lifts to a valid spinful mapping on $n = 2L^2$ qubits with exact cost $C = 2(\text{hop}_1 + 2\,\text{num}_1)$ by XORing spin-$\downarrow$ Majoranas with the total spin-$\uparrow$ parity $P_{\text{spin}0} = \bigoplus_{m \in \text{spin}0} G_m^{(0)}$ (which is automatically the vacuum leaf of the spin-$\uparrow$ tree).

Removing the root distinction identifies single-spin ternary trees 1-to-1 with **unrooted trees** $T$ on $n_1$ internal vertices satisfying $\deg(u) + \text{cnt}(u) \le 4$ (with $2n_1$ assigned Majorana leaves and total slack $2$). For any pair of leaves $a, b$, the Pauli weight of their product equals $d_{\text{edges}}(a,b) + 1$, giving the exact laminar cut identity on the bipartite Majorana graph $G_L \cong P_2 \square \text{Grid}_{L\times L}$ (weight-2 on-site rungs, weight-1 hopping edges):
$$C_{\text{1-spin}}(T, \pi) = (6L^2 - 4L) + \sum_{e \in E_{\text{int}}(T)} \text{cut}_{G_L}(S_e, \bar{S}_e), \qquad C = 2\,C_{\text{1-spin}}.$$

### 2.2 Corner-to-Corner Double-Funnel Geometry
Both final $L=8$ (`2108`) and $L=16$ (`10094`) mappings spontaneously converge to a **Corner-to-Corner Double-Funnel** ternary tree:
- Opposite corners `(0,0)` and `(L-1, L-1)` peel off into invariant $k^* \approx 6\text{–}7$-site unary corner snakes (extending the root-to-vacuum depth $D$ so that each extra unary step saves $-4$ on `num + hub` via Theorem 4 below).
- A degree-3 diagonal spine links the two corner snakes, branching into compact 2D spatial subtrees covering the remaining two quadrants.

### 2.3 Multi-Engine Optimization & Surgical Localized Annealing
1. **Outside-In Disentangled Derby–Klassen Warm Start (`code/theory/derby_klassen_disentangler.py`)**: Starting from the exact open-boundary Derby–Klassen compact encoding (which uses $+50\%$ ancillas for cost `1552` on $L=8$ and `~6680` on $L=16$) and heuristically eliminating all $25$/$113$ plaquette stabilizers via greedy minimum-weight 2-qubit Cliffords yields valid ancilla-free encodings of **`2160`** ($L=8$, 0.07s) and **`10526`** ($L=16$, 3.3s) with **zero simulated annealing**—spontaneously collapsing into ternary trees.
2. **Unrooted Degree-4 Tree Parallel Tempering + Exact SPR (`code/rust_trees/`)**: Combines exact $O(1)$ Majorana/site/vertex swap deltas, exact $O(n)$ rerooting-DP Subtree Prune-and-Regraft (pure and Majorana-shifted), $O(n)$ degree-2 vertex splices, and non-local subtree swaps. This rapidly reached `2108` ($L=8$) and `10234 -> 10126 -> 10108` ($L=16$).
3. **Full-Clifford Qubit-Major Bitset & $\text{Sp}(6, \mathbb{F}_2)$ Engine (`code/rust_clifford/`)**: Const-generic bitset representation evaluating all 9 two-qubit Clifford cosets, heuristic $O(n)$ Clifford Tabu Search, 4-Majorana reflections $T_{u_S}$, patch ruin-and-recreate, and exact BFS enumeration of all $1{,}120$ cosets of $\text{Sp}(6, \mathbb{F}_2)/(\text{Local}^3 \rtimes S_3)$. Improved $L=16$ to `10132` and `10104`, and provides the exact neighborhood auditor (`--audit-clifford`).
4. **Surgical Localized Annealing (`code/rust_trees/`, `--surgical`)**: Cut-profile auditing of `10104` revealed that `249/255` internal edges already achieved zero isoperimetric surplus, so global heating melted already-optimal edges. Freezing the rest of the tree and running localized slow anneals strictly inside connected subtrees, bottleneck cut neighborhoods, and spatial windows drove `L = 16` cleanly through `10104 -> 10100 -> 10098 -> 10096 -> 10094`.

### 2.4 Exact Neighborhood Audit & Equal-Cost Clifford Moves (`2108` and `10094`)
We run an exact reproducible neighborhood audit (`rust_clifford --audit-clifford`, Section 5) on both `submission/majoranas_L8.txt` (`2108`) and `submission/majoranas_L16.txt` (`10094`) to test for strictly improving moves ($\Delta C < 0$) and enumerate all equal-cost ($\Delta C = 0$) moves across the checked Clifford and Majorana neighborhoods. Let $G_{\text{co}}$ be the **exact Hamiltonian term co-occurrence graph** on the $n = 2L^2$ qubits (two qubits share an edge iff at least one Hamiltonian term acts non-trivially on both); a 3-qubit subset $\{a < b < c\}$ is a **connected triple** iff its induced subgraph in $G_{\text{co}}$ is connected ($\ge 2$ edges). The $1{,}119$ non-trivial right cosets of $\text{Sp}(6, \mathbb{F}_2)/(\text{Local}^3 \rtimes S_3)$ partition into $27$ embedded 1-gate two-qubit cosets and $1{,}092$ genuine three-qubit cosets.

| Neighborhood Checked | $L=8$ (`2108`) Total Checked | $L=8$: $\Delta C < 0$ | $L=8$: $\Delta C = 0$ | $L=8$: $\Delta C > 0$ | $L=16$ (`10094`) Total Checked | $L=16$: $\Delta C < 0$ | $L=16$: $\Delta C = 0$ | $L=16$: $\Delta C > 0$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **All 2-qubit Cliffords** ($\binom{n}{2}\times 9$) | **73,152** | **0** | **48** | 73,104 | **1,177,344** | **0** | **116** | 1,177,228 |
| &nbsp;&nbsp;↳ Within-spin 2-qubit Cliffords | 36,288 | 0 | 48 *(24+24)* | 36,240 | 587,520 | 0 | 116 *(58+58)* | 587,404 |
| &nbsp;&nbsp;↳ Cross-spin 2-qubit Cliffords | 36,864 | 0 | **0** *(min $+6$)* | 36,864 | 589,824 | 0 | **0** *(min $+6$)* | 589,824 |
| **Connected 3-qubit triples $\times$ all 1,119 $\text{Sp}(6,\mathbb{F}_2)$ cosets** | **13,184,058** *(11,782 triples)* | **0** | **768** *(572 in, 196 cross)* | 13,183,290 | **148,294,356** *(132,524 triples)* | **0** | **2,762** *(2,174 in, 588 cross)* | 148,291,594 |
| &nbsp;&nbsp;↳ Genuine 3-qubit cosets only (`1,092` cosets) | 12,865,944 | **0** | **80** *(80 in, 0 cross)* | 12,865,864 | 144,716,208 | **0** | **226** *(226 in, 0 cross)* | 144,715,982 |
| Single-mode Majorana swaps ($\gamma_{u,s}\leftrightarrow\gamma'_{u,s}$) | 128 | 0 | 128 | 0 | 512 | 0 | 512 | 0 |
| All pairwise Majorana swaps $\binom{4L^2}{2}$ | 32,640 | 0 | 270 | 32,370 | 523,776 | 0 | 1,240 | 522,536 |
| All-pairs mode swaps $2\binom{2L^2}{2}$ (untwisted + twisted) | 16,256 | 0 | 52 | 16,204 | 261,632 | 0 | 244 | 261,388 |
| 4-Majorana reflections (on-site / bond / plaquette) | 64 / 224 / 1,568 | 0 / 0 / 0 | 0 / 6 / 0 | 64 / 218 / 1,568 | 256 / 960 / 7,200 | 0 / 0 / 0 | 0 / 28 / 0 | 256 / 932 / 7,200 |
| Term-guided $k$-qubit transvections (full $3\le w\le 12$ / 3q / 4q) | 3,164 / 19,920 / 29,790 | 0 / 0 / 0 | 32 / 24 / 4 | 3,132 / 19,896 / 29,786 | 16,142 / 163,358 / 380,526 | 0 / 0 / 0 | 196 / 130 / 32 | 15,946 / 163,228 / 380,494 |

**Summary of findings and algebraic origin of the equal-cost ($\Delta C = 0$) moves**:
- **Zero strictly improving moves ($\Delta C < 0$)** exist in any of the checked neighborhoods for either $L=8$ (`2108`) or $L=16$ (`10094`). On $L=8$, checking **all $\binom{128}{3} = 341{,}376$ qubit triples** $\times 1{,}119$ cosets (`381,999,744` evaluations) likewise gives `0` improving moves and `6,128` equal-cost moves (`80` genuine 3-qubit + `48 × 126 = 6,048` embedded 2-qubit).
- **Two-qubit equal-cost Cliffords (`48` on $L=8$; `116` on $L=16$)**: **100%** are active within-spin moves (`24+24` and `58+58`; `0` cross-spin, `0` term-identity, `0` non-tree) acting on **adjacent internal edges** of a spin sector's ternary tree. Each performs a local tree-preserving rotation along an internal edge $(u, v)$ that exchanges one internal cut for another of identical cut weight.
- **Three-qubit equal-cost $\text{Sp}(6,\mathbb{F}_2)$ cosets**: Every single equal-cost **genuine 3-qubit** coset (`80/80` on $L=8$; `226/226` on $L=16$) is within-spin (`0` cross-spin), acts on a **connected 3-node path** in a spin sector's ternary tree, and preserves the ternary-tree class (`0` non-tree). Every cross-spin equal-cost entry in the full 1,119-coset count (`196` on $L=8$; `588` on $L=16$) is solely an embedded 1-gate within-spin 2-qubit equal-cost move acting on the two same-spin qubits of a cross-spin triple.
- **Single-mode Majorana swaps ($\gamma_{u,s}\leftrightarrow\gamma'_{u,s}$)**: All `128/128` ($L=8$) and `512/512` ($L=16$) give $\Delta C = 0$ identically because saturating Theorem 4 ($\sum \text{wt}(N_u) = 2n_1 - D$) forces all mode paths in the ternary tree to be pairwise edge-disjoint.

---

## 3. Asymptotic $O(L^2)$ Scaling (Answering `task.md`)

The problem statement asks: *"ternary-tree mappings give $\sim N \log N$; is $O(N)$ possible?"*

**Answer: Yes — $O(N) = O(L^2)$ total Pauli weight ($O(1)$ average Pauli weight per Hamiltonian term) is achievable without ancillas, even within the spin-separated ternary-tree class.**

In a 2D spatially hierarchical ternary tree (e.g., a balanced ternary tree whose DFS leaves follow the 2D Hilbert curve, with bottom-up local Majorana pairing), a spatial block at height $h$ above the leaves contains $\Theta(3^h)$ sites and has boundary perimeter $\Theta(3^{h/2})$. There are $\Theta(N / 3^h)$ blocks at height $h$, so only $O(N / 3^{h/2})$ lattice bonds have their LCA at height $h$, each paying Pauli weight $O(h)$. Summing over heights gives a convergent geometric series:
$$C(L) \le 8N + \sum_{h=1}^{\log_3 N} O\!\left(\frac{N}{3^{h/2}}\right) \cdot O(h) = O(N) \sum_{h=1}^{\infty} \frac{h}{3^{h/2}} = O(N) = O(L^2).$$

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

## 4. Rigorous Lower Bounds, Small-Lattice Witnesses & Heuristic Broader Searches

Full proofs and machine audits are in `code/theory/THEORY_REPORT.md`, `code/theory/verify_lb_proof.py`, `code/theory/exact_lb_4corner.rs`, and `small_lattices/`:

1. **Exact 4-Corner Boundary-Budget Laminar-DP Lower Bound (Spin-Separated Ternary-Tree Class)**:
   Applying the Harary–Harborth grid edge bound $|E_{\mathbb{Z}^2}(S_1)| \le 2k - \lceil 2\sqrt{k}\rceil$ and Bollobás–Leader isoperimetric function $\phi_L(k)$ simultaneously to both sides of every internal tree cut while tracking exact boundary slots ($B = 8L$) and corner Majoranas ($R = 8$) via dynamic programming over all rooted ternary trees yields exact lower bounds over the **entire spin-separated ternary-tree class**:

   | $L$ | Exact 4-Corner DP LB (Spin-Sep. Ternary Trees) | Attaining Mapping | Gap | Status (Within Spin-Separated Ternary Trees) |
   |---:|---:|---:|---:|---|
   | 2 | **56** | **56** (`small_lattices/majoranas_L2.txt`) | **0** | **Proved optimal in spin-separated ternary-tree class** |
   | 3 | **180** | **180** (`small_lattices/majoranas_L3.txt`) | **0** | **Proved optimal in spin-separated ternary-tree class** |
   | 4 | **384** | **384** (`small_lattices/majoranas_L4.txt`) | **0** | **Proved optimal in spin-separated ternary-tree class** |
   | **8** | **2,096** | **2,108** (`submission/majoranas_L8.txt`) | $\le +12$ (`+0.57%`) | Near-optimal (`63/63` edges zero-surplus) |
   | **16** | **9,938** | **10,094** (`submission/majoranas_L16.txt`) | $\le +156$ (`+1.57%`) | Near-optimal (`250/255` edges zero-surplus) |

   Explicit attaining spin-separated ternary-tree Majorana mapping files for $L = 2, 3, 4$ (`56`, `180`, `384`) are provided in `small_lattices/majoranas_L{2,3,4}.txt` in the exact Problem 5 ASCII format and verified by the self-contained stdlib verifier `small_lattices/verify_small_lattices.py`.

   **Corollary (Impossibility of $C_s$ within spin-separated ternary trees)**: Since $2096 > 1701$ ($+395$) and $9938 > 8268$ ($+1670$), the pre-registered strong target $C_s = \lfloor 0.8 C^*\rfloor$ is **mathematically unreachable** by any spin-separated ternary-tree encoding. (Note that $1701$ on $L=8$ even sits below the $+100\%$-ancilla Verstraete–Cirac encoding $\approx 1824$ and within $9.6\%$ of the $+50\%$-ancilla Derby–Klassen encoding $1552$.)

2. **Exact $\Omega(L^3)$ Barrier Under the All-Weight-One Hypothesis ($\text{wt}(N_{u,s}) = 1$ for all $u, s$)**:
   Any valid encoding satisfying $\text{wt}(N_{u,s}) = 1$ for **every** site $u$ and spin $s$ is a CZ-graph-state conjugation of Jordan–Wigner (parameterized by a tournament) and satisfies the proved concave-minorant lower bounds **$C(L) \ge 372$** ($L=4$), **$C(L) \ge 2408$** ($L=8$), and **$C(L) \ge 16596$** ($L=16$), with $\Omega(L^3)$ asymptotic scaling. For comparison, evaluating the discrete Bollobás–Leader function $\phi_L(k)$ on the transitive-tournament degree sequence $(0, 1, \dots, L^2 - 1)$ gives the **transitive-degree reference sums** `400` ($L=4$), `2560` ($L=8$), and `17280` ($L=16$); these reference sums are not claimed as separate proved lower bounds for general tournaments.

3. **Exact Cross-Spin 2-Qubit Clifford Barrier (Theorem 6)**:
   For any spin-separated encoding (tree or non-tree), every single cross-spin 2-qubit Clifford — and more generally any disjoint product of cross-spin 2-qubit Cliffords acting on a spin-separated encoding — satisfies $\Delta C \ge 0$ term-by-term (and strictly $\Delta C \ge +2$ for every single cross-spin 2-qubit Clifford whenever $\text{wt}(P_{\text{spin}0}), \text{wt}(P_{\text{spin}1}) \ge 2$; on our final $L=8$ and $L=16$ mappings, every cross-spin 2-qubit Clifford satisfies $\Delta C \ge +6$).

4. **Heuristic Broader Non-Tree Clifford & Coupled-Spin Searches**:
   Outside the spin-separated ternary-tree class, all broader searches are **heuristic** (rather than exhaustive global proofs):
   - Heuristic searches on $L=3, 4$ over Generalized Bravyi–Kitaev $(B, A)$ and full $\text{Sp}(2n_1, \mathbb{F}_2)$ (simulated annealing, iterated local search, and Tabu search), together with heuristic Derby–Klassen stabilizer disentangling and non-tree Clifford PT on $L=8, 16$, did not find any non-tree encoding beating or tying the spin-separated ternary-tree optima `180` ($L=3$), `384` ($L=4$), or our final `2108` / `10094` (best strictly non-tree encodings found on $L=3, 4$ were `+4` and `+6` above `180` / `384`).
   - Heuristic coupled-spin searches — including full $2L^2$-qubit coupled-spin ternary-tree parallel tempering on $L=8$ and spin-coupled Clifford SA/ILS on $L=2, 3, 4$ — likewise did not beat the spin-separated ternary-tree results (`56, 180, 384, 2108`), consistent with the cut-subadditivity numerical check in `code/theory/verify_lb_proof.py`. Whether a deep multi-qubit non-tree or coupled-spin Clifford encoding outside our heuristic search basins can beat `56, 180, 384, 2096, 9938` remains open.

---

## 5. Reproduction Commands

1. **Verify submission with the official checker** (copy `tests/check.py` from `OpenPhysics-Bench/openphysics-bench` to a clean directory):
   ```bash
   python3 -I /path/to/check.py submission
   ```
2. **Verify attaining small-lattice spin-separated ternary-tree witnesses (`L = 2, 3, 4`: `56, 180, 384`)**:
   ```bash
   python3 -I small_lattices/verify_small_lattices.py
   ```
3. **Run exact Clifford & Majorana neighborhood audits on `L = 8` (`2108`) and `L = 16` (`10094`)** (~5 s total after release build):
   ```bash
   RUSTFLAGS="-C target-cpu=native" cargo build --release --manifest-path code/rust_clifford/Cargo.toml
   ./code/rust_clifford/target/release/rust_clifford --L 8 --audit-clifford --init submission/majoranas_L8.txt
   ./code/rust_clifford/target/release/rust_clifford --L 16 --audit-clifford --init submission/majoranas_L16.txt
   ```
4. **Verify exact 4-corner laminar-DP lower bounds (`56, 180, 384, 2096, 9938`)** (~1.5 s total):
   ```bash
   rustc -O -C target-cpu=native code/theory/exact_lb_4corner.rs -o exact_lb_4corner
   ./exact_lb_4corner
   ```
5. **Run Harary–Harborth, Bollobás–Leader, and coupled-spin subadditivity audits**:
   ```bash
   python3 code/theory/verify_lb_proof.py
   ```
6. **Run asymptotic $O(L^2)$ scaling benchmark ($L = 4 \dots 128$)**:
   ```bash
   python3 code/theory/asymptotic_scaling_report.py
   ```
7. **Run zero-SA Disentangled Derby–Klassen warm start (`2160` / `10526`)**:
   ```bash
   python3 code/theory/derby_klassen_disentangler.py
   ```
8. **Build & test the Rust optimizers (`rust_trees` and `rust_clifford`)**:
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
