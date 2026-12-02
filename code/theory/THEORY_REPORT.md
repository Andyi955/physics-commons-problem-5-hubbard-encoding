# Theoretical Analysis, Lower Bounds, and Structured 2D Constructions for Problem 5 (`hubbard-encoding-cost`)

## 1. Problem Setup & Term Counts
For the open $L \times L$ square lattice ($N = L^2$ sites, $E = 2L(L-1)$ bonds, $n = 2N$ fermionic modes/qubits, $M = 2n = 4L^2$ Majoranas):
- **Hopping terms**: $4E = 8L(L-1)$ 2-body monomials ($\gamma_{u,s}\gamma'_{v,s}$, $\gamma'_{u,s}\gamma_{v,s}$ per bond $\langle u,v\rangle$ and spin $s \in \{0,1\}$).
  - $L=8$: $448$ terms; $L=16$: $1920$ terms.
- **On-site terms**: $3N = 3L^2$ monomials ($N_{u,0}=\gamma_{u,0}\gamma'_{u,0}$, $N_{u,1}=\gamma_{u,1}\gamma'_{u,1}$, and $H_u = N_{u,0} N_{u,1}$ per site $u$).
  - $L=8$: $192$ terms; $L=16$: $768$ terms.
- **Total terms**: $K(L) = 11 L^2 - 8 L$ ($640$ for $L=8$; $2688$ for $L=16$).

---

## 2. Rigorous Mathematical Theorems & Lower Bounds

### Theorem 1 (Exact On-Site Lower Bound)
For **any** valid mapping (spin-separated or spin-coupled, tree or non-tree) and every site $u$:
$$\text{wt}(N_{u,0}) + \text{wt}(N_{u,1}) + \text{wt}(N_{u,0} N_{u,1}) \ge 2 \max\big(2,\; |\text{supp}(N_{u,0}) \cup \text{supp}(N_{u,1})|\big) \ge 4.$$
*Proof.* On any qubit $q$, the pair $(N_{u,0}|_q, N_{u,1}|_q)$ contributes $0$ if $(I,I)$; $2$ if $(P,I)$, $(I,P)$, or $(P,P)$ ($P\neq I$); and $3$ if $(P,Q)$ ($P\neq Q$ both $\neq I$). Since $N_{u,0}$ and $N_{u,1}$ are distinct, non-identity, and commuting, if $|\text{supp}(N_{u,0})\cup\text{supp}(N_{u,1})|=1$ they would have to agree on that single qubit (contradicting distinctness). Thus at least $2$ qubits lie in the union of their supports, each contributing $\ge 2$, giving sum $\ge 4$. Equality holds iff the triple is $\{Z_a, Z_b, Z_a Z_b\}$ in *some* permutation up to 1-qubit Cliffords (hence the sum $=4$ is invariant under within-site CNOTs).

Summing over all $L^2$ sites yields the exact on-site bound:
$$C_{\text{on-site}}(L) \ge 4 L^2 \quad (256 \text{ for } L=8,\; 1024 \text{ for } L=16).$$

---

### Theorem 2 (Local Anticommutation Star & Plaquette-Loop Lower Bounds — All Encodings, Even With Ancillas)
1. **Anticommuting Kraft Bound (JKMN 2020)**: Any $k$ pairwise anticommuting non-identity Pauli strings satisfy $\sum_{i=1}^k 3^{-w_i} \le 1$, so their minimum total weight is $f(k) = x(m-1) + (k-x)m$ where $3^{m-1} < k \le 3^m$ and $x = \lfloor(3^m - k)/2\rfloor$:
   $$f(1..9) = (1, 2, 3, 6, 8, 11, 13, 16, 18).$$
2. **Exact Vertex-Star Bound**: At any site $u$ of degree $d_u \in \{2,3,4\}$ and fixed spin $s$, the incident hopping operators $\{A_1,\dots,A_{d_u}\}$ ($\gamma_u \gamma'_{v_i}$) and $\{B_1,\dots,B_{d_u}\}$ ($\gamma'_u \gamma_{v_i}$) satisfy $\{A_i, A_j\} = 0$, $\{B_i, B_j\} = 0$, $[A_i, B_j] = 0$, and $\{N_u, A_i\} = \{N_u, B_j\} = 0$.
   - When $\text{wt}(N_{u,s}) = 1$ (say $N_{u,s}=Z_1$), all $2 d_u$ operators act as $X_1$ or $Y_1$ on qubit 1. Splitting into $P = A(X_1) \cup B(Y_1)$ (size $p$) and $Q = A(Y_1) \cup B(X_1)$ (size $q$, $p+q=2d_u$), the restrictions to qubits $>1$ pairwise anticommute within $P$ and within $Q$, giving:
     $$g(d, 1) = 2d + \min_{p+q=2d}\big(f'(p) + f'(q)\big), \quad f'(1)=0,\; f'(k)=f(k)\;(k\ge 2).$$
     Exact values: **$g(2,1) = 7$**, **$g(3,1) = 12$**, **$g(4,1) = 19$** (avg hopping weight $\ge 2.375$ at every interior $\text{wt}(N_u)=1$ site!).
   - For general $\text{wt}(N_{u,s}) = w \ge 2$: $\sum \text{wt}(A_i) + \sum \text{wt}(B_j) \ge \max(2 f(d), 2 f(d+1) - 2w)$.
   - Summing over all sites counts each hopping term twice, giving a universal lower bound (valid even with unlimited ancillas!):
     - **All-$\text{wt}(N)=1$ Star LB**: $L=4: 264$; $L=8: \mathbf{1256}$; $L=16: \mathbf{5448}$.
     - **Completely unconstrained Star LB**: $L=4: 192$; $L=8: \mathbf{896}$; $L=16: \mathbf{3840}$.
3. **Exact Plaquette-Loop Bound**: Around every $2\times 2$ plaquette $P=(0,1,2,3)$ and spin $s$, both identity loops $L_1 = (\gamma_0\gamma'_1)(\gamma'_1\gamma_2)(\gamma_2\gamma'_3)(\gamma'_3\gamma_0) = I$ and $L_2 = (\gamma'_0\gamma_1)(\gamma_1\gamma'_2)(\gamma'_2\gamma_3)(\gamma_3\gamma'_0) = I$ consist of 4 distinct Paulis multiplying to $I$ with cyclic anticommutation and opposite commutation. Case analysis of single-qubit column signatures proves $\sum_{t\in L_j} \text{wt}(t) \ge \mathbf{6}$ (achieved by weights $1,1,2,2$).

---

### Theorem 3 (Exact $\Omega(L^3)$ Isoperimetric Barrier for All $N_{u,s} = Z_{u,s}$ Encodings)
Every valid mapping with $N_{u,s} = Z_{u,s}$ for all sites $u$ (achieving the exact on-site minimum $4L^2$) is, up to 1-qubit Cliffords and $\gamma \leftrightarrow \gamma'$ swaps, uniquely parameterized by a **tournament** $A \in \mathbb{F}_2^{n\times n}$ ($A_{u,u}=0$, $A_{u,v}+A_{v,u}=1$ for $u\neq v$), i.e., a CZ-graph-state conjugation of Jordan-Wigner:
$$\gamma_u = X_u \prod_{v\neq u} Z_v^{A_{u,v}}, \qquad \gamma'_u = Y_u \prod_{v\neq u} Z_v^{A_{u,v}}, \qquad \text{wt}(\gamma_u \gamma'_v) = 1 + d_H(A_u, A_v).$$
Summing over grid edges $E$ flips the double sum into the sum of 2D grid edge-boundaries $|\partial S_w|$ of the in-neighborhoods $S_w = \{u : A_{u,w} = 1\}$:
$$\sum_{\langle u,v\rangle \in E} d_H(A_u, A_v) = \sum_{w=1}^{L^2} |\partial S_w|.$$
By Landau's theorem, the degree sequence $(|S_w|)$ of any tournament is majorized by the transitive tournament $(0, 1, \dots, L^2 - 1)$. Since the continuous Bollobás-Leader grid isoperimetric minorant $g(k) = \min(2\sqrt{\min(k, L^2-k)}, L)$ is strictly concave and satisfies $g(k) \le \phi(k) = \min_{|S|=k} |\partial S|$ for all $k$, Karamata's inequality proves:
$$C(L) \ge 4L^2 + 4\left(2L(L-1) + \sum_{k=0}^{L^2-1} g(k)\right) = \Omega(L^3).$$
Exact numerical bounds (and spin-coupling adds only non-negative cross-sector boundaries):
- $L=4$: Rigorous Concave LB = $372$, Discrete $\sum \phi(k)$ = $400$ (JW row-major = $400$).
- $L=8$: Rigorous Concave LB = **$2408$**, Discrete = **$2560$** (Mitchison-Durbin JW = $2592$, JW row = $2720$).
- $L=16$: Rigorous Concave LB = **$16596$**, Discrete = **$17280$** (Mitchison-Durbin JW = $18048$, JW row = $19264$).

**Consequence**: Any encoding beating $2408$ ($L=8$) or $16596$ ($L=16$) — and any $o(L^3)$ scaling — *must* sacrifice weight-1 number operators on a positive fraction of sites.

---

### Theorem 4 (Exact Ternary-Tree On-Site Barrier)
For **any** ternary tree $T$ on $n_1$ qubits ($n_1$ internal nodes, $n_1 - 1$ internal edges, $2n_1 + 1$ leaves) with maximum single-Majorana weight $D = d_{\max} + 1$, and **any** assignment of the $n_1$ fermionic modes to pairs of the $2n_1$ non-vacuum leaves:
$$\sum_{u=1}^{n_1} \text{wt}(N_u) \ge 2 n_1 - D.$$
*Proof.* Fix the 1 unused vacuum leaf $v^*$ attached to internal node $p(v^*)$ at depth $d^* \le d_{\max}$. Every internal edge $e = (p, c)$ separates a subtree $T_c$ of $k_c$ internal nodes having $2k_c + 1$ leaves (always odd!). If $v^* \notin T_c$, then $T_c$ holds an odd number of assigned Majoranas, so at least one mode's pair $(\gamma_u, \gamma'_u)$ must cross $e$. Since $\text{wt}(\gamma_u \gamma'_u) = 1 + \text{dist}_T(p(\gamma_u), p(\gamma'_u))$, summing over all $n_1$ modes counts at least 1 crossing on every one of the $(n_1 - 1 - d^*)$ internal edges outside the root-to-$p(v^*)$ path, yielding $\sum \text{wt}(N_u) \ge n_1 + (n_1 - 1 - d^*) \ge 2n_1 - D$. Equality is achieved by bottom-up local leaf pairing with $v^*$ at a deepest node.

**Empirical verification on our swarm's best mappings**:
- $L=4$ optimal (`384`, `is_tree=True`): $D=10 \implies 2(16)-10 = \mathbf{22} = \text{num}_0$ (exact equality!).
- $L=8$ current best (`2108`, `is_tree=True`): $D=21 \implies 2(64)-21 = \mathbf{107} = \text{num}_0$ (exact equality!).
- $L=16$ current best (`10132`, `is_tree=True`): $D=26 \implies 2(256)-26 = \mathbf{486} = \text{num}_0$ (exact equality!).
- $L=16$ pure tree (`10148`, `is_tree=True`): $D=29 \implies 2(256)-29 = \mathbf{483} = \text{num}_0$ (exact equality!).

**Structural implication**: Every extra unary node on the root-to-deepest-leaf spine increases $D$ by $+1$ and lowers spinful `num + hub` by $-4$. That explains why optimal 2D ternary trees spontaneously grow a **deep perimeter/corner unary spine** attached to compact interior 2D branching subtrees!

---

### Theorem 5 (Constructive $O(N) = O(L^2)$ Ancilla-Free Scaling on 2D Lattices!)
This resolves the open scaling question in `task.md` (*"ternary-tree mappings give ~N log N; is O(N) possible?"*): **YES — $O(N)$ total Pauli weight ($O(1)$ average weight per Hamiltonian term) IS achievable WITHOUT ancillas, even inside the ternary-tree class!**

*Constructive Proof.* Take $L = 2^m$ ($N = L^2$) and build a spin-separated 2D spatially hierarchical ternary tree $T$ on $n_1 = L^2$ qubits (e.g., recursive alternating H/V bisection down to $2\times 1$ dominoes, or a balanced ternary tree whose DFS leaves are ordered along the 2D Hilbert space-filling curve).
1. **On-site weight**: By bottom-up local pairing (Theorem 4), $\sum_{u=1}^N \text{wt}(N_u) \le 2N$, so spinful `num + hub` $\le 8N = O(L^2)$.
2. **Hopping weight**: In any ternary tree, $\text{wt}(\gamma_u \gamma'_v) = \text{depth}(p(\gamma_u)) + \text{depth}(p(\gamma'_v)) - 2\text{depth}(\text{LCA}) + 1 \le 2 h(\text{LCA}) + 1$, where $h$ is the height above the leaves. Under a 2D spatial hierarchy with branching factor $b \in \{2, 3\}$, a block at height $h$ has area $\Theta(b^h)$ and boundary perimeter $\Theta(b^{h/2})$. There are $\Theta(N / b^h)$ blocks at height $h$, so the number of 2D lattice bonds whose LCA lies at height $h$ is $O(N / b^{h/2})$. Summing over all heights:
   $$C_{\text{hop}}(L) = \sum_{h=1}^{\log_b N} O\!\left(\frac{N}{b^{h/2}}\right) \cdot O(h) = O(N) \sum_{h=1}^{\infty} \frac{h}{b^{h/2}} = \mathbf{O(N) = O(L^2)}!$$
   (For $b=3$, $\sum_{h\ge 1} h / 3^{h/2} = \sqrt{3}/(\sqrt{3}-1)^2 \approx 3.23$.)

**Exact Asymptotic Verification up to $L = 128$ ($n = 32{,}768$ qubits, $K = 179{,}200$ terms)**:

| $L$ | $n = 2L^2$ | $K$ | JW row ($C/K$) | BK Hilbert ($C/K$) | Hilbert Bal. Ternary ($C/K$) | $C/L^2$ | Derby-Klassen 50% anc ($C/K$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 32 | 144 | 400 (2.78) | 448 (3.111) | 438 (3.042) | 27.38 | 352 (2.444) |
| 8 | 128 | 640 | 2,720 (4.25) | 2,392 (3.737) | 2,388 (3.731) | 37.31 | 1,600 (2.500) |
| 16 | 512 | 2,688 | 19,264 (7.17) | 11,240 (4.182) | 11,060 (4.115) | 43.20 | 6,784 (2.524) |
| 32 | 2,048 | 11,008 | 142,976 (12.99) | 49,288 (4.477) | 48,036 (4.364) | 46.91 | 27,904 (2.535) |
| 64 | 8,192 | 44,544 | 1,096,960 (24.63) | 207,816 (4.665) | 200,204 (4.495) | 48.88 | 113,152 (2.540) |
| 128 | 32,768 | 179,200 | 8,583,680 (47.90) | 856,648 (4.780) | **822,290 (4.589)** | **50.19** | 455,680 (2.543) |

Notice the increments in $C/K$ for Hilbert Balanced Ternary as $L$ doubles: $+0.689 \to +0.384 \to +0.249 \to +0.131 \to +0.094$, decaying geometrically by $\approx 1/\sqrt{2}$ per doubling and converging to $C/K \to \approx 4.69$ ($C/L^2 \to \approx 51.6$). Optimized 2D trees (`2108` at $L=8$, `10126` at $L=16$) sit even lower ($C/K = 3.294 \to 3.767$).

---

### Theorem 6 (Exact Cross-Spin 2-Qubit Clifford Barrier)
Can cross-spin Clifford entanglement strictly beat the best spin-separated encoding?
**Theorem.** For **any** spin-separated encoding on disjoint qubit blocks $Q_0, Q_1$ (tree or non-tree!), **every** cross-spin 2-qubit Clifford transvection $T_{P_a Q_b}$ ($a \in Q_0, b \in Q_1$) satisfies $\Delta C \ge 0$ *term-by-term*:
- Every spin-0 and spin-1 hopping term satisfies $\Delta \text{wt} \in \{0, +1\}$.
- Every site's on-site triple $\{N_{u,0}, N_{u,1}, H_u\}$ satisfies $\Delta(\text{wt}(N_{u,0}) + \text{wt}(N_{u,1}) + \text{wt}(H_u)) \ge 0$ (because $H_u$ can lose weight on $a$ only if $H_u|_a = P_a$ and $\langle H_u|_b, Q_b \rangle = 1$, which implies $\langle N_{u,1}|_b, Q_b \rangle = 1 \implies \Delta\text{wt}(N_{u,1}) = +1$, cancelling the $-1$!).
- Whenever total spin parities satisfy $\text{wt}(P_{\text{spin}0}), \text{wt}(P_{\text{spin}1}) \ge 2$, at least one hopping term in each sector anticommutes with $P_a$ or $Q_b$, so **strictly $\Delta C \ge +2$** for every single cross-spin 2-qubit Clifford!

*Empirical confirmation*: Exhaustive scans over all $36{,}864$ ($L=8$) and $589{,}824$ ($L=16$) cross-spin 2-qubit Cliffords on `2108` and `10132` found **zero** negative or even zero-delta moves. Furthermore, full spin-coupled Clifford SA on $L=2, 3, 4$ and full $2L^2$-qubit spin-coupled ternary-tree PT on $L=8$ never beat the best spin-separated encoding (putting both spins in one $2L^2$-qubit tree raises hopping LCA height by $\sim \log_3 2 \approx 0.63$ across $4E$ hopping terms, far exceeding the maximum possible on-site savings on the $\sim 1/3$ non-weight-1 sites).

---

### Theorem 7 (Exact Move Algebra & How to Escape Ternary Trees)
1. **Orbit completeness**: The valid space $\mathcal{M}_n$ is a single faithful orbit of $\text{Sp}(2n, \mathbb{F}_2)$ (since the all-ones-off-diagonal Gram matrix $K = J - I_{2n}$ satisfies $K^2 = I_{2n}$ over $\mathbb{F}_2$ for even $2n$).
2. **Spin-lift identity**: Any valid single-spin mapping $(G_m^{(0)})$ on $n_1$ qubits lifts to a valid spinful mapping on $2n_1$ qubits with exact cost $2\,\text{hop}_1 + 4\,\text{num}_1$ via $G_{u,0,k} = G_{u,k}^{(0)} \otimes I$ and $G_{u,1,k} = P_{\text{spin}0} \otimes G_{u,k}^{(0)}$, where $P_{\text{spin}0} = \bigoplus_m G_m^{(0)}$ (which is automatically the unique unused vacuum leaf of a spin-0 ternary tree!).
3. **Symplectic transvections $T_u(v) = v \oplus \langle v, u \rangle u$** generate all of $\text{Sp}(2n, \mathbb{F}_2)$:
   - **Qubit-local**: $u = P_a Q_b$ gives all 9 two-qubit CNOT-equivalence classes on $(a,b)$ (modifies only 2 columns of qubit-major bitsets); $u = P_a Q_b R_c$ gives 27 three-qubit entangling gates on $(a,b,c)$ (modifies only 3 columns!).
   - **Majorana-local**: For ANY even-sized subset $S \subset \{0,\dots,2n-1\}$ ($|S|=2k$) and $u_S = \bigoplus_{i\in S} G_i$, $T_{u_S}$ acts ONLY on $S$: $G_i \mapsto G_i \oplus u_S$ for $i\in S$ and fixes all $G_j$ ($j \notin S$).
     - $|S|=2$: Majorana pair swap.
     - $|S|=4$: 4-Majorana reflection — touches only Hamiltonian terms containing 1 or 3 Majoranas of $S$, yet corresponds to a high-weight multi-qubit Clifford gate!

---

## 3. How Tight is $C_s$ ($1701$ for $L=8$, $8268$ for $L=16$)?
Comparing our ancilla-free targets against the **best known WITH-ANCILLA 2D local encodings**:

| Benchmark / Bound | Ancillas | $L=8$ Total ($C/K$) | $L=16$ Total ($C/K$) |
|---|---:|---:|---:|
| Exact On-Site Minimum ($4L^2$) | — | 256 | 1,024 |
| Universal Star Lower Bound (all encodings) | any | 896 (1.40) | 3,840 (1.43) |
| All-$\text{wt}(N)=1$ Star Lower Bound | any | 1,256 (1.96) | 5,448 (2.03) |
| **Derby-Klassen Compact Encoding (exact open)** | **+50% ($25$ / $113$ per spin)** | **1,552 (2.425)** | **~6,680 (2.485)** |
| **Strong Target $C_s = \lfloor 0.8 C^*\rfloor$** | **0 (ancilla-free!)** | **1,701 (2.658)** | **8,268 (3.076)** |
| Verstraete-Cirac (approx., bulk wt 3.5) | +100% ($64$ / $256$ per spin) | ~1,824 (2.850) | ~7,744 (2.881) |
| **Current Swarm Best (`rust-trees`/`rust-clifford`)** | **0 (ancilla-free)** | **2,108 (3.294)** | **10,126 (3.767)** |
| Task Record $C^*$ (builder ternary-tree SA) | 0 (ancilla-free) | 2,127 (3.323) | 10,336 (3.845) |
| **Theory: Outside-In Disentangled Derby-Klassen** | **0 (ancilla-free, ZERO SA!)** | **2,160 (3.375)** | **10,526 (3.916)** |
| **Theory: Deep-Spine Spatial Tree + leaf 2-opt** | **0 (ancilla-free, fixed tree)** | **2,276 (3.556)** | **10,932 (4.067)** |
| Theory: Zero-Search Hilbert Balanced Ternary | 0 (ancilla-free, 0 search) | 2,388 (3.731) | 11,052 (4.112) |
| Theorem 3 Exact LB for all $N_u = Z_u$ (JW/CZ-JW) | 0 | $\ge 2,408$ ($\ge 2,560$ disc.) | $\ge 16,596$ ($\ge 17,280$ disc.) |
| Published mean (arXiv:2604.17630 Table S3) | 0 | 2,534.4 (3.960) | 13,254.3 (4.931) |
| JW Row-Major Baseline $C_b$ | 0 | 2,720 (4.250) | 19,264 (7.167) |

**Key scientific conclusion on $C_s$**:
On $L=8$, $C_s = 1701$ (pre-registered heuristically as $\lfloor 0.8 C^*\rfloor$) lies **below** Verstraete-Cirac (which uses 128 extra ancilla qubits!) and within $9.6\%$ of the exact open-boundary Derby-Klassen compact encoding (`1552`, which uses 50 extra ancilla qubits!). Even our non-tree **Outside-In Disentangled Derby-Klassen** — which starts from exact `1552` ($L=8$) / `~6680` ($L=16$) and eliminates the $25$ / $113$ plaquette stabilizers via minimum-weight local 2-qubit Cliffords — pays a topological disentangling overhead of $+608$ ($L=8$) / $+3846$ ($L=16$) and **spontaneously collapses into a ternary tree (`is_tree = True`)**! Similarly, 2D non-tree linear parity matrices $B_{\text{Fenwick2D}}$ (`3976`) and $B_{\text{Quadtree}}$ (`2488`–`3940`) perform strictly worse than spatial ternary trees whenever `is_tree = False`.

---

## 4. Structured Candidates & Reproducible Code (`theory/`)
All code is written from scratch in pure Python 3.12 (`std` library only):
- `explore_constructions.py` — JW variants, BK/Fenwick orderings, 2D binary & 3-way spatial trees, Hilbert balanced trees.
- `structured_trees_v2.py` — Exact Theorem-4 bottom-up minimum-weight leaf pairing verification.
- `structured_spine_trees.py` — 2D Deep-Spine & Caterpillar-Comb spatial trees + fast leaf 2-opt (`deepspine_L8.txt` = `2276`, `deepspine_L16.txt` = `10932`).
- `derby_klassen_disentangler.py` — Exact open-boundary Derby-Klassen (2021) compact encoding + outside-in / lightest / inside-out greedy stabilizer disentangler (`majoranas_L8.txt` = **`2160`**, `majoranas_L16.txt` = **`10526`**, verified `valid=true, L1, score=28.622` by official `check.py`!).
- `test_clifford_and_bounds.py`, `test_L4_sa_nontree.py`, `check_nontree_and_crossspin.py`, `probe_nontree_and_crossspin_L8.py`, `compute_exact_bounds_and_2step.py` — Exact lower bounds, $L=2,3,4$ full-Clifford SA, and $L=8, 16$ 2q/3q/4-Maj probes.
- `asymptotic_scaling_report.py` — Exact $O(L^2)$ scaling benchmark up to $L=128$ ($32{,}768$ qubits).

---

## 5. Wave 2 Follow-Up Verdict: Tree vs. Non-Tree Separation, DK Collapse Mechanism & Cross-Spin Gadgets

### 5.1 Exact Tree vs. Non-Tree Separation ($L = 3, 4$)
Executed across three independent search spaces in `wave2_tree_vs_nontree.py` and `wave2_exact_nontree_floor.py`:
1. **Generalized Bravyi-Kitaev $(B, A)$** (SA over arbitrary $B \in GL(n_1,\mathbb{F}_2)$ via elementary row operations + arbitrary tournament $A$ via arc flips & relabeling):
   - $L = 3$ ($9$ qubits): optimum **`90`** (`2x = 180`, `tree = True`); best strictly non-tree found = **`95`** (`+5`).
   - $L = 4$ ($16$ qubits): optimum **`192`** (`2x = 384`, `hop1=148, num1=22, D=10`, `tree = True`); best strictly non-tree found = **`206`** (`+14`).
2. **Full $\text{Sp}(2n_1, \mathbb{F}_2)$** (random-Clifford starts + 2q + 3q transvections + Majorana swaps + 4-Majorana transvections):
   - $L = 3$: optimum **`90`** (`tree = True`); best strictly non-tree neighbor (exhaustive 2q & 3q scan) = **`94`** (`+4`, `hop1=76, num1=9, D=9`).
   - $L = 4$: optimum **`192`** (`tree = True`); best strictly non-tree 2q/3q neighbor = **`198`** (`+6`, `hop1=154, num1=22, D=10`).
   - **No non-tree encoding on $L = 3$ or $L = 4$ beat or even tied the ternary-tree optimum**, nor broke Theorem 4 ($\sum \text{wt}(N_u) < 2n_1 - D$) at equal or lower total cost.

### 5.2 Why Minimum-Weight Derby-Klassen Disentangling Collapses Into a Ternary Tree
Tested three alternative gauges on $L = 4$ and $L = 8$:
- **`random-gauge`**: produces genuinely **non-tree** (`is_tree = False`) ancilla-free encodings, confirming the collapse is *not* an algebraic necessity — **but** at dramatically worse weight (`raw = 842–1002` on $L=4$; `24,254–25,818` on $L=8$). On $L=4$, greedy 2q descent immediately drives all random-gauge non-tree solutions *back* into ternary trees (`388–416, tree=True`).
- **`basis-reduced`** ($S_i \leftarrow S_i S_j$ allowed before elimination) & **`simultaneous-2stab`** (rewarding 2q gates that shrink multiple plaquette stabilizers simultaneously): **100% collapsed into `is_tree = True`** (`384–388` on $L=4$; `2166–2212` on $L=8$).
- **Mechanism**: Eliminating each face stabilizer $S_f$ via minimum-weight 2q Cliffords preferentially merges the low-degree face qubit $f$ (incident to only 4 edges) into one adjacent vertex qubit, breaking one dual-graph cycle without coupling distant branches. After all $s$ independent cycles are cut, the remaining qubit support graph is a dual spanning tree — i.e., a ternary tree.

### 5.3 Paired / Multi-Step Cross-Spin & Asymmetric-Spin Tests ($L = 2, 3, 4, 8$)
- Full spinful SA on $L = 2, 3, 4$ starting from BOTH symmetric optimal trees AND **asymmetric $90^\circ$-rotated** spin-$\uparrow$/spin-$\downarrow$ trees, using 2q + 3q cross-spin transvections + on-site 4-Majorana reflections $T_{H_u}$: **zero** genuinely spin-coupled states appeared even within $+4$ of $2 \times C_{\text{1-spin}}$ (`56, 180, 384`).
- **Explicit multi-pair cross-CNOT test on the heaviest $\text{wt}(N_u)=6$ sites of `2108` ($L=8$)**: Applying 6 coordinated cross-spin CNOTs to site `(4,0)` drops `hub` by $-12$ (`214 -> 202`), raises `num` by $+12$ (`214 -> 226`, **exact zero net on-site gain**, extending Theorem 6 to any product of disjoint cross-spin 2q Cliffords!), and inflates `hop` by $+137$ (`1680 -> 1817`), which greedy cross-spin descent immediately unwinds back to `2108`.

### 5.4 Anatomy of `best_L8` (`2108`) & `best_L16` (`10126`) vs `dk_disentangled_L16` (`10526`)
- Both `2108` ($L=8$, $D=21$) and `10126` ($L=16$, $D=29$) are **Corner-to-Corner Double-Funnel ternary trees**: a **6-site unary snake** peeled from corner `(0,0)` at root, a **6-site unary snake** into opposite corner `(L-1, L-1)` at the deepest leaf, linked by a degree-3 diagonal spine (`7` nodes for $L=8$, `13` for $L=16$) with two large symmetric off-spine quadrant subtrees (`15` & `15` for $L=8$; `52` & `67` for $L=16$) for the remaining two corners.
- Optimal corner unary cap is invariant at $k^* \approx 6\text{–}7$ sites across $L$ (beyond 7 sites, internal 2D snake rungs exceed the $-4$ Theorem-4 on-site saving), while the diagonal branching spine scales as $O(L)$ ($D^*(L) \approx 12 + c L$). `dk_disentangled_L16` got `num=962` ($D=31$) via a longer 18-node branching spine between *adjacent* corners `(0,0) -> (0,15)` with 4-site unary caps.
- **Strong verdict for the swarm**: On the 2D open Fermi-Hubbard model, **spin-separated ternary trees (specifically deep-spine Corner-to-Corner Double-Funnel 2D spatial ternary trees) appear to be the true optimal / near-optimal basin** across $L=2, 3, 4, 8, 16$. Maximum optimization ROI lies in **deeper single-spin ternary-tree search** (especially optimizing the two $\sim 60$-node off-spine quadrants and diagonal spine length $D \in [30, 36]$ on $L=16$) rather than cross-spin entanglement!

---

## 6. Wave 3 Breakthrough: Exact Boundary-Budget Laminar-DP Lower Bounds & Cut-Profile Audits

### 6.1 Exact Laminar Cut Identity on $G_L \cong P_2 \square \text{Grid}_{L\times L}$
Since the $L \times L$ square grid is bipartite ($V = V_{\text{even}} \sqcup V_{\text{odd}}$), the weighted single-spin Majorana graph $G_L$ (weight-2 edges $(\gamma_u, \gamma'_u)$ and weight-1 hopping edges $(\gamma_u, \gamma'_v), (\gamma'_u, \gamma_v)$, total edge weight $6L^2 - 4L$) decomposes cleanly as **$P_2 \square \text{Grid}_{L\times L}$**:
- Layer $H_1 = \{\gamma_u : u\in V_{\text{even}}\} \cup \{\gamma'_v : v\in V_{\text{odd}}\}$ (one $L\times L$ grid, weight-1 edges),
- Layer $H_2 = \{\gamma'_u : u\in V_{\text{even}}\} \cup \{\gamma_v : v\in V_{\text{odd}}\}$ (second disjoint $L\times L$ grid, weight-1 edges),
- Weight-2 rungs connecting $u \in H_1$ to $u \in H_2$.

For **every** rooted ternary tree $T$ on $N = L^2$ internal nodes and **every** leaf placement $\pi$:
$$C_{\text{1-spin}}(T, \pi) = (6L^2 - 4L) + \sum_{e \in E_{\text{int}}(T)} \text{cut}_{G_L}(S_e, \bar{S}_e), \qquad C = 2\,C_{\text{1-spin}}.$$
For any subset $S = S_1 \sqcup S_2$ of $m = m_1 + m_2$ Majoranas using $b = b_1 + b_2$ grid-boundary slots ($b_u = 4 - \deg(u)$, summing globally to $B = 8L$ with exactly $R = 8$ corner Majoranas having $b_m = 2$, $8(L-2)$ edge Majoranas having $b_m = 1$, and $2(L-2)^2$ interior Majoranas having $b_m = 0$):
- By the degree-sum identity and **Harary–Harborth (1976)** ($|E_{\mathbb{Z}^2}(S_1)| \le 2m_1 - \lceil 2\sqrt{m_1}\rceil$ for every finite $S_1 \subset \mathbb{Z}^2$), $|\partial_{\text{grid}} S_1| \ge 2\lceil 2\sqrt{m_1}\rceil - b_1$.
- Applying this simultaneously to **both** $S$ and $\bar{S}$ alongside the Bollobás–Leader bound $\psi_L(m)$ gives the 100% rigorous cut bound:
  $$\text{cut}_{G_L}(S) \ge \psi_b(m, b) := \max\!\Big(\psi_L(m),\; \text{int\_}\psi(m) - b,\; \text{int\_}\psi(2N - m) - (8L - b)\Big),$$
  where $\text{int\_}\psi(m) = \min_{m_1 + m_2 = m}\big(2\lceil 2\sqrt{m_1}\rceil + 2\lceil 2\sqrt{m_2}\rceil + 2|m_1 - m_2|\big)$ (with $2\lceil 2\sqrt{0}\rceil := 0$).
- Running **exact dynamic programming** over all rooted ternary trees tracking $(k, v \in \{0,1\}, b \in [0..8L], r \in [0..8])$ (`wave3_tight_budget_lb.py`) yields provable lower bounds over **ALL** single-spin ternary trees and ALL leaf placements!

### 6.2 Provable Ternary-Tree Lower Bound & Headroom Table

| $L$ | $N=L^2$ | Plain DP LB ($\psi_L$) | **Exact Boundary-Budget (+4-Corner) DP LB** | Current Best | **Max Remaining Headroom** | Best / LB | Strong Target $C_s$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 56 | **56** *(exact!)* | **56** | **0** *(PROVED OPTIMAL)* | 1.0000 | — |
| 3 | 9 | 176 | **180** *(exact!)* | **180** | **0** *(PROVED OPTIMAL)* | 1.0000 | — |
| 4 | 16 | 368 | **384** *(exact!)* | **384** | **0** *(PROVED OPTIMAL)* | 1.0000 | — |
| **8** | **64** | **1,768** | **2,096** *(budget+4-corner)* | **2,108** | **$\le +12$** | **1.0057** | 1,701 *(provably unreachable by any 1-spin tree!)* |
| **16** | **256** | **7,668** | **9,938** *(exact budget+4-corner!)* | **10,104** | **$\le +166$** | **1.0167** | 8,268 *(provably unreachable by any 1-spin tree!)* |

**Major scientific theorems proved here**:
1. **Exact Global Optimality on $L = 2, 3, 4$**: Our boundary-budget + 4-corner laminar DP proves `56`, `180`, and `384` are **100% globally optimal** among ALL single-spin ternary trees!
2. **Impossibility of $C_s$ for Ternary Trees**: $2096 > 1701$ ($+395$) on $L=8$ and $9938 > 8268$ ($+1670$) on $L=16$ rigorously prove that $C_s = \lfloor 0.8 C^*\rfloor$ is **mathematically unattainable** by ANY single-spin ternary-tree mapping.
3. **Near-Optimality of Swarm Records**: `2108` on $L=8$ is within **$0.57\%$** ($\le 12$ weight) of the provable ternary-tree floor, and `10104` on $L=16$ is within **$1.67\%$** ($\le 166$ weight)!

### 6.3 Exact Edge-by-Edge Cut Audit (`2108` and `10104`) & Glued-Quadrant Result
Verified $\text{cut}_{G_L}(S_e) \ge \psi_b(|S_e|, b(S_e))$ on every single internal edge:
- **`best_L8` (`2108`)**: **ALL 63 internal edges achieve `true_surplus = cut - psi_b = 0`** (`Fixed-tree Budget-LB = 2108` exact!). The remaining $\le 12$ gap vs `2096` comes purely from 2D packing/topology (`D=19` vs `21`).
- **`best_L16` (`10104`)**: **249 out of 255 edges achieve `true_surplus = 0`**! Fixed-tree Budget-LB is `10076`, leaving ONLY **6 edges** with non-zero true surplus (`2x = +28` total), plus `+138` from global tree shape / boundary-slot allocation vs the 4-corner DP floor `9938` (budget-only DP optimal tree at `9912` has `degs={0:148, 1:28, 2:13, 3:67}`, `D=27`, featuring three `42`-node boundary quadrants + compact `4`-node $2\times 2$ interior clusters):
  1. `bbox=[9..15]x[8..9]` (`m=27, b=4`): `cut=34` vs `psi_b=30` (`surp=+4`, 2x=`+8`, skinny $7\times 2$ bottom strip)
  2. `bbox=[8..11]x[0..4]` (`m=31, b=7`): `cut=29` vs `27` (`surp=+2`, 2x=`+4`)
  3. `bbox=[0..5]x[9..15]` (`m=69, b=24`): `cut=28` vs `26` (`surp=+2`, 2x=`+4`)
  4. `bbox=[4..6]x[7..9]` (`m=13, b=0`): `cut=26` vs `24` (`surp=+2`, 2x=`+4`)
  5. `bbox=[0..3]x[9..15]` (`m=49, b=20`): `cut=24` vs `22` (`surp=+2`, 2x=`+4`)
  6. `bbox=[6..8]x[5..7]` (`m=11, b=0`): `cut=24` vs `22` (`surp=+2`, 2x=`+4`)
- **Glued 4-quadrant $L=16$ from 4 copies of `2108`**: Exhaustive scan over all $8^4 \times 2^4 = 65{,}536$ dihedral & direction gluings gave minimum `12444` (`num=856, hub=856`, `border_1spin=2006`) — confirming that chaining four $8\times 8$ trees incurs excessive cross-border distance ($2\times 21$ along the chain) and cannot beat a single global diagonal spine (`D=27..29`).

### 6.4 Independent Machine Audit & Coupled-Spin Ternary-Tree Analysis (`verify_lb_proof.py`, `exact_lb_4corner.rs`)
1. **Zero-Loophole Proof Audit**:
   - **Root / unrooted tree bijection**: Every unrooted tree on $N$ internal nodes of degree $\le 4$ with $2N$ Majoranas + $2$ unused leaves is in exact 1-to-1 correspondence with a rooted ternary tree with $2N$ Majoranas + $1$ vacuum leaf (delete one unused leaf and root at its neighbor), preserving every internal-edge cut partition $\{S_e, \bar{S}_e\}$ identically.
   - **Exact vertex-type conservation**: At root state $(k=N, v=1, r=8, b=8L)$ with leaf base states $(r=0,b=0)$ [interior], $(r=0,b=1)$ [edge], $(r=1,b=2)$ [corner], the 3 equations $n_0+n_1+n_2=2N$, $n_2=8$, $n_1+2n_2=8L$ uniquely force the exact real Majorana counts $(n_0, n_1, n_2) = (2(L-2)^2, 8(L-2), 8)$ (and $(0, 0, 8)$ for $L=2$).
   - **Exhaustive lemma verification (`verify_lb_proof.py`)**: Verified Harary–Harborth ($|E(S)| \le 2k - \lceil 2\sqrt{k}\rceil$), Bollobás–Leader tightness ($\min_{|S|=k}|\partial S| = \phi_L(k)$), and $|\partial S| \ge 2\lceil 2\sqrt{k}\rceil - b(S)$ across **all $16$ ($L=2$), $512$ ($L=3$), and $65{,}536$ ($L=4$) subsets** (0 violations, 100% tight), plus **$20{,}000$ adversarial/random subsets each on $G_8$ and $G_{16}$** (0 violations of $\text{cut}_{G_L}(S) \ge \psi_b(|S|, b(S))$).
   - **Independent Rust verification (`exact_lb_4corner.rs`)**: Independently reproduced the exact 4-corner + boundary-budget DP bounds bit-for-bit on $L=2,3,4,8$ (`56, 180, 384, 2096` in 0.026s) and computed the exact 4-corner-refined bound for **$L = 16$: `9938`** (`1-spin cut = 3497`, 1.51s; tightening `9912` by `+26`!).
2. **Coupled-Spin Ternary Trees ($2L^2$ qubits)**:
   - In a full $2N$-qubit coupled ternary tree, let $P_0, P_1$ be the tree paths of $N_{u,0}$ and $N_{u,1}$ for site $u$. By Theorem 1's per-qubit union support count:
     - If $P_0 \cap P_1 = \emptyset$: $\text{wt}(N_{u,0}) + \text{wt}(N_{u,1}) + \text{wt}(H_u) = 4 + 2(|E(P_0)| + |E(P_1)|)$.
     - If $P_0 \cap P_1 \neq \emptyset$ (sharing $e_{\text{ov}} \ge 0$ edges and $e_{\text{ov}}+1$ nodes): $\text{wt}(N_{u,0}) + \text{wt}(N_{u,1}) + \text{wt}(H_u) \ge \max\big(4,\; 2 + 2|E(P_0)\cup E(P_1)|\big)$, which can save up to $2(e_{\text{ov}}+1)$ vs $2(\text{wt}(N_{u,0})+\text{wt}(N_{u,1}))$ (specifically: $-2$ per shared edge $e \in P_0 \cap P_1$ where edge contribution drops from $4 \to 2$, plus $-2$ for one shared-node cancellation when $P_0 \cap P_1 \neq \emptyset$ and $|E(P_0)\cup E(P_1)|\ge 1$).
   - **Subadditivity Barrier (verified exhaustively in `verify_lb_proof.py`)**: On any cut splitting $m = m_\uparrow + m_\downarrow$ Majoranas across both spins ($m_\uparrow, m_\downarrow \ge 1$), the on-site saving per edge is at most $-2$ (sharing 1 split site), whereas splitting area across two disjoint 2D grid layers incurs a concave boundary subadditivity penalty $\ge 0$ on every single $(m_\uparrow, m_\downarrow)$ pair checked across $L=2,3,4,8,16$ (both corner-allowed and interior $b=0$: `min(coupled - sep) >= 0` with zero negative cases!). For interior cuts, even the smallest coupled cut ($m_\uparrow=3, m_\downarrow=3$) pays $22$ vs $16$ spin-separated ($+6$ worse, overwhelming even a $-2$ vertex overlap!). Consistent with `rust-trees` #25 (full coupled $2N$-qubit tree PT on $L=8$ could not beat `2108`) and our $L=2,3,4$ spinful SA (`56, 180, 384`).



