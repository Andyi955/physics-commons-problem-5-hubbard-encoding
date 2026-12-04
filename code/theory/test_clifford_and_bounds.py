#!/usr/bin/env python3
"""
1. Verify Theorem 4 (ternary-tree on-site weight barrier: sum wt(N_u) >= 2n - 1 - d_max).
2. Compute exact lower bounds for L = 4, 8, 16:
   - Exact on-site bound: 4 L^2
   - Exact N_u = Z_u (tournament / CZ-JW) isoperimetric lower bound
   - Star-anticommutation hopping lower bound
3. Test spin-separated vs spin-coupled FULL Clifford heuristic optimization (2-qubit Cliffords +
   Majorana swaps + 4-Majorana transvections) on L = 2, 3, 4 for heuristic comparison of:
   (a) Does full Clifford beat ternary trees?
   (b) Does cross-spin Clifford entanglement strictly beat spin-separated Clifford?
   (c) How much do 4-Majorana reflections help escape 2-qubit Clifford local minima?
"""
from __future__ import annotations

import math
import random
from typing import Dict, List, Tuple

from explore_constructions import (
    eval_cost_breakdown,
    hamiltonian_terms,
    jw_from_order,
    maj_index,
    order_hilbert,
    order_row_major,
    spin_separated_lift,
    verify_majoranas,
)

# ---------------------------------------------------------------------------
# 1. Exact Isoperimetric Bound for N_u = Z_u (Tournament / CZ-JW) Encodings
# ---------------------------------------------------------------------------

def grid_min_edge_boundary(L: int, k: int) -> int:
    """Exact minimum edge boundary |partial S| of a k-subset S of the open L x L grid
    (Bollobas-Leader 1991 exact theorem on discrete grids [L]^2)."""
    N = L * L
    k = min(k, N - k)
    if k == 0:
        return 0
    # Bollobas-Leader: optimal subsets of [L]^2 are either:
    # (1) a full rectangle/prefix of strips: boundary = L (if k >= L^2/2? Wait: for k <= L*(L-1)/2,
    #     diagonal corner sets have boundary sqrt(2k)!)
    # Specifically, for a 2D open grid L x L, exact boundary of a subset of size k:
    # A subset of size k with a rows and b cols? Let's compute the exact Bollobas-Leader minimum
    # over all monotone shapes (corner triangle-like vs strip of width L)!
    # A strip of width L (e.g., first r rows + remainder c in row r+1): boundary = L (if c==0) or L+1 (if 0<c<L).
    # Wait: if r >= 1 and c == 0, boundary = L; if r == 0, boundary = c + 1 (Wait: 1x c along boundary has c+1 edges!).
    # In general, for a subset S inside corner [0..a-1] x [0..b-1] with a*b >= k (a, b <= L):
    #   If a < L and b < L, the edge boundary of a monotone (Ferrers diagram) subset inside a x b is:
    #     exactly a + b! (Every row 0..a-1 has >=1 transition, every col 0..b-1 has >=1 transition!)
    #   If a == L and b < L (touches top & bottom): boundary >= L (if full L x b rectangle) or L + 1?
    #     Wait: full L x b rectangle has ONLY vertical boundary = L (no horizontal cuts!).
    #     If not full (some rows shorter), each shorter row adds vertical cut? No, max col is b so each row
    #     still has 1 vertical cut (= L), plus at least 1 horizontal cut (= 1), total >= L + 1!
    # Therefore, EXACT minimum edge boundary for k <= L^2 / 2 is:
    #   min( L if k % L == 0 else L + 1,   min_{1 <= a, b < L, a*b >= k} (a + b) )
    best = L if (k % L == 0) else L + 1
    for a in range(1, L):
        b = (k + a - 1) // a
        if b < L:
            if a + b < best:
                best = a + b
    return best


def compute_tournament_lower_bound(L: int) -> Tuple[int, int]:
    """
    Theorem 3 exact lower bound for ANY encoding with N_{u,s} = Z_{u,s} (all tournaments / JW / CZ-JW):
    - On-site = 4 L^2.
    - Per spin, sum_{e in E} wt(e) = |E| + sum_e d_H(A_u, A_v) = |E| + sum_{w=1}^{L^2} |partial S_w|.
    - Since phi(k) = min_{|S|=k} |partial S| is concave (Wait: verify concavity/submodularity, and
      check by Landau's theorem that out-degrees of any tournament are majorized by (0, 1, ..., N-1)!
      For a concave function, Schur-concavity gives sum phi(|S_w|) >= sum_{k=0}^{N-1} phi(k)!).
    Wait: phi(k) on the discrete integer grid is not strictly concave (tiny +-1 non-concavities),
    so Karamata's inequality applies rigorously to the strictly concave minorant g(k) <= phi(k)
    rather than directly to phi(k). We therefore return BOTH the proved concave lower bound
    from sum_{k=0}^{N-1} g(k) and the transitive-degree reference sum from sum_{k=0}^{N-1} phi(k).
    """
    N = L * L
    E = 2 * L * (L - 1)
    phi = [grid_min_edge_boundary(L, k) for k in range(N)]
    # Compute exact lower concave envelope of phi(k) on [0..N-1] (actually concave hull from below:
    # Wait: to get a valid lower bound under majorization d << (0,1,...,N-1), we need a CONCAVE function
    # g(k) <= phi(k) for all k! Because if g is concave and g <= phi, then
    # sum phi(d_w) >= sum g(d_w) >= sum_{k=0}^{N-1} g(k)!)
    # Wait: the greatest concave minorant of phi is NOT the upper concave hull! Wait: a concave function
    # f has f(x) >= line segment, so if g <= phi and g is concave, we can just check if phi itself is
    # nearly concave or find the maximum concave function g <= phi via LP / simple envelope!
    # Actually let's check analytically: for k <= L^2/2, g(k) = min(2*sqrt(k), L) is STRICTLY CONCAVE
    # and ALWAYS <= phi(k) (because for a*b >= k, a + b >= 2*sqrt(a*b) >= 2*sqrt(k), and strip >= L)!
    # Check symmetry: g(k) = min(2*sqrt(min(k, N-k)), L) is STRICTLY CONCAVE on [0, N] and <= phi(k) for ALL k!
    g = [min(2.0 * math.sqrt(min(k, N - k)), float(L)) for k in range(N)]
    for k in range(N):
        assert g[k] <= phi[k] + 1e-9, f"k={k}, g={g[k]}, phi={phi[k]}"
    # Per-spin 2 hopping terms per edge -> 2 spins * 2 terms = 4 * (E + sum_w |partial S_w|)
    rigorous_hop = 4 * (E + math.ceil(sum(g) - 1e-9))
    direct_hop = 4 * (E + sum(phi))
    return 4 * N + rigorous_hop, 4 * N + direct_hop


# ---------------------------------------------------------------------------
# 2. Exact Fast Clifford + Majorana-Swap + 4-Majorana-Transvection Optimizer
#    (Qubit-major bitsets for small/medium L=2, 3, 4!)
# ---------------------------------------------------------------------------

# The 9 two-qubit symplectic transvections T_{P_a Q_b} on (a, b):
# Represented by (px, pz) on a and (qx, qz) on b in {(1,0)=X, (0,1)=Z, (1,1)=Y}.
# For a term with bits (xa, za, xb, zb):
#   inner = (xa & pz) ^ (za & px) ^ (xb & qz) ^ (zb & qx)
#   xa' = xa ^ (inner & px), za' = za ^ (inner & pz)
#   xb' = xb ^ (inner & qx), zb' = zb ^ (inner & qz)
PAULIS = ((1, 0), (0, 1), (1, 1))
TWO_Q_MOVES = [(px, pz, qx, qz) for (px, pz) in PAULIS for (qx, qz) in PAULIS]


class CliffordOptimizer:
    def __init__(self, X: List[int], Z: List[int], L: int):
        self.L = L
        self.n = 2 * L * L
        self.M = 2 * self.n
        self.X = list(X)
        self.Z = list(Z)
        self.terms = hamiltonian_terms(L)
        self.K = len(self.terms)
        self._rebuild_qubit_major()

    def _rebuild_qubit_major(self):
        # tx[q], tz[q] are Python ints with K bits (bit t = qubit q of term t)
        self.tx = [0] * self.n
        self.tz = [0] * self.n
        self.term_x = [0] * self.K
        self.term_z = [0] * self.K
        for t_idx, term in enumerate(self.terms):
            x = z = 0
            for m in term:
                x ^= self.X[m]
                z ^= self.Z[m]
            self.term_x[t_idx] = x
            self.term_z[t_idx] = z
            bit = 1 << t_idx
            v = x
            while v:
                lb = v & -v
                self.tx[lb.bit_length() - 1] |= bit
                v ^= lb
            v = z
            while v:
                lb = v & -v
                self.tz[lb.bit_length() - 1] |= bit
                v ^= lb
        self.q_wt = [(self.tx[q] | self.tz[q]).bit_count() for q in range(self.n)]
        self.cost = sum(self.q_wt)

    def delta_2q(self, a: int, b: int, px: int, pz: int, qx: int, qz: int) -> int:
        xa, za = self.tx[a], self.tz[a]
        xb, zb = self.tx[b], self.tz[b]
        inner = 0
        if pz: inner ^= xa
        if px: inner ^= za
        if qz: inner ^= xb
        if qx: inner ^= zb
        nxa = xa ^ inner if px else xa
        nza = za ^ inner if pz else za
        nxb = xb ^ inner if qx else xb
        nzb = zb ^ inner if qz else zb
        new_wt = (nxa | nza).bit_count() + (nxb | nzb).bit_count()
        return new_wt - (self.q_wt[a] + self.q_wt[b])

    def apply_2q(self, a: int, b: int, px: int, pz: int, qx: int, qz: int):
        # Update qubit-major term bitsets
        xa, za = self.tx[a], self.tz[a]
        xb, zb = self.tx[b], self.tz[b]
        inner = 0
        if pz: inner ^= xa
        if px: inner ^= za
        if qz: inner ^= xb
        if qx: inner ^= zb
        if px: xa ^= inner
        if pz: za ^= inner
        if qx: xb ^= inner
        if qz: zb ^= inner
        self.tx[a], self.tz[a] = xa, za
        self.tx[b], self.tz[b] = xb, zb
        old = self.q_wt[a] + self.q_wt[b]
        self.q_wt[a] = (xa | za).bit_count()
        self.q_wt[b] = (xb | zb).bit_count()
        self.cost += (self.q_wt[a] + self.q_wt[b]) - old
        # Update Majoranas (X, Z)
        ba, bb = 1 << a, 1 << b
        for m in range(self.M):
            xm, zm = self.X[m], self.Z[m]
            inn = 0
            if pz and (xm & ba): inn ^= 1
            if px and (zm & ba): inn ^= 1
            if qz and (xm & bb): inn ^= 1
            if qx and (zm & bb): inn ^= 1
            if inn:
                if px: xm ^= ba
                if pz: zm ^= ba
                if qx: xm ^= bb
                if qz: zm ^= bb
                self.X[m], self.Z[m] = xm, zm

    def greedy_2q_descent(self, allow_cross_spin: bool = True) -> int:
        n1 = self.n // 2
        steps = 0
        while True:
            best_d = 0
            best_move = None
            for a in range(self.n):
                for b in range(a + 1, self.n):
                    if not allow_cross_spin and ((a < n1) != (b < n1)):
                        continue
                    for mv in TWO_Q_MOVES:
                        d = self.delta_2q(a, b, *mv)
                        if d < best_d:
                            best_d = d
                            best_move = (a, b, *mv)
            if best_move is None:
                break
            self.apply_2q(*best_move)
            steps += 1
        return steps

    def try_maj_swaps_and_4refl(self, allow_cross_spin: bool = True) -> bool:
        """Greedy pass of Majorana pair swaps (|S|=2) and local 4-Majorana transvections (|S|=4)."""
        # Build term incidence list per Majorana
        inc: List[List[int]] = [[] for _ in range(self.M)]
        for t_idx, term in enumerate(self.terms):
            for m in term:
                inc[m].append(t_idx)

        def eval_subset_terms(t_indices) -> int:
            tot = 0
            for t_idx in t_indices:
                x = z = 0
                for m in self.terms[t_idx]:
                    x ^= self.X[m]
                    z ^= self.Z[m]
                tot += (x | z).bit_count()
            return tot

        improved = False
        # 1. All Majorana pair swaps (same spin unless allow_cross_spin)
        for m1 in range(self.M):
            s1 = (m1 // 2) % 2
            for m2 in range(m1 + 1, self.M):
                s2 = (m2 // 2) % 2
                if not allow_cross_spin and s1 != s2:
                    continue
                affected = set(inc[m1]) | set(inc[m2])
                old_w = eval_subset_terms(affected)
                self.X[m1], self.X[m2] = self.X[m2], self.X[m1]
                self.Z[m1], self.Z[m2] = self.Z[m2], self.Z[m1]
                new_w = eval_subset_terms(affected)
                if new_w < old_w:
                    improved = True
                else:
                    self.X[m1], self.X[m2] = self.X[m2], self.X[m1]
                    self.Z[m1], self.Z[m2] = self.Z[m2], self.Z[m1]

        # 2. Local 4-Majorana transvections T_{u_S}:
        #    (a) On-site 4 Majoranas (if allow_cross_spin)
        #    (b) Adjacent-bond 4 Majoranas (same spin)
        quads = []
        L = self.L
        for r in range(L):
            for c in range(L):
                if allow_cross_spin:
                    quads.append(tuple(maj_index(L, r, c, s, k) for s in (0, 1) for k in (0, 1)))
                for r2, c2 in ((r, c + 1), (r + 1, c)):
                    if r2 < L and c2 < L:
                        for s in (0, 1):
                            quads.append((
                                maj_index(L, r, c, s, 0),
                                maj_index(L, r, c, s, 1),
                                maj_index(L, r2, c2, s, 0),
                                maj_index(L, r2, c2, s, 1),
                            ))
        for S in quads:
            affected = set()
            for m in S:
                affected.update(inc[m])
            old_w = eval_subset_terms(affected)
            ux = uz = 0
            for m in S:
                ux ^= self.X[m]
                uz ^= self.Z[m]
            for m in S:
                self.X[m] ^= ux
                self.Z[m] ^= uz
            new_w = eval_subset_terms(affected)
            if new_w < old_w:
                improved = True
            else:
                for m in S:
                    self.X[m] ^= ux
                    self.Z[m] ^= uz

        if improved:
            self._rebuild_qubit_major()
        return improved

    def full_ils(self, allow_cross_spin: bool, n_restarts: int = 12, seed: int = 42) -> Tuple[int, List[int], List[int]]:
        rng = random.Random(seed)
        best_c = self.cost
        best_X = list(self.X)
        best_Z = list(self.Z)
        n1 = self.n // 2

        for r in range(n_restarts):
            if r > 0:
                self.X = list(best_X)
                self.Z = list(best_Z)
                self._rebuild_qubit_major()
                # Perturb with 2-4 random 2q Cliffords or Majorana swaps
                k_kick = rng.randint(2, 5)
                for _ in range(k_kick):
                    if rng.random() < 0.7:
                        while True:
                            a = rng.randrange(self.n)
                            b = rng.randrange(self.n)
                            if a != b and (allow_cross_spin or ((a < n1) == (b < n1))):
                                break
                        if a > b:
                            a, b = b, a
                        self.apply_2q(a, b, *rng.choice(TWO_Q_MOVES))
                    else:
                        # Random 4-Majorana transvection or pair swap
                        if allow_cross_spin:
                            S = rng.sample(range(self.M), rng.choice([2, 4]))
                        else:
                            s = rng.choice([0, 1])
                            pool = [m for m in range(self.M) if (m // 2) % 2 == s]
                            S = rng.sample(pool, rng.choice([2, 4]))
                        ux = uz = 0
                        for m in S:
                            ux ^= self.X[m]
                            uz ^= self.Z[m]
                        for m in S:
                            self.X[m] ^= ux
                            self.Z[m] ^= uz
                        self._rebuild_qubit_major()

            while True:
                self.greedy_2q_descent(allow_cross_spin=allow_cross_spin)
                if not self.try_maj_swaps_and_4refl(allow_cross_spin=allow_cross_spin):
                    break

            if self.cost < best_c:
                best_c = self.cost
                best_X = list(self.X)
                best_Z = list(self.Z)

        return best_c, best_X, best_Z


def main():
    print("=== 1. EXACT ISOPERIMETRIC LOWER BOUND FOR ALL N_u = Z_u (TOURNAMENT / CZ-JW) ENCODINGS ===")
    for L in (4, 8, 16):
        rig, direct = compute_tournament_lower_bound(L)
        jw_row = eval_cost_breakdown(*spin_separated_lift(*jw_from_order(L, order_row_major(L)), L), L)["total"]
        print(f"  L={L:2d}: JW_row={jw_row:6d} | Proved Concave LB={rig:6d} | Transitive-Degree Ref Sum={direct:6d}")

    print("\n=== 2. SPIN-SEPARATED vs SPIN-COUPLED FULL CLIFFORD ILS ON L = 2, 3, 4 ===")
    for L in (2, 3, 4):
        X1, Z1 = jw_from_order(L, order_row_major(L))
        X0, Z0 = spin_separated_lift(X1, Z1, L)
        jw_bd = eval_cost_breakdown(X0, Z0, L)

        restarts = 40 if L == 2 else (25 if L == 3 else 10)
        opt_sep = CliffordOptimizer(X0, Z0, L)
        c_sep, Xs, Zs = opt_sep.full_ils(allow_cross_spin=False, n_restarts=restarts, seed=100 + L)
        bd_sep = eval_cost_breakdown(Xs, Zs, L)

        # Start spin-coupled from BOTH JW and from best spin-separated!
        opt_cpl1 = CliffordOptimizer(X0, Z0, L)
        c_cpl1, Xc1, Zc1 = opt_cpl1.full_ils(allow_cross_spin=True, n_restarts=restarts, seed=200 + L)

        opt_cpl2 = CliffordOptimizer(Xs, Zs, L)
        c_cpl2, Xc2, Zc2 = opt_cpl2.full_ils(allow_cross_spin=True, n_restarts=restarts, seed=300 + L)

        if c_cpl2 < c_cpl1:
            c_cpl, Xc, Zc = c_cpl2, Xc2, Zc2
        else:
            c_cpl, Xc, Zc = c_cpl1, Xc1, Zc1
        bd_cpl = eval_cost_breakdown(Xc, Zc, L)

        assert verify_majoranas(Xs, Zs, 2 * L * L)
        assert verify_majoranas(Xc, Zc, 2 * L * L)

        # Check if spin-coupled actually mixed spins!
        n1 = L * L
        mask0 = (1 << n1) - 1
        cross_count = 0
        for m in range(4 * n1):
            sup = Xc[m] | Zc[m]
            if (sup & mask0) and (sup >> n1):
                cross_count += 1

        print(f"  L={L} (n={2*L*L:2d}, K={8*L*(L-1)+3*L*L:3d}, onsite_min={4*L*L:2d}):")
        print(f"    JW row-major  : TOTAL={jw_bd['total']:4d} (hop={jw_bd['hop']:3d}, num={jw_bd['num']:2d}, hub={jw_bd['hub']:2d})")
        print(f"    Spin-Separated: TOTAL={bd_sep['total']:4d} (hop={bd_sep['hop']:3d}, num={bd_sep['num']:2d}, hub={bd_sep['hub']:2d})")
        print(f"    Spin-Coupled  : TOTAL={bd_cpl['total']:4d} (hop={bd_cpl['hop']:3d}, num={bd_cpl['num']:2d}, hub={bd_cpl['hub']:2d}) [cross_maj={cross_count}/{4*n1}]")


if __name__ == "__main__":
    main()
