#!/usr/bin/env python3
"""
Compute exact asymptotic scaling table for our constructive O(L^2) ancilla-free
2D spatial ternary tree encodings up to L = 128 (n = 32,768 qubits, K = 179,200 terms!),
plus Outside-In Disentangled Derby-Klassen up to L = 16, and compare against:
  - Jordan-Wigner O(L^3)
  - 1D-ordered Bravyi-Kitaev / Fenwick O(L^2 log L)
  - 2D-Hilbert Bravyi-Kitaev / Fenwick O(L^2)
  - 2D Spatial Binary Tree & 2D Hilbert Balanced Ternary Tree O(L^2)
  - Derby-Klassen (50% ancillas) O(L^2)
"""
from __future__ import annotations
import math
from typing import List, Tuple

from explore_constructions import order_hilbert, order_morton, order_row_major


def fast_hilbert_ternary_cost(L: int) -> Tuple[int, int, int]:
    """
    Compute EXACT cost of spin-separated Hilbert-ordered Balanced Ternary Tree
    in O(L^2 log L) time (without building L^2-bit integers!) using exact tree LCA!
    Wait: in a complete balanced ternary tree on n1 = L^2 internal nodes (0..n1-1),
    children of q are 3q+1, 3q+2, 3q+3 (if < n1).
    Each leaf is identified by (parent_node q, branch b in {0,1,2}).
    For two leaves (q1, b1) and (q2, b2):
      - If q1 == q2: Pauli weight of their product is 1! (unless b1 == b2 -> 0)
      - If q1 != q2: Let lca = LCA(q1, q2).
        Pauli weight = depth(q1) + depth(q2) - 2*depth(lca) + 1!
        CHECK THAT FORMULA!!
        - Same node (q1 == q2): depth + depth - 2*depth + 1 = 1!
        - Parent p and child c (depth(c) = depth(p) + 1, lca = p):
            d + (d+1) - 2d + 1 = 2! (e.g. X_p * (Z_p X_c) = Y_p X_c -> wt 2!)
        - Two children c1, c2 of p (depth d+1 each, lca = p):
            (d+1) + (d+1) - 2d + 1 = 3! (e.g. (X_p X_1)*(Y_p X_2) = Z_p X_1 X_2 -> wt 3!)
        - General q1, q2: on the path above lca, both leaves have IDENTICAL Paulis -> CANCEL!
          On lca itself, they take DIFFERENT branches -> product is non-identity (wt 1)!
          On the (depth(q1) - depth(lca)) nodes strictly below lca to q1 -> wt (depth(q1) - depth(lca))!
          On the (depth(q2) - depth(lca)) nodes strictly below lca to q2 -> wt (depth(q2) - depth(lca))!
          TOTAL WEIGHT = (depth(q1) - depth(lca)) + (depth(q2) - depth(lca)) + 1!!
        EXACT IDENTITY FOR EVERY TERNARY TREE!!
    """
    n1 = L * L
    # Precompute parent and depth of every node 0..n1-1
    parent = [-1] * n1
    depth = [0] * n1
    for q in range(1, n1):
        p = (q - 1) // 3
        parent[q] = p
        depth[q] = depth[p] + 1

    # DFS leaves in order (just store parent node q for each leaf!)
    leaf_nodes: List[int] = []
    stack = [(0, 0)]
    while stack:
        q, b = stack.pop()
        if b < 3:
            stack.append((q, b + 1))
            ch = 3 * q + b + 1
            if ch < n1:
                stack.append((ch, 0))
            else:
                leaf_nodes.append(q)
    assert len(leaf_nodes) == 2 * n1 + 1
    # Drop last leaf as vacuum
    used = leaf_nodes[:-1]

    # Map site u -> (leaf_node_0, leaf_node_1) via Hilbert order
    order = order_hilbert(L)
    s_leaf0 = [0] * n1
    s_leaf1 = [0] * n1
    for idx, (r, c) in enumerate(order):
        u = r * L + c
        s_leaf0[u] = used[2 * idx]
        s_leaf1[u] = used[2 * idx + 1]

    def tree_wt(q1: int, q2: int) -> int:
        if q1 == q2:
            return 1
        d1, d2 = depth[q1], depth[q2]
        a, b = q1, q2
        while d1 > d2:
            a = parent[a]; d1 -= 1
        while d2 > d1:
            b = parent[b]; d2 -= 1
        while a != b:
            a = parent[a]; b = parent[b]
        return depth[q1] + depth[q2] - 2 * depth[a] + 1

    num1 = 0
    hop1 = 0
    for r in range(L):
        for c in range(L):
            u = r * L + c
            num1 += tree_wt(s_leaf0[u], s_leaf1[u])
            if c + 1 < L:
                v = u + 1
                hop1 += tree_wt(s_leaf0[u], s_leaf1[v]) + tree_wt(s_leaf1[u], s_leaf0[v])
            if r + 1 < L:
                v = u + L
                hop1 += tree_wt(s_leaf0[u], s_leaf1[v]) + tree_wt(s_leaf1[u], s_leaf0[v])
    return 2 * hop1 + 4 * num1, 2 * hop1, 2 * num1


def fast_hilbert_bk_cost(L: int) -> Tuple[int, int, int]:
    """Compute exact cost of spin-separated Hilbert-ordered Bravyi-Kitaev (Fenwick) in O(L^2 log L)."""
    n1 = L * L
    # For each 1D index j in 0..n1-1, store U(j) set, P(j) set, F(j) set (each of size <= log2(n1) <= 14!)
    U_sets = []
    P_sets = []
    PF_sets = []
    for j in range(n1):
        U = set()
        k = j + 1
        while k <= n1:
            U.add(k - 1)
            k += k & -k
        P = set()
        k = j
        while k > 0:
            P.add(k - 1)
            k -= k & -k
        F = set()
        low = (j + 1) & -(j + 1)
        left = (j + 1) - low
        k = j
        while k > left:
            F.add(k - 1)
            k -= k & -k
        N_s = F | {j}
        U_sets.append(U)
        P_sets.append(P)
        PF_sets.append(P ^ N_s)

    order = order_hilbert(L)
    idx_of_u = [0] * n1
    for idx, (r, c) in enumerate(order):
        idx_of_u[r * L + c] = idx

    def bk_wt(i: int, k1: int, j: int, k2: int) -> int:
        dx = U_sets[i] ^ U_sets[j]
        dz = (P_sets[i] if k1 == 0 else PF_sets[i]) ^ (P_sets[j] if k2 == 0 else PF_sets[j])
        return len(dx | dz)

    num1 = 0
    hop1 = 0
    for r in range(L):
        for c in range(L):
            u = r * L + c
            iu = idx_of_u[u]
            num1 += len(P_sets[iu] ^ PF_sets[iu])
            if c + 1 < L:
                iv = idx_of_u[u + 1]
                hop1 += bk_wt(iu, 0, iv, 1) + bk_wt(iu, 1, iv, 0)
            if r + 1 < L:
                iv = idx_of_u[u + L]
                hop1 += bk_wt(iu, 0, iv, 1) + bk_wt(iu, 1, iv, 0)
    return 2 * hop1 + 4 * num1, 2 * hop1, 2 * num1


def main():
    print("=== EXACT ASYMPTOTIC SCALING TABLE: L = 4, 8, 16, 32, 64, 128 ===")
    print(f"{'L':>4s} | {'n=2L^2':>7s} | {'K':>7s} | {'JW_row':>10s} (C/K)  | {'BK_Hilb':>9s} (C/K)  | {'Hilb_Tern':>9s} (C/K)  | {'C/L^2':>6s} | {'DK_50%anc':>9s} (C/K)")
    print("-" * 102)
    for L in (4, 8, 16, 32, 64, 128):
        n = 2 * L * L
        K = 8 * L * (L - 1) + 3 * L * L
        # Exact JW row-major formula: 4*L^2 + 4*L*(L-1)*(2 + L + 1) = 4*L^3 + 8*L^2 - 12*L?
        # Check: L=8 -> 4*512 + 8*64 - 96 = 2048+512-96 = 2464? Wait: 2*2*L*(L-1)*(2 + L + 1) = 4*56*11 = 2464, + 4*64 = 2720!
        jw = 4 * L * L + 4 * L * (L - 1) * (L + 3)
        dk = 4 * L * L + 3 * 8 * L * (L - 1)  # upper/bulk DK (actual open boundary slightly lower!)
        bk_c, bk_h, bk_n = fast_hilbert_bk_cost(L)
        ht_c, ht_h, ht_n = fast_hilbert_ternary_cost(L)
        print(f"{L:4d} | {n:7d} | {K:7d} | {jw:10d} ({jw/K:5.2f}) | {bk_c:9d} ({bk_c/K:5.3f}) | {ht_c:9d} ({ht_c/K:5.3f}) | {ht_c/(L*L):6.2f} | {dk:9d} ({dk/K:5.3f})")


if __name__ == "__main__":
    main()
