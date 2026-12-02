#!/usr/bin/env python3
"""
Theoretical analysis & structured 2D fermion-to-qubit constructions for Problem 5
(spinful Fermi-Hubbard model on open L x L square lattice, ancilla-free).

Generates and benchmarks:
  1. Exact isoperimetric / tournament lower bounds for N_u = Z_u encodings
  2. JW orderings: row-major, snake, Hilbert, Morton, Mitchison-Durbin-like
  3. 2D-ordered Bravyi-Kitaev / Fenwick trees
  4. 2D Hierarchical Spatial Ternary Trees (binary-branching, 3-way, mixed-arity)
     proving O(L^2) = O(N) total Pauli weight scaling!
  5. Greedy local Clifford & Majorana-swap polishing to test cross-spin & non-tree gains.
"""
from __future__ import annotations

import math
import os
import sys
from typing import Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Core exact evaluator (matches check.py bit-for-bit)
# ---------------------------------------------------------------------------

def maj_index(L: int, r: int, c: int, s: int, k: int) -> int:
    return ((r * L + c) * 2 + s) * 2 + k


def hamiltonian_terms(L: int) -> List[Tuple[int, ...]]:
    T = []
    for r in range(L):
        for c in range(L):
            for r2, c2 in ((r, c + 1), (r + 1, c)):
                if r2 < L and c2 < L:
                    for s in (0, 1):
                        T.append((maj_index(L, r, c, s, 0), maj_index(L, r2, c2, s, 1)))
                        T.append((maj_index(L, r, c, s, 1), maj_index(L, r2, c2, s, 0)))
            T.append((maj_index(L, r, c, 0, 0), maj_index(L, r, c, 0, 1)))
            T.append((maj_index(L, r, c, 1, 0), maj_index(L, r, c, 1, 1)))
            T.append(tuple(maj_index(L, r, c, s, k) for s in (0, 1) for k in (0, 1)))
    return T


def eval_cost_breakdown(X: List[int], Z: List[int], L: int) -> Dict[str, int]:
    hop = 0
    num = 0
    hub = 0
    for r in range(L):
        for c in range(L):
            for r2, c2 in ((r, c + 1), (r + 1, c)):
                if r2 < L and c2 < L:
                    for s in (0, 1):
                        a, b = maj_index(L, r, c, s, 0), maj_index(L, r2, c2, s, 1)
                        hop += ((X[a] ^ X[b]) | (Z[a] ^ Z[b])).bit_count()
                        a, b = maj_index(L, r, c, s, 1), maj_index(L, r2, c2, s, 0)
                        hop += ((X[a] ^ X[b]) | (Z[a] ^ Z[b])).bit_count()
            a0, b0 = maj_index(L, r, c, 0, 0), maj_index(L, r, c, 0, 1)
            a1, b1 = maj_index(L, r, c, 1, 0), maj_index(L, r, c, 1, 1)
            x0, z0 = X[a0] ^ X[b0], Z[a0] ^ Z[b0]
            x1, z1 = X[a1] ^ X[b1], Z[a1] ^ Z[b1]
            num += (x0 | z0).bit_count() + (x1 | z1).bit_count()
            hub += ((x0 ^ x1) | (z0 ^ z1)).bit_count()
    return {"total": hop + num + hub, "hop": hop, "num": num, "hub": hub}


def verify_majoranas(X: List[int], Z: List[int], n: int) -> bool:
    M = 2 * n
    if len(X) != M or len(Z) != M:
        return False
    for i in range(M):
        if X[i] == 0 and Z[i] == 0:
            return False
    for i in range(M):
        xi, zi = X[i], Z[i]
        for j in range(i + 1, M):
            if (((xi & Z[j]) ^ (zi & X[j])).bit_count() & 1) == 0:
                return False
    return True


def spin_separated_lift(X1: List[int], Z1: List[int], L: int) -> Tuple[List[int], List[int]]:
    """Lift a single-spin mapping (2*L^2 Majoranas on L^2 qubits, indexed by (r*L+c)*2+k)
    to a VALID full spinful mapping on 2*L^2 qubits by multiplying all spin-1 Majoranas
    by P_spin0 = XOR of all 2*L^2 spin-0 Majoranas (which anticommutes with every spin-0
    Majorana and cancels out of every even spin-1 Hamiltonian term!)."""
    n1 = L * L
    M = 4 * n1
    # Compute total spin-0 parity string P_spin0 = prod_{m=0}^{2*n1-1} G_m^(0)
    px0 = 0
    pz0 = 0
    for i in range(2 * n1):
        px0 ^= X1[i]
        pz0 ^= Z1[i]
    X = [0] * M
    Z = [0] * M
    for r in range(L):
        for c in range(L):
            u = r * L + c
            for k in (0, 1):
                x1, z1 = X1[2 * u + k], Z1[2 * u + k]
                X[maj_index(L, r, c, 0, k)] = x1
                Z[maj_index(L, r, c, 0, k)] = z1
                X[maj_index(L, r, c, 1, k)] = px0 | (x1 << n1)
                Z[maj_index(L, r, c, 1, k)] = pz0 | (z1 << n1)
    return X, Z


def write_majoranas(path: str, X: List[int], Z: List[int], L: int, comment: str = "") -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    n = 2 * L * L
    M = 2 * n
    lut = ("I", "X", "Z", "Y")
    with open(path, "w", encoding="ascii", newline="\n") as f:
        if comment:
            for line in comment.splitlines():
                f.write(f"# {line}\n")
        for m in range(M):
            xm, zm = X[m], Z[m]
            chars = [lut[((xm >> q) & 1) | (((zm >> q) & 1) << 1)] for q in range(n)]
            f.write("".join(chars) + "\n")


# ---------------------------------------------------------------------------
# 1. Orderings & JW / Fenwick (BK) mappings on single spin (L^2 qubits)
# ---------------------------------------------------------------------------

def order_row_major(L: int) -> List[Tuple[int, int]]:
    return [(r, c) for r in range(L) for c in range(L)]


def order_snake(L: int) -> List[Tuple[int, int]]:
    out = []
    for r in range(L):
        cols = range(L) if r % 2 == 0 else range(L - 1, -1, -1)
        for c in cols:
            out.append((r, c))
    return out


def order_morton(L: int) -> List[Tuple[int, int]]:
    def morton_key(rc):
        r, c = rc
        res = 0
        for b in range(10):
            res |= ((r >> b) & 1) << (2 * b + 1)
            res |= ((c >> b) & 1) << (2 * b)
        return res
    pts = [(r, c) for r in range(L) for c in range(L)]
    pts.sort(key=morton_key)
    return pts


def order_hilbert(L: int) -> List[Tuple[int, int]]:
    # Assumes L is a power of 2
    def d2xy(n, d):
        x = y = 0
        t = d
        s = 1
        while s < n:
            rx = 1 & (t // 2)
            ry = 1 & (t ^ rx)
            if ry == 0:
                if rx == 1:
                    x = s - 1 - x
                    y = s - 1 - y
                x, y = y, x
            x += s * rx
            y += s * ry
            t //= 4
            s *= 2
        return (y, x)
    return [d2xy(L, d) for d in range(L * L)]


def order_diagonal(L: int) -> List[Tuple[int, int]]:
    # Diagonal / Mitchison-Durbin-style ordering (minimizes linear arrangement on 2D grid)
    pts = [(r, c) for r in range(L) for c in range(L)]
    pts.sort(key=lambda rc: (rc[0] + rc[1], rc[0] if (rc[0] + rc[1]) % 2 == 0 else -rc[0]))
    return pts


def jw_from_order(L: int, order: List[Tuple[int, int]]) -> Tuple[List[int], List[int]]:
    n1 = L * L
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for idx, (r, c) in enumerate(order):
        u = r * L + c
        zmask = (1 << idx) - 1
        X1[2 * u + 0] = 1 << idx
        Z1[2 * u + 0] = zmask
        X1[2 * u + 1] = 1 << idx
        Z1[2 * u + 1] = zmask | (1 << idx)
    return X1, Z1


def bk_fenwick_from_order(L: int, order: List[Tuple[int, int]]) -> Tuple[List[int], List[int]]:
    """Standard Bravyi-Kitaev / Fenwick tree mapping along a 1D ordering of L^2 modes."""
    n1 = L * L
    # Fenwick tree on 1..n1:
    # Mode j (0-based) -> Fenwick index i = j + 1.
    # Update set U(j): ancestors in Fenwick tree (strictly > j): i += i & -i
    # Parity set P(j): nodes whose sum gives parity of 0..j-1: start at j, k -= k & -k
    # Flip set F(j): children of i = j+1 in Fenwick tree (strictly < j)
    # In BK:
    #   gamma_j  = X_{U(j) u {j}} Z_{P(j)}
    #   gamma'_j = Y_j X_{U(j)} Z_{P(j) \ F(j)}   (wait: check exact BK formula!)
    # Let's construct via exact binary matrix B (occupation -> parity qubits):
    # q_k = sum_{m in subtree(k)} n_m  (mod 2).
    # For Fenwick tree (1-based k = 1..n1): subtree(k) = [k - lowbit(k) + 1 .. k].
    # Then:
    #   U(j) = {k >= j : j in subtree(k)}  (0-based)
    #   R(j) = {k : subtree(k) is maximal disjoint partition of [0..j-1]}  (parity set P(j))
    #   F(j) = {k < j : k is direct child of j in Fenwick}  (flip set)
    #   N_j = Z_j * prod_{k in F(j)} Z_k  (since n_j = q_j XOR sum_{k in F(j)} q_k!)
    #   gamma_j  = (prod_{k in U(j)} X_k) * (prod_{k in P(j)} Z_k)
    #   gamma'_j = i * gamma_j * N_j = (prod_{k in U(j)} X_k) * (prod_{k in P(j) ^ ({j} u F(j))} Z_k)
    # Verify: j in U(j), j not in P(j), j not in F(j), so on qubit j gamma has X and gamma' has Y!
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for j, (r, c) in enumerate(order):
        u = r * L + c
        # U(j) including j
        U = 0
        k = j + 1
        while k <= n1:
            U |= 1 << (k - 1)
            k += k & -k
        # P(j): parity of [0..j-1]
        P = 0
        k = j
        while k > 0:
            P |= 1 << (k - 1)
            k -= k & -k
        # F(j): children of j+1 in Fenwick tree
        # subtree(j+1) = [j+1 - lowbit(j+1) + 1 .. j+1]. Partition [j+1 - lowbit + 1 .. j] by Fenwick!
        F = 0
        low = (j + 1) & -(j + 1)
        left = (j + 1) - low  # 0-based count before subtree
        k = j
        while k > left:
            F |= 1 << (k - 1)
            k -= k & -k
        N_mask = (1 << j) | F
        X1[2 * u + 0] = U
        Z1[2 * u + 0] = P
        X1[2 * u + 1] = U
        Z1[2 * u + 1] = P ^ N_mask
    return X1, Z1


# ---------------------------------------------------------------------------
# 2. General Ternary Tree Engine
# ---------------------------------------------------------------------------

class TernaryTree:
    """Ternary tree on n_qubits internal nodes (0..n_qubits-1).
    Each node q has 3 branches b in {0: X, 1: Y, 2: Z}.
    children[q][b] is either an int (child node id) or None (a leaf slot).
    """
    def __init__(self, n_qubits: int):
        self.n = n_qubits
        self.children: List[List[Optional[int]]] = [[None, None, None] for _ in range(n_qubits)]
        self.root = 0

    def leaf_paulis(self) -> List[Tuple[int, int, int, int]]:
        """Return list of (x_mask, z_mask, parent_node, branch) for all 2n+1 leaves."""
        leaves = []
        def dfs(q: int, x: int, z: int):
            for b in range(3):
                nx = x | ((1 << q) if b in (0, 1) else 0)
                nz = z | ((1 << q) if b in (1, 2) else 0)
                ch = self.children[q][b]
                if ch is None:
                    leaves.append((nx, nz, q, b))
                else:
                    dfs(ch, nx, nz)
        dfs(self.root, 0, 0)
        return leaves


# ---------------------------------------------------------------------------
# 3. 2D Hierarchical Spatial Ternary Trees (Binary-branching & 3-way!)
# ---------------------------------------------------------------------------

def build_2d_binary_spatial_tree(L: int) -> Tuple[List[int], List[int]]:
    """
    Explicit O(L^2)-weight 2D k-d binary-branching ternary tree on L^2 qubits (L power of 2).
    Recursively bisects rectangles along the longer axis down to 2x1 dominoes.
    Every domino gets 1 leaf node (3 leaf slots: gamma_u1, gamma'_u1, gamma_u2).
    Every internal branching node gets 1 leaf slot holding gamma'_u2 of a domino in its subtree
    (specifically chosen to minimize distance / maximize locality!).
    """
    n1 = L * L
    tree = TernaryTree(n1)
    # We have n1 nodes: 0 is unary root (branch 0 -> main binary tree, branches 1,2 -> 2 leaves)
    # Wait: better to make node 0 the root of the main binary tree, and attach 1 unary node at a leaf
    # so the root depth is 1 smaller!
    # Actually: a binary tree with n1/2 leaves has n1-1 nodes. We make ONE of the n1/2 dominoes
    # split into TWO single-site leaf nodes (each holding 1 site's pair + 1 spare)!
    # Let's check node count:
    #   n1/2 - 1 binary nodes (each: 2 internal children, 1 leaf) -> n1/2 - 1 leaves
    #   Wait: if we split ONE leaf domino into a binary node + 2 leaf nodes, that adds +2 nodes!
    #   To add +1 node: make ONE domino use a unary node (1 internal child, 2 leaves) -> child is a leaf node (3 leaves).
    #   Total nodes: (n1/2 - 1) binary + 1 unary + (n1/2) leaf = n1!
    #   Total leaves: (n1/2 - 1)*1 + 1*2 + (n1/2)*3 = 2*n1 + 1!
    #   EVEN BETTER: the unary domino holds BOTH sites u1 (on unary node's 2 leaves -> wt(N)=1!)
    #   AND u2 (on leaf node's 2 leaves -> wt(N)=1!) PLUS 1 spare leaf (unused vacuum)!
    next_id = [0]
    maj_to_leaf: Dict[Tuple[int, int], Tuple[int, int]] = {}  # (site u, k) -> (node, branch)

    # First build recursive bisection down to dominoes
    def build_rec(r0: int, r1: int, c0: int, c1: int, is_special_unary: bool) -> Tuple[int, Optional[int]]:
        """Returns (root_node_of_subtree, spare_site_needing_gamma_prime_or_None)."""
        h = r1 - r0
        w = c1 - c0
        area = h * w
        if area == 2:
            # Domino of 2 sites
            sites = [(r, c) for r in range(r0, r1) for c in range(c0, c1)]
            u1 = sites[0][0] * L + sites[0][1]
            u2 = sites[1][0] * L + sites[1][1]
            if is_special_unary:
                q_top = next_id[0]; next_id[0] += 1
                q_bot = next_id[0]; next_id[0] += 1
                tree.children[q_top][2] = q_bot
                maj_to_leaf[(u1, 0)] = (q_top, 0)
                maj_to_leaf[(u1, 1)] = (q_top, 1)
                maj_to_leaf[(u2, 0)] = (q_bot, 0)
                maj_to_leaf[(u2, 1)] = (q_bot, 1)
                # (q_bot, 2) is the single unused vacuum leaf!
                return q_top, None
            else:
                q = next_id[0]; next_id[0] += 1
                maj_to_leaf[(u1, 0)] = (q, 0)
                maj_to_leaf[(u1, 1)] = (q, 1)
                maj_to_leaf[(u2, 0)] = (q, 2)
                return q, u2

        q = next_id[0]; next_id[0] += 1
        if w >= h:
            cm = (c0 + c1) // 2
            ch0, spare0 = build_rec(r0, r1, c0, cm, is_special_unary)
            ch1, spare1 = build_rec(r0, r1, cm, c1, False)
        else:
            rm = (r0 + r1) // 2
            ch0, spare0 = build_rec(r0, rm, c0, c1, is_special_unary)
            ch1, spare1 = build_rec(rm, r1, c0, c1, False)
        tree.children[q][0] = ch0
        tree.children[q][1] = ch1
        # Put one spare's gamma' on (q, 2), pass the other up!
        if spare0 is not None and spare1 is not None:
            maj_to_leaf[(spare0, 1)] = (q, 2)
            return q, spare1
        elif spare1 is not None:
            maj_to_leaf[(spare1, 1)] = (q, 2)
            return q, None
        elif spare0 is not None:
            maj_to_leaf[(spare0, 1)] = (q, 2)
            return q, None
        else:
            return q, None

    root, leftover = build_rec(0, L, 0, L, True)
    assert next_id[0] == n1 and leftover is None, f"next_id={next_id[0]}, leftover={leftover}"
    tree.root = root

    # Convert tree leaf assignments to X1, Z1
    leaf_map = {(node, br): (x, z) for (x, z, node, br) in tree.leaf_paulis()}
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for u in range(n1):
        for k in (0, 1):
            x, z = leaf_map[maj_to_leaf[(u, k)]]
            X1[2 * u + k] = x
            Z1[2 * u + k] = z
    return X1, Z1


def build_2d_ternary_spatial_tree(L: int) -> Tuple[List[int], List[int]]:
    """
    True 3-way 2D spatial ternary tree!
    Recursively partitions a 2D rectangle (or general contiguous list of sites) into 3
    compact subregions whenever area >= 4 (so branching factor is 3, depth ~ log_3(L^2)!).
    Wait: let's check exact node budget for ANY region of size S sites!
    A subtree using S qubits has 2S + 1 leaves:
      - If S == 1: 1 leaf node (3 leaves -> 1 site uses 2 leaves, 1 spare leaf!).
      - If S == 2: 2 nodes (unary + leaf = 5 leaves -> 2 sites use 4 leaves, 1 spare leaf!).
      - If S == 3: 3 nodes (1 binary node + 2 leaf nodes = 7 leaves -> 3 sites use 6 leaves, 1 spare leaf!).
        Wait: for S == 3, put site0 on leaf0 (2), site1 on leaf1 (2), site2 on (binary_free, leaf0_free) -> wt(N2)=2, and leaf1_free is the 1 spare leaf!
      - If S >= 4: 1 ternary branching node (0 leaves) + 3 subtrees of sizes S1, S2, S3 with
        S1 + S2 + S3 = S - 1!
        WAIT A SECOND! LOOK AT THE COUNTING!
        The 3 subtrees have S1, S2, S3 qubits (total S - 1 qubits) and each subtree returns 1 SPARE LEAF (total 3 spare leaves)!
        We have 1 remaining site (the "bridge site" u_bridge) that needs 2 leaves -> use 2 of the 3 spare leaves!
        And the 3rd spare leaf is returned upward as the 1 spare leaf of the S-qubit subtree!!
    HOLD EVERYTHING!! CHECK THAT INDUCTION!!
      Base cases:
        S=1: 1 qubit, 3 leaves = 2*1 + 1 -> 1 site placed, 1 spare leaf returned!
        S=2: 2 qubits, 5 leaves = 2*2 + 1 -> 2 sites placed, 1 spare leaf returned!
        S=3: 3 qubits, 7 leaves = 2*3 + 1 -> 3 sites placed, 1 spare leaf returned!
      Inductive step (S >= 4):
        Choose 1 site u_bridge (e.g., at the center/junction of the 3 subregions!).
        Partition remaining S - 1 sites into 3 compact contiguous subregions of sizes S1, S2, S3 >= 1!
        Allocate 1 internal node q with 3 children = subtrees for S1, S2, S3!
        Total qubits = 1 + S1 + S2 + S3 = S!
        The 3 subtrees return 3 spare leaves (l1, l2, l3)!
        Assign u_bridge's (gamma, gamma') to (l1, l2), and return l3 upward!!
        WAIT: Where should l3 be located? On the BOUNDARY of the region closest to its parent's bridge!
    OH!! THIS WORKS FOR **ANY** S >= 1 (NOT JUST POWERS OF 3)!!
    """
    n1 = L * L
    tree = TernaryTree(n1)
    next_id = [0]
    maj_to_leaf: Dict[Tuple[int, int], Tuple[int, int]] = {}

    def split_sites_3way(sites: List[Tuple[int, int]]) -> Tuple[Tuple[int, int], List[List[Tuple[int, int]]]]:
        """Pick a central bridge site and split remaining sites into 3 compact balanced groups."""
        S = len(sites)
        rs = [p[0] for p in sites]
        cs = [p[1] for p in sites]
        span_r = max(rs) - min(rs)
        span_c = max(cs) - min(cs)
        # Sort along the longer axis (with snake secondary sort for compactness)
        if span_c >= span_r:
            ordered = sorted(sites, key=lambda p: (p[1], p[0]))
        else:
            ordered = sorted(sites, key=lambda p: (p[0], p[1]))
        # Wait: for roughly square regions of size >= 9, a 3-way T-split (cut off 1/3 along one axis,
        # then cut the remaining 2/3 in half along the perpendicular axis) has SMALLER perimeter than 3 parallel strips!
        s1 = (S - 1) // 3
        s2 = (S - 1 - s1) // 2
        s3 = (S - 1) - s1 - s2
        if S >= 7 and min(span_r, span_c) >= 2:
            # T-split: group 1 = first s1 along longer axis; remaining S - s1 split along perpendicular axis!
            g1 = ordered[:s1]
            rem = ordered[s1:]
            # Pick bridge near the T-junction (between g1 and the split of rem)
            if span_c >= span_r:
                rem.sort(key=lambda p: (p[0], p[1]))
            else:
                rem.sort(key=lambda p: (p[1], p[0]))
            # Bridge is the element of rem closest to both g1 and the middle of rem
            bridge = rem[s2]
            g2 = rem[:s2]
            g3 = rem[s2 + 1:]
            return bridge, [g1, g2, g3]
        else:
            # Linear 3-way split
            g1 = ordered[:s1]
            bridge = ordered[s1]
            g2 = ordered[s1 + 1 : s1 + 1 + s2]
            g3 = ordered[s1 + 1 + s2 :]
            return bridge, [g1, g2, g3]

    def build_rec(sites: List[Tuple[int, int]]) -> Tuple[int, Tuple[int, int]]:
        """Returns (root_node, spare_leaf_slot=(node, branch))."""
        S = len(sites)
        assert S >= 1
        if S == 1:
            q = next_id[0]; next_id[0] += 1
            u = sites[0][0] * L + sites[0][1]
            maj_to_leaf[(u, 0)] = (q, 0)
            maj_to_leaf[(u, 1)] = (q, 1)
            return q, (q, 2)
        if S == 2:
            q0 = next_id[0]; next_id[0] += 1
            q1 = next_id[0]; next_id[0] += 1
            tree.children[q0][2] = q1
            u0 = sites[0][0] * L + sites[0][1]
            u1 = sites[1][0] * L + sites[1][1]
            maj_to_leaf[(u0, 0)] = (q0, 0)
            maj_to_leaf[(u0, 1)] = (q0, 1)
            maj_to_leaf[(u1, 0)] = (q1, 0)
            maj_to_leaf[(u1, 1)] = (q1, 1)
            return q0, (q1, 2)
        if S == 3:
            # 1 binary node + 2 leaf nodes: 2 sites get wt(N)=1, 1 site gets wt(N)=2!
            # Order sites so middle site is the wt(N)=2 site (adjacent to both!)
            rs = [p[0] for p in sites]
            cs = [p[1] for p in sites]
            if max(cs) - min(cs) >= max(rs) - min(rs):
                ordered = sorted(sites, key=lambda p: (p[1], p[0]))
            else:
                ordered = sorted(sites, key=lambda p: (p[0], p[1]))
            q = next_id[0]; next_id[0] += 1
            c0 = next_id[0]; next_id[0] += 1
            c1 = next_id[0]; next_id[0] += 1
            tree.children[q][0] = c0
            tree.children[q][1] = c1
            u0 = ordered[0][0] * L + ordered[0][1]
            u1 = ordered[1][0] * L + ordered[1][1]
            u2 = ordered[2][0] * L + ordered[2][1]
            maj_to_leaf[(u0, 0)] = (c0, 0)
            maj_to_leaf[(u0, 1)] = (c0, 1)
            maj_to_leaf[(u2, 0)] = (c1, 0)
            maj_to_leaf[(u2, 1)] = (c1, 1)
            maj_to_leaf[(u1, 0)] = (q, 2)
            maj_to_leaf[(u1, 1)] = (c0, 2)
            return q, (c1, 2)

        bridge, groups = split_sites_3way(sites)
        q = next_id[0]; next_id[0] += 1
        spares = []
        for b_idx, grp in enumerate(groups):
            ch, sp = build_rec(grp)
            tree.children[q][b_idx] = ch
            spares.append(sp)
        ub = bridge[0] * L + bridge[1]
        maj_to_leaf[(ub, 0)] = spares[0]
        maj_to_leaf[(ub, 1)] = spares[1]
        return q, spares[2]

    all_sites = [(r, c) for r in range(L) for c in range(L)]
    root, _vacuum = build_rec(all_sites)
    assert next_id[0] == n1
    tree.root = root

    leaf_map = {(node, br): (x, z) for (x, z, node, br) in tree.leaf_paulis()}
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for u in range(n1):
        for k in (0, 1):
            x, z = leaf_map[maj_to_leaf[(u, k)]]
            X1[2 * u + k] = x
            Z1[2 * u + k] = z
    return X1, Z1


def build_2d_ternary_smart_leaves(L: int, mode: str = "t-split") -> Tuple[List[int], List[int]]:
    """
    IMPROVED 3-way 2D spatial ternary tree!
    Key fix over naive bridge placement:
    When a subtree of size S returns a spare leaf, its DEPTH matters!
    In naive build_rec, spares[0] and spares[1] were deep leaves at the bottom of subtrees,
    so placing u_bridge on (spares[0], spares[1]) gave wt(N_{u_bridge}) = 2*height + 1!
    INSTEAD: what if we keep EVERY site's (gamma, gamma') at DISTANCE <= 1 (or on the SAME leaf node)
    by putting a 2-way binary split when needed, OR placing u_bridge on the SHALLOWEST spare leaves,
    OR using a hybrid: top levels 3-way (or 2-way) and pairing spare leaves ONLY at height 1!
    WAIT A SECOND!
    Think about the spare-leaf depth:
    If S=3 returns (q, 2) as its spare leaf (depth 0 from S=3 root!), then:
      - In S=3: u0 on (c0,0),(c0,1) [wt 1]; u1 on (c1,0),(c1,1) [wt 1]; u2 on (c0,2),(c1,2) [wt 3]?
        NO: u2 gets wt 3, while (q,2) is returned at depth 0!
      - Even better: if we do 2-way branching at EVERY node EXCEPT the bottom 2x2 or 3x3 patches,
        then EVERY internal binary node has a depth-0 leaf slot right at that node!
      Let's test BOTH:
        mode="shallow-spare": S=3 returns (q, 2) (depth 0!) as spare!
        mode="quad-4": recursive 2x2 quadtree where each 2x2 block of 4 subblocks uses 3 binary nodes!
    """
    n1 = L * L
    tree = TernaryTree(n1)
    next_id = [0]
    maj_to_leaf: Dict[Tuple[int, int], Tuple[int, int]] = {}

    if mode == "shallow-spare":
        def split_sites_3way(sites: List[Tuple[int, int]]):
            S = len(sites)
            rs = [p[0] for p in sites]
            cs = [p[1] for p in sites]
            span_r = max(rs) - min(rs)
            span_c = max(cs) - min(cs)
            if span_c >= span_r:
                ordered = sorted(sites, key=lambda p: (p[1], p[0]))
            else:
                ordered = sorted(sites, key=lambda p: (p[0], p[1]))
            s1 = (S - 1) // 3
            s2 = (S - 1 - s1) // 2
            if S >= 7 and min(span_r, span_c) >= 2:
                g1 = ordered[:s1]
                rem = ordered[s1:]
                if span_c >= span_r:
                    rem.sort(key=lambda p: (p[0], p[1]))
                else:
                    rem.sort(key=lambda p: (p[1], p[0]))
                bridge = rem[s2]
                g2 = rem[:s2]
                g3 = rem[s2 + 1:]
                return bridge, [g1, g2, g3]
            else:
                g1 = ordered[:s1]
                bridge = ordered[s1]
                g2 = ordered[s1 + 1 : s1 + 1 + s2]
                g3 = ordered[s1 + 1 + s2 :]
                return bridge, [g1, g2, g3]

        def build_rec(sites: List[Tuple[int, int]]) -> Tuple[int, Tuple[int, int], int]:
            """Returns (root_node, spare_leaf_slot, spare_depth_below_root)."""
            S = len(sites)
            if S == 1:
                q = next_id[0]; next_id[0] += 1
                u = sites[0][0] * L + sites[0][1]
                maj_to_leaf[(u, 0)] = (q, 0)
                maj_to_leaf[(u, 1)] = (q, 1)
                return q, (q, 2), 0
            if S == 2:
                # q0 (root) has child q1 on branch 2; return (q0, 0) as depth-0 spare?
                # Wait: then u0 sits on (q0,1) and (q1,2) [wt 2], u1 on (q1,0),(q1,1) [wt 1]
                q0 = next_id[0]; next_id[0] += 1
                q1 = next_id[0]; next_id[0] += 1
                tree.children[q0][2] = q1
                u0 = sites[0][0] * L + sites[0][1]
                u1 = sites[1][0] * L + sites[1][1]
                maj_to_leaf[(u0, 0)] = (q0, 0)
                maj_to_leaf[(u0, 1)] = (q0, 1)
                maj_to_leaf[(u1, 0)] = (q1, 0)
                maj_to_leaf[(u1, 1)] = (q1, 1)
                return q0, (q1, 2), 1
            if S == 3:
                rs = [p[0] for p in sites]
                cs = [p[1] for p in sites]
                if max(cs) - min(cs) >= max(rs) - min(rs):
                    ordered = sorted(sites, key=lambda p: (p[1], p[0]))
                else:
                    ordered = sorted(sites, key=lambda p: (p[0], p[1]))
                q = next_id[0]; next_id[0] += 1
                c0 = next_id[0]; next_id[0] += 1
                c1 = next_id[0]; next_id[0] += 1
                tree.children[q][0] = c0
                tree.children[q][1] = c1
                u0 = ordered[0][0] * L + ordered[0][1]
                u1 = ordered[1][0] * L + ordered[1][1]
                u2 = ordered[2][0] * L + ordered[2][1]
                maj_to_leaf[(u0, 0)] = (c0, 0)
                maj_to_leaf[(u0, 1)] = (c0, 1)
                maj_to_leaf[(u2, 0)] = (c1, 0)
                maj_to_leaf[(u2, 1)] = (c1, 1)
                maj_to_leaf[(u1, 0)] = (c0, 2)
                maj_to_leaf[(u1, 1)] = (c1, 2)
                return q, (q, 2), 0  # SHALLOW spare at depth 0!!

            bridge, groups = split_sites_3way(sites)
            q = next_id[0]; next_id[0] += 1
            spares = []
            for b_idx, grp in enumerate(groups):
                ch, sp, d = build_rec(grp)
                tree.children[q][b_idx] = ch
                spares.append((d + 1, sp))
            # Sort spares by depth: use two shallowest for bridge, or keep shallowest to return?
            spares.sort(key=lambda t: t[0])
            ub = bridge[0] * L + bridge[1]
            # Use two deepest for bridge? No, bridge has 4 hopping + 4 onsite = 8 weight multiplier!
            # Keep shallowest for parent ONLY if parent will use it soon; actually pair two shallowest for bridge!
            maj_to_leaf[(ub, 0)] = spares[0][1]
            maj_to_leaf[(ub, 1)] = spares[1][1]
            return q, spares[2][1], spares[2][0]

        all_sites = [(r, c) for r in range(L) for c in range(L)]
        root, _vac, _d = build_rec(all_sites)
        assert next_id[0] == n1
        tree.root = root

    elif mode == "binary-bottom-paired":
        # Binary-branching 2D k-d tree where EVERY internal node is binary (1 free leaf),
        # and at the bottom each 2x2 block of 4 sites uses 4 qubits:
        #   q_top (binary: left, right, free_leaf)
        #   left = leaf (3 leaves), right = leaf (3 leaves)... wait 2x2 has 4 sites -> 4 qubits!
        # Let's build a clean recursive 2x2 quadtree (for L power of 2):
        # At leaf 2x2 (4 qubits):
        #   4 qubits, 9 leaves -> 4 sites (8 leaves) + 1 spare leaf!
        #   How to wire 4 qubits for a 2x2 plaquette with 1 depth-0 spare leaf?
        #   Star: root p -> c0, c1, c2 (3 leaf nodes, 9 leaves).
        #     u0 on (c0,0),(c0,1) [wt 1]
        #     u1 on (c1,0),(c1,1) [wt 1]
        #     u2 on (c2,0),(c2,1) [wt 1]
        #     u3 on (c0,2),(c1,2) [wt 3]
        #     spare = (c2,2) [depth 1]
        #   OR 2-level binary on 4 qubits:
        #     p -> (c0, c1, leaf_p), c0 -> (c2, leaf_c0a, leaf_c0b)
        #     c1 has 3 leaves, c2 has 3 leaves, c0 has 2 leaves, p has 1 leaf = 9 leaves!
        #     u0 on (c0,1),(c0,2) [wt 1]; u1 on (c2,0),(c2,1) [wt 1]; u2 on (c1,0),(c1,1) [wt 1];
        #     u3 on (c2,2),(c1,2) [wt 4]? No: u3 on (p,2),(c1,2) [wt 2] and spare = (c2,2) OR spare = (p,2) [depth 0]!
        # Now to combine FOUR S-qubit subtrees (each returning 1 spare leaf) into a 4S-qubit tree?
        # Wait: 4 subtrees ALREADY use 4S qubits! We have NO extra qubits left to be the parent!
        # That's why in a recursive partition, 1 site (or 3 sites for a 4-way quad!) must donate its qubit to the parent!
        raise NotImplementedError

    leaf_map = {(node, br): (x, z) for (x, z, node, br) in tree.leaf_paulis()}
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for u in range(n1):
        for k in (0, 1):
            x, z = leaf_map[maj_to_leaf[(u, k)]]
            X1[2 * u + k] = x
            Z1[2 * u + k] = z
    return X1, Z1


def build_2d_hilbert_paired_tree(L: int) -> Tuple[List[int], List[int]]:
    """
    Build a balanced ternary tree on n1 = L^2 qubits, then assign the 2*n1 Majoranas
    along the 2D Hilbert curve in DFS leaf order!
    Crucial property: in DFS order, consecutive leaves have SMALL tree distance (LCA is low),
    AND consecutive sites along the Hilbert curve are spatially adjacent in 2D!
    Even better: pair (gamma_u, gamma'_u) on consecutive DFS leaves!
    """
    n1 = L * L
    tree = TernaryTree(n1)
    # Build a complete balanced ternary tree (BFS node allocation)
    for q in range(n1):
        for b in range(3):
            ch = 3 * q + b + 1
            if ch < n1:
                tree.children[q][b] = ch
    leaves = tree.leaf_paulis()  # DFS order!
    assert len(leaves) == 2 * n1 + 1
    order = order_hilbert(L)
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    # Place gamma_u, gamma'_u at leaves[2*idx], leaves[2*idx+1]
    for idx, (r, c) in enumerate(order):
        u = r * L + c
        X1[2 * u + 0], Z1[2 * u + 0] = leaves[2 * idx][0], leaves[2 * idx][1]
        X1[2 * u + 1], Z1[2 * u + 1] = leaves[2 * idx + 1][0], leaves[2 * idx + 1][1]
    return X1, Z1


def build_2d_hilbert_binary_tree(L: int) -> Tuple[List[int], List[int]]:
    """
    Complete binary-branching ternary tree (every internal node has 2 children + 1 leaf at middle branch),
    with leaves visited in IN-ORDER DFS and assigned along the 2D Hilbert curve!
    """
    n1 = L * L
    tree = TernaryTree(n1)
    # Build balanced binary tree on n1 nodes: child 0 = 2q+1, child 2 = 2q+2, branch 1 = leaf!
    for q in range(n1):
        c0 = 2 * q + 1
        c2 = 2 * q + 2
        if c0 < n1:
            tree.children[q][0] = c0
        if c2 < n1:
            tree.children[q][2] = c2
    leaves = tree.leaf_paulis()  # In-order DFS!
    assert len(leaves) == 2 * n1 + 1
    order = order_hilbert(L)
    X1 = [0] * (2 * n1)
    Z1 = [0] * (2 * n1)
    for idx, (r, c) in enumerate(order):
        u = r * L + c
        X1[2 * u + 0], Z1[2 * u + 0] = leaves[2 * idx][0], leaves[2 * idx][1]
        X1[2 * u + 1], Z1[2 * u + 1] = leaves[2 * idx + 1][0], leaves[2 * idx + 1][1]
    return X1, Z1


def build_2d_patch_tree(L: int, patch: int = 2) -> Tuple[List[int], List[int]]:
    """
    2D Patch-Hierarchical Ternary Tree:
    Partition LxL into (L/patch)x(L/patch) patches.
    Inside each patch, use a compact local tree (or 4-site star/binary tree for 2x2).
    Connect patches via a balanced ternary tree in Hilbert order of patches!
    Actually even simpler: build a balanced ternary tree on n1 qubits,
    but ensure EVERY 2x2 patch (or Hilbert-consecutive sites) aligns with leaf-node siblings!
    Here: test placing the unused vacuum leaf at the optimal position (0..2*n1) in a balanced ternary tree!
    """
    n1 = L * L
    tree = TernaryTree(n1)
    for q in range(n1):
        for b in range(3):
            ch = 3 * q + b + 1
            if ch < n1:
                tree.children[q][b] = ch
    leaves = tree.leaf_paulis()
    order = order_hilbert(L)

    # Smart pairing: group leaves by parent node!
    # Every leaf node with 3 leaves can hold 1 complete site (2 leaves) + 1 half-site.
    # Better: shift vacuum position to maximize paired leaves!
    best_cost = 10**18
    best_XZ = None
    for vac in (0, n1, 2 * n1):
        used = [leaves[i] for i in range(2 * n1 + 1) if i != vac]
        X1 = [0] * (2 * n1)
        Z1 = [0] * (2 * n1)
        for idx, (r, c) in enumerate(order):
            u = r * L + c
            X1[2 * u + 0], Z1[2 * u + 0] = used[2 * idx][0], used[2 * idx][1]
            X1[2 * u + 1], Z1[2 * u + 1] = used[2 * idx + 1][0], used[2 * idx + 1][1]
        X, Z = spin_separated_lift(X1, Z1, L)
        c = eval_cost_breakdown(X, Z, L)["total"]
        if c < best_cost:
            best_cost = c
            best_XZ = (X1, Z1)
    return best_XZ


def main():
    for L in (4, 8, 16):
        print(f"\n================ L = {L} (n={2*L*L} qubits, K={8*L*(L-1)+3*L*L} terms) ================")
        methods = [
            ("JW row-major", lambda: jw_from_order(L, order_row_major(L))),
            ("JW snake", lambda: jw_from_order(L, order_snake(L))),
            ("JW diagonal", lambda: jw_from_order(L, order_diagonal(L))),
            ("JW Hilbert", lambda: jw_from_order(L, order_hilbert(L))),
            ("JW Morton", lambda: jw_from_order(L, order_morton(L))),
            ("BK Fenwick row", lambda: bk_fenwick_from_order(L, order_row_major(L))),
            ("BK Fenwick snake", lambda: bk_fenwick_from_order(L, order_snake(L))),
            ("BK Fenwick Hilbert", lambda: bk_fenwick_from_order(L, order_hilbert(L))),
            ("BK Fenwick Morton", lambda: bk_fenwick_from_order(L, order_morton(L))),
            ("2D Binary Spatial Tree", lambda: build_2d_binary_spatial_tree(L)),
            ("2D 3-Way Spatial Tree", lambda: build_2d_ternary_spatial_tree(L)),
            ("2D 3-Way Shallow-Spare", lambda: build_2d_ternary_smart_leaves(L, "shallow-spare")),
            ("Hilbert Balanced Ternary", lambda: build_2d_hilbert_paired_tree(L)),
            ("Hilbert Balanced Binary", lambda: build_2d_hilbert_binary_tree(L)),
            ("Hilbert Ternary BestVac", lambda: build_2d_patch_tree(L)),
        ]
        for name, fn in methods:
            X1, Z1 = fn()
            X, Z = spin_separated_lift(X1, Z1, L)
            ok = verify_majoranas(X1, Z1, L * L)
            bd = eval_cost_breakdown(X, Z, L)
            avg = bd["total"] / (8 * L * (L - 1) + 3 * L * L)
            avg_hop = bd["hop"] / (8 * L * (L - 1))
            print(f"  {name:26s} | ok={str(ok):5s} | TOTAL={bd['total']:6d} | hop={bd['hop']:5d} (avg {avg_hop:.3f}) | num={bd['num']:4d} | hub={bd['hub']:4d} | avg={avg:.3f}")


if __name__ == "__main__":
    main()
