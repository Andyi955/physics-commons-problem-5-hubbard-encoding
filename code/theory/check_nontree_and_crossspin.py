#!/usr/bin/env python3
"""
Diagnostic:
1. Check whether the best Clifford encodings on L=4 are ternary trees or GENUINELY NON-TREE!
2. Test whether cross-spin Clifford entanglement strictly beats spin-separated on L=4!
3. Test 2D Spine-and-Branches / Caterpillar & Non-Tree Clifford gadgets on L=8 and L=16!
"""
from __future__ import annotations

from explore_constructions import (
    bk_fenwick_from_order,
    build_2d_hilbert_paired_tree,
    eval_cost_breakdown,
    hamiltonian_terms,
    jw_from_order,
    maj_index,
    order_hilbert,
    order_row_major,
    spin_separated_lift,
)
from test_clifford_and_bounds import CliffordOptimizer


def is_ternary_tree(strings, qubits):
    if len(strings) <= 1:
        return True
    for q in qubits:
        if all(((x | z) >> q) & 1 for x, z in strings):
            groups = {1: [], 2: [], 3: []}
            for x, z in strings:
                p = ((x >> q) & 1) | (((z >> q) & 1) << 1)
                groups[p].append((x & ~(1 << q), z & ~(1 << q)))
            sups = []
            for p in (1, 2, 3):
                s = 0
                for x, z in groups[p]:
                    s |= x | z
                sups.append(s)
            if (sups[0] & sups[1]) == 0 and (sups[0] & sups[2]) == 0 and (sups[1] & sups[2]) == 0:
                ok = True
                for p, s in zip((1, 2, 3), sups):
                    sub_q = [qq for qq in qubits if (s >> qq) & 1]
                    if not is_ternary_tree(groups[p], sub_q):
                        ok = False
                        break
                if ok:
                    return True
    return False


def main():
    L = 4
    n1 = L * L
    mask0 = (1 << n1) - 1
    terms = hamiltonian_terms(L)

    X1, Z1 = jw_from_order(L, order_row_major(L))
    X0, Z0 = spin_separated_lift(X1, Z1, L)
    opt = CliffordOptimizer(X0, Z0, L)
    c, X, Z = opt.full_ils(allow_cross_spin=False, n_restarts=50, seed=777)
    s0 = [(X[maj_index(L, r, c_, 0, k)], Z[maj_index(L, r, c_, 0, k)]) for r in range(L) for c_ in range(L) for k in (0, 1)]
    print(f"JW-start spin-sep best: cost={c}, bd={eval_cost_breakdown(X, Z, L)}, is_ternary_tree(s0)={is_ternary_tree(s0, list(range(n1)))}")

    for seed in range(10):
        cross = seed >= 5
        if seed % 3 == 0:
            X1b, Z1b = bk_fenwick_from_order(L, order_hilbert(L))
            src = "BK-Hilb"
        elif seed % 3 == 1:
            X1b, Z1b = build_2d_hilbert_paired_tree(L)
            src = "Tern-Hilb"
        else:
            X1b, Z1b = jw_from_order(L, order_row_major(L))
            src = "JW"
        Xb, Zb = spin_separated_lift(X1b, Z1b, L)
        o = CliffordOptimizer(Xb, Zb, L)
        cc, Xr, Zr = o.full_ils(allow_cross_spin=cross, n_restarts=20, seed=1000 + seed)
        bd = eval_cost_breakdown(Xr, Zr, L)
        if not cross:
            sr = [(Xr[maj_index(L, r, c_, 0, k)], Zr[maj_index(L, r, c_, 0, k)]) for r in range(L) for c_ in range(L) for k in (0, 1)]
            is_t = str(is_ternary_tree(sr, list(range(n1))))
        else:
            is_t = "N/A"
        cross_2b = sum(
            1 for t in terms if len(t) == 2
            and (((Xr[t[0]] ^ Xr[t[1]]) | (Zr[t[0]] ^ Zr[t[1]])) & mask0)
            and (((Xr[t[0]] ^ Xr[t[1]]) | (Zr[t[0]] ^ Zr[t[1]])) >> n1)
        )
        print(f"  seed={seed} {src:9s} cross={str(cross):5s} | cost={cc:3d} (hop={bd['hop']:3d}, num={bd['num']:2d}, hub={bd['hub']:2d}) | is_tree={is_t:5s} | cross_2b={cross_2b}")


if __name__ == "__main__":
    main()
