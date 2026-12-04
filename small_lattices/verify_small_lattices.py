#!/usr/bin/env python3
"""
Self-contained stdlib-only verifier for the attaining small-lattice
spin-separated ternary-tree Majorana mappings (L = 2, 3, 4).

Checks for each (L, expected_cost) in [(2, 56), (3, 180), (4, 384)]:
  1. Exact Problem 5 ASCII format: 4*L^2 non-empty Pauli strings of length 2*L^2
     over {I, X, Y, Z}, indexed by m = ((r * L + c) * 2 + s) * 2 + k.
  2. Non-identity of every Majorana operator.
  3. Pairwise anticommutation of all 4*L^2 Majorana operators.
  4. Full F_2-symplectic rank 2n = 4*L^2 (linear independence in F_2^(2n)).
  5. Spin-separated ternary-tree structure on disjoint qubit blocks Q_0, Q_1
     (with spin-1 Majoranas lifted via the total spin-0 parity P_{spin0}).
  6. Exact open-2D spinful Fermi-Hubbard total Pauli weight matching the
     exact 4-corner laminar-DP lower bounds (56, 180, 384).
"""
from __future__ import annotations

import pathlib
import sys
from typing import List, Tuple


def maj_index(L: int, r: int, c: int, s: int, k: int) -> int:
    return ((r * L + c) * 2 + s) * 2 + k


def parse_majoranas(path: pathlib.Path, L: int) -> Tuple[List[int], List[int]]:
    n_qubits = 2 * L * L
    n_majs = 4 * L * L
    xs: List[int] = []
    zs: List[int] = []
    text = path.read_text(encoding="ascii")
    for lineno, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line[0] in "+-":
            line = line[1:]
        if len(line) != n_qubits:
            raise ValueError(
                f"{path.name}:{lineno}: length {len(line)} != expected {n_qubits}"
            )
        x = 0
        z = 0
        for q, ch in enumerate(line):
            bit = 1 << q
            if ch == "I":
                continue
            elif ch == "X":
                x |= bit
            elif ch == "Z":
                z |= bit
            elif ch == "Y":
                x |= bit
                z |= bit
            else:
                raise ValueError(f"{path.name}:{lineno}: invalid Pauli char {ch!r}")
        xs.append(x)
        zs.append(z)
    if len(xs) != n_majs:
        raise ValueError(
            f"{path.name}: found {len(xs)} Majorana lines, expected {n_majs}"
        )
    return xs, zs


def check_valid_majoranas(xs: List[int], zs: List[int], n_qubits: int) -> None:
    n_majs = len(xs)
    assert n_majs == 2 * n_qubits

    # 1. Non-identity
    for i in range(n_majs):
        if (xs[i] | zs[i]) == 0:
            raise AssertionError(f"Majorana {i} is identity")

    # 2. Pairwise anticommutation
    for i in range(n_majs):
        xi, zi = xs[i], zs[i]
        for j in range(i + 1, n_majs):
            symp = ((xi & zs[j]) ^ (zi & xs[j])).bit_count() & 1
            if symp != 1:
                raise AssertionError(f"Majoranas {i} and {j} commute")

    # 3. Full F_2-symplectic rank 2n via Gaussian elimination
    pivots = {}
    for i in range(n_majs):
        v = xs[i] | (zs[i] << n_qubits)
        while v:
            lead = v.bit_length() - 1
            if lead in pivots:
                v ^= pivots[lead]
            else:
                pivots[lead] = v
                break
        else:
            raise AssertionError(f"Majorana {i} is linearly dependent (rank < {n_majs})")
    if len(pivots) != n_majs:
        raise AssertionError(f"F_2 rank {len(pivots)} != expected {n_majs}")


def is_ternary_tree(strings: List[Tuple[int, int]], qubits: List[int]) -> bool:
    """Return True iff `strings` are leaves of a ternary tree on `qubits`."""
    if len(strings) <= 1:
        return True
    for q in qubits:
        bit = 1 << q
        if all(((x | z) & bit) != 0 for x, z in strings):
            groups = {1: [], 2: [], 3: []}
            sups = {1: 0, 2: 0, 3: 0}
            for x, z in strings:
                p = ((x >> q) & 1) | (((z >> q) & 1) << 1)
                nx = x & ~bit
                nz = z & ~bit
                groups[p].append((nx, nz))
                sups[p] |= nx | nz
            if (
                (sups[1] & sups[2]) == 0
                and (sups[1] & sups[3]) == 0
                and (sups[2] & sups[3]) == 0
            ):
                if all(
                    is_ternary_tree(
                        groups[p], [qq for qq in qubits if (sups[p] >> qq) & 1]
                    )
                    for p in (1, 2, 3)
                ):
                    return True
    return False


def check_spin_separated_ternary_tree(
    xs: List[int], zs: List[int], L: int
) -> Tuple[int, int]:
    """Verify spin-separated ternary-tree structure and return (D_spin0, D_spin1)."""
    n1 = L * L
    n_qubits = 2 * n1

    # Detect Q_0 = qubits touched by spin-0 Majoranas
    s0_support = 0
    s0_majs: List[Tuple[int, int]] = []
    px0 = 0
    pz0 = 0
    for r in range(L):
        for c in range(L):
            for k in (0, 1):
                m = maj_index(L, r, c, 0, k)
                s0_support |= xs[m] | zs[m]
                s0_majs.append((xs[m], zs[m]))
                px0 ^= xs[m]
                pz0 ^= zs[m]

    q0 = [q for q in range(n_qubits) if (s0_support >> q) & 1]
    if len(q0) != n1:
        raise AssertionError(
            f"Spin-0 touches {len(q0)} qubits, expected {n1} for spin-separated mapping"
        )
    q1 = [q for q in range(n_qubits) if not ((s0_support >> q) & 1)]
    assert len(q1) == n1
    mask0 = s0_support
    mask1 = ((1 << n_qubits) - 1) ^ mask0

    # Verify spin-1 Majoranas act as P_{spin0} on Q_0 and exclusively within Q_1 otherwise
    s1_majs: List[Tuple[int, int]] = []
    for r in range(L):
        for c in range(L):
            for k in (0, 1):
                m = maj_index(L, r, c, 1, k)
                if (xs[m] & mask0) != px0 or (zs[m] & mask0) != pz0:
                    raise AssertionError(
                        f"Spin-1 Majorana {m} does not match P_spin0 on Q_0"
                    )
                s1_majs.append((xs[m] & mask1, zs[m] & mask1))

    if not is_ternary_tree(s0_majs, q0):
        raise AssertionError("Spin-0 sector is NOT a ternary tree")
    if not is_ternary_tree(s1_majs, q1):
        raise AssertionError("Spin-1 sector is NOT a ternary tree")

    d0 = max((x | z).bit_count() for x, z in s0_majs)
    d1 = max((x | z).bit_count() for x, z in s1_majs)
    return d0, d1


def eval_hubbard_cost(xs: List[int], zs: List[int], L: int) -> dict:
    hop = 0
    num = 0
    hub = 0
    wt1_s0 = 0
    wt1_s1 = 0
    n_hop_terms = 0
    max_hop = 0

    for r in range(L):
        for c in range(L):
            for r2, c2 in ((r, c + 1), (r + 1, c)):
                if r2 < L and c2 < L:
                    for s in (0, 1):
                        for (k1, k2) in ((0, 1), (1, 0)):
                            m1 = maj_index(L, r, c, s, k1)
                            m2 = maj_index(L, r2, c2, s, k2)
                            wt = ((xs[m1] ^ xs[m2]) | (zs[m1] ^ zs[m2])).bit_count()
                            hop += wt
                            n_hop_terms += 1
                            if wt > max_hop:
                                max_hop = wt

            m00 = maj_index(L, r, c, 0, 0)
            m01 = maj_index(L, r, c, 0, 1)
            m10 = maj_index(L, r, c, 1, 0)
            m11 = maj_index(L, r, c, 1, 1)

            x0 = xs[m00] ^ xs[m01]
            z0 = zs[m00] ^ zs[m01]
            w0 = (x0 | z0).bit_count()

            x1 = xs[m10] ^ xs[m11]
            z1 = zs[m10] ^ zs[m11]
            w1 = (x1 | z1).bit_count()

            wh = ((x0 ^ x1) | (z0 ^ z1)).bit_count()
            num += w0 + w1
            hub += wh
            if w0 == 1:
                wt1_s0 += 1
            if w1 == 1:
                wt1_s1 += 1

    return {
        "total": hop + num + hub,
        "hop": hop,
        "num": num,
        "hub": hub,
        "n_terms": n_hop_terms + 3 * L * L,
        "wt1_s0": wt1_s0,
        "wt1_s1": wt1_s1,
        "max_hop": max_hop,
    }


def main() -> int:
    base_dir = (
        pathlib.Path(sys.argv[1])
        if len(sys.argv) > 1
        else pathlib.Path(__file__).resolve().parent
    )
    targets = [(2, 56), (3, 180), (4, 384)]
    print(f"Verifying attaining small-lattice mappings in {base_dir}:")
    for L, expected in targets:
        path = base_dir / f"majoranas_L{L}.txt"
        if not path.is_file():
            raise FileNotFoundError(f"Missing witness file: {path}")
        xs, zs = parse_majoranas(path, L)
        check_valid_majoranas(xs, zs, 2 * L * L)
        d0, d1 = check_spin_separated_ternary_tree(xs, zs, L)
        bd = eval_hubbard_cost(xs, zs, L)
        if bd["total"] != expected:
            raise AssertionError(
                f"L={L}: got total cost {bd['total']}, expected {expected}"
            )
        n1 = L * L
        num_s0 = bd["num"] // 2
        thm4_rhs = 2 * n1 - d0
        print(
            f"  [PASS] L={L} ({path.name}): n={2*n1:2d} qubits, K={bd['n_terms']:3d} terms, "
            f"cost={bd['total']:3d} (hop={bd['hop']:3d}, num={bd['num']:2d}, hub={bd['hub']:2d}), "
            f"spin-sep ternary tree=True, wt1_num={bd['wt1_s0']}/{n1}, D={d0} "
            f"(num_0={num_s0}, 2n_1-D={thm4_rhs})"
        )
    print("ALL SMALL-LATTICE WITNESSES VERIFIED (L = 2: 56, L = 3: 180, L = 4: 384).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
