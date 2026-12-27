#!/usr/bin/env python3
"""
Independent zero-shared-code verifier for multicolor C_6-free edge-colorings
of complete graphs K_N (Erdos Problem #555: R_k(C_6) >= N + 1).

Design invariants:
- Pure Python 3 standard library only, zero shared code with the C++ solver.
- Strictly zero `assert` statements (safe under `python3 -O VERIFY.py`).
- Exhaustively checks every color class for any simple 6-cycle using an
  independent depth-6 canonical DFS (starting at the minimum vertex of each
  candidate 6-cycle) AND cross-checks every symmetry, diagonal, range, and
  color-count invariant.
"""

import glob
import os
import sys
import time


def parse_coloring(path):
    """Parse a whitespace-separated N x N coloring matrix from path."""
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(tok) for tok in line.split()])

    n = len(rows)
    if n < 6:
        raise ValueError(f"{path}: matrix order N={n} is too small")

    for i, row in enumerate(rows):
        if len(row) != n:
            raise ValueError(f"{path}: row {i} has length {len(row)}, expected {n}")

    colors = set()
    for i in range(n):
        if rows[i][i] != -1:
            raise ValueError(f"{path}: diagonal ({i},{i}) is {rows[i][i]}, expected -1")
        for j in range(i + 1, n):
            c_ij = rows[i][j]
            c_ji = rows[j][i]
            if c_ij != c_ji:
                raise ValueError(
                    f"{path}: asymmetric coloring at ({i},{j}): {c_ij} != {c_ji}"
                )
            if c_ij < 0:
                raise ValueError(f"{path}: negative color {c_ij} at edge ({i},{j})")
            colors.add(c_ij)

    k = max(colors) + 1
    expected_colors = set(range(k))
    if colors != expected_colors:
        raise ValueError(
            f"{path}: colors used {sorted(colors)} do not form 0..{k - 1}"
        )

    return n, k, rows


def has_c6_dfs(adj, n):
    """
    Exhaustively test whether undirected simple graph `adj` contains a 6-cycle.
    Every simple 6-cycle has a unique minimum vertex v0 and an orientation with
    v1 < v5. Checking all simple 5-edge paths v0-v1-v2-v3-v4-v5 with v_i > v0
    and v1 < v5 and (v5, v0) in E visits every distinct 6-cycle exactly once.
    """
    for v0 in range(n - 5):
        n0 = [u for u in adj[v0] if u > v0]
        if len(n0) < 2:
            continue
        n0_set = set(n0)
        for v1 in n0:
            for v2 in adj[v1]:
                if v2 <= v0 or v2 == v1:
                    continue
                for v3 in adj[v2]:
                    if v3 <= v0 or v3 == v1 or v3 == v2:
                        continue
                    for v4 in adj[v3]:
                        if v4 <= v0 or v4 == v1 or v4 == v2 or v4 == v3:
                            continue
                        for v5 in adj[v4]:
                            if (
                                v5 > v1
                                and v5 in n0_set
                                and v5 != v2
                                and v5 != v3
                                and v5 != v4
                            ):
                                return (v0, v1, v2, v3, v4, v5)
    return None


def verify_witness(path):
    """Verify a single witness file and return summary stats."""
    t0 = time.perf_counter()
    n, k, mat = parse_coloring(path)

    edge_counts = [0] * k
    max_degrees = [0] * k
    for c in range(k):
        adj = [[] for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if mat[i][j] == c:
                    adj[i].append(j)
                    adj[j].append(i)
                    edge_counts[c] += 1
        max_degrees[c] = max(len(nb) for nb in adj)
        cyc = has_c6_dfs(adj, n)
        if cyc is not None:
            raise ValueError(
                f"{path}: FAIL - found monochromatic C_6 in color {c}: {cyc}"
            )

    total_edges = sum(edge_counts)
    expected_edges = n * (n - 1) // 2
    if total_edges != expected_edges:
        raise ValueError(
            f"{path}: edge count mismatch {total_edges} != {expected_edges}"
        )

    dt = time.perf_counter() - t0
    return {
        "file": os.path.basename(path),
        "N": n,
        "K": k,
        "bound": f"R_{k}(C_6) >= {n + 1}",
        "edges_per_color": edge_counts,
        "max_deg_per_color": max_degrees,
        "elapsed_s": dt,
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    if len(sys.argv) > 1:
        paths = sys.argv[1:]
    else:
        paths = sorted(glob.glob(os.path.join(script_dir, "witnesses", "witness_*.txt")))

    if not paths:
        sys.stderr.write("ERROR: no witness files found.\n")
        return 2

    results = []
    for path in paths:
        res = verify_witness(path)
        results.append(res)
        print(
            f"PASS  {res['file']:24s}  N={res['N']:2d}  K={res['K']:2d}  "
            f"{res['bound']:16s}  edges={res['edges_per_color']}  "
            f"({res['elapsed_s']:.3f}s)"
        )

    print(f"\nALL {len(results)} WITNESSES VERIFIED: 0 MONOCHROMATIC C_6 CYCLES.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
