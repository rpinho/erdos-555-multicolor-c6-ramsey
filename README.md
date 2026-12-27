# Erdős Problem #555: Seven Explicit Multicolor Ramsey Lower Bounds for $C_6$ ($6 \le k \le 12$)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25676789.svg)](https://doi.org/10.5281/zenodo.25676789)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Explicit, independently verified $k$-edge-colorings of complete graphs $K_N$ avoiding monochromatic 6-cycles ($C_6$) for every $k \in \{6, 7, 8, 9, 10, 11, 12\}$, establishing seven finite lower bounds on the multicolor even-cycle Ramsey numbers $R_k(C_6)$ ([Erdős Problem #555](https://www.erdosproblems.com/555)) that exceed all prior lower bounds known to us in Radziszowski's Dynamic Survey DS1 (Revision #18, April 2026) and public December 2026 preprints.

## Summary of Verified Bounds

Let $R_k(C_6)$ denote the least integer $m$ such that every $k$-edge-coloring of the complete graph $K_m$ contains a monochromatic cycle of length $6$. Each witness below is an explicit symmetric $N \times N$ color matrix with entries in $\{0, \dots, k-1\}$ (and $-1$ on the diagonal) containing **zero** monochromatic $C_6$ subgraphs, proving $R_k(C_6) \ge N + 1$.

| Colors $k$ | Sun-Yang-Xu-Li (2006) $4k-2$ | Ivaj1 (Dec 2026) $4k-1$ | 2-Vtx Ext. of $R_5(C_6)=26$ / Denniston | **Certified Bound (This Work)** | Gain over Listed Baselines | Witness File |
|---:|---:|---:|---:|---:|---:|---|
| 6 | 22 | 23 | 28 | **$R_6(C_6) \ge 29$** | **+1** (+7 vs. DS1 general) | `witnesses/witness_R6C6_N28.txt` |
| 7 | 26 | 27 | 30 | **$R_7(C_6) \ge 34$** | **+4** (+8 vs. DS1 general) | `witnesses/witness_R7C6_N33.txt` |
| 8 | 30 | 31 | 32 | **$R_8(C_6) \ge 39$** | **+7** (+9 vs. DS1 general) | `witnesses/witness_R8C6_N38.txt` |
| 9 | 34 | 35 | 38 (Denniston, Dec 2026) | **$R_9(C_6) \ge 44$** | **+6** (+10 vs. DS1 general) | `witnesses/witness_R9C6_N43.txt` |
| 10 | 38 | 39 | 40 | **$R_{10}(C_6) \ge 49$** | **+9** (+11 vs. DS1 general) | `witnesses/witness_R10C6_N48.txt` |
| 11 | 42 | 43 | 42 | **$R_{11}(C_6) \ge 55$** | **+12** (+13 vs. DS1 general) | `witnesses/witness_R11C6_N54.txt` |
| 12 | 46 | 47 | 44 | **$R_{12}(C_6) \ge 60$** | **+13** (+14 vs. DS1 general) | `witnesses/witness_R12C6_N59.txt` |

### Literature Context and Scope

- **Open problem status:** Erdős Problem #555 asks to determine $R_k(C_{2n})$. This work is a finite computational partial result; the general problem remains open.
- **Radziszowski Dynamic Survey DS1 ([Revision #18, April 24, 2026](https://doi.org/10.37236/21), Section 6.3.2 & Table XIII):** Records $R_3(C_6) = 12$, $18 \le R_4(C_6) \le 20$ (with $R_4(C_6) \le 19$ claimed in a Dec 2026 preprint, [`nik190799/math-proofs`](https://github.com/nik190799/math-proofs)), and $R_5(C_6) = 26$ (Sun, Yang, Jiang, Lin, Shi, *Ars Combinatoria* 84, 2007; Sun, Yang, Wang, *Utilitas Mathematica* 76, 2008). Entries for $k = 6$ are blank in Table XIII and rows for $k \ge 7$ are absent.
- **General linear and affine-plane lower bounds:** Sun, Yang, Xu, Li (*Graphs and Combinatorics* 22, 2006) proved $R_k(C_{2m}) \ge 2(k-1)(m-1) + 2$, giving $4k - 2$ for $C_6$. Two public December 2026 repositories improved the linear baseline to $4k - 1$ ([`Ivaj1/erdos-555-even-cycles`](https://github.com/Ivaj1/erdos-555-even-cycles)) and obtained $R_9(C_6) \ge 38$ via Denniston maximal arcs in affine planes ([`rolottr/erdos-555-denniston-even-cycles`](https://github.com/rolottr/erdos-555-denniston-even-cycles)). Adding two vertices and coloring every edge incident to either new vertex (including the edge between them) with a fresh color yields the elementary step $R_k(C_6) \ge R_{k-1}(C_6) + 2$ (a graph with a vertex cover of size $2$ cannot contain $C_6$), which lifts $R_5(C_6) = 26$ to $28, 30, 32$ for $k = 6, 7, 8$ and lifts $R_9(C_6) \ge 38$ to $40$ for $k = 10$.
- **Superlinear asymptotic bounds:** Li and Lih (*European Journal of Combinatorics* 30, 2009, 114-118) proved $R_k(C_6) = \Theta(k^{3/2})$. An unrefereed December 2026 preprint ([`nik190799/math-proofs`](https://github.com/nik190799/math-proofs)) reports the asymptotic lower-bound constant $(8/9 - o(1)) k^{3/2}$ for large $k$ without explicit finite thresholds. Even if evaluated directly at $k \in \{6, \dots, 12\}$, $(8/9) k^{3/2}$ ranges from $13.1$ to $37.0$, below all seven explicit finite witnesses here.
- **Scale of the explicit bounds:** At $k = 11$ and $k = 12$, the certified lower bounds reach $5k$ ($R_{11}(C_6) \ge 55$ and $R_{12}(C_6) \ge 60$), exceeding the $4k + O(1)$ linear baselines by $+12$ and $+13$ respectively.

## Method

We use a multi-threaded C++20 64-bit bitset simulated annealing local search (`src/rk_c6_search.cpp`) that minimizes the exact count of monochromatic $C_6$ subgraphs across all $k$ color classes via exact incremental edge-recoloring deltas (`count_c6_edge`). When the global violation count drops to $\le 20$, the search focuses proposals on edges actively participating in remaining monochromatic 6-cycles, driving the violation count cleanly to zero.

## Independent Verification

A standalone, zero-shared-code pure-Python verifier (`VERIFY.py`, standard library only, zero `assert` statements so it runs identically under `python3 -O`) checks every witness from scratch:

1. Parses the $N \times N$ integer matrix, verifying symmetry ($c_{ij} = c_{ji}$), diagonal $-1$, and valid colors $\{0, \dots, k-1\}$ covering all $\binom{N}{2}$ edges.
2. For each color class $c \in \{0, \dots, k-1\}$, builds an adjacency list and runs an exhaustive canonical depth-6 DFS (anchoring each candidate cycle at its minimum vertex $v_0$ with orientation $v_1 < v_5$) to verify that **zero** monochromatic $C_6$ cycles exist.

```bash
python3 -O VERIFY.py
```

Expected output (completes in under a second on a modern desktop CPU):

```text
PASS  witness_R10C6_N48.txt     N=48  K=10  R_10(C_6) >= 49   ...
PASS  witness_R11C6_N54.txt     N=54  K=11  R_11(C_6) >= 55   ...
PASS  witness_R12C6_N59.txt     N=59  K=12  R_12(C_6) >= 60   ...
PASS  witness_R6C6_N28.txt      N=28  K= 6  R_6(C_6) >= 29    ...
PASS  witness_R7C6_N33.txt      N=33  K= 7  R_7(C_6) >= 34    ...
PASS  witness_R8C6_N38.txt      N=38  K= 8  R_8(C_6) >= 39    ...
PASS  witness_R9C6_N43.txt      N=43  K= 9  R_9(C_6) >= 44    ...

ALL 7 WITNESSES VERIFIED: 0 MONOCHROMATIC C_6 CYCLES.
```

## Reproducing the Search

```bash
clang++ -O3 -std=c++20 -march=native -pthread src/rk_c6_search.cpp -o rk_c6_search
./rk_c6_search -N 28 -K 6 -t 16 -s 60 -o witness_R6C6_N28.txt
```

## Authorship and AI Disclosure

- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI Disclosure:** The C++20 local-search solver, independent Python verifier, literature cross-check, and documentation were developed with AI assistance and audited by a separate AI referee session (not peer reviewed by a human mathematician). The seven finite lower-bound inequalities $R_k(C_6) \ge N + 1$ rest strictly on the explicit, deterministic witness matrices verified by `VERIFY.py`.
- **License:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`).
