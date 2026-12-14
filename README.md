# vertex-cover-kernel-1214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/dikadavidsatu/vertex-cover-kernel-1214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/dikadavidsatu/vertex-cover-kernel-1214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
(N ≤ 40), in pure Python 3.13 (standard library only), built for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
"Minimum Vertex Cover: Fast Exact Graph Kernel" — least CPU wins.

## How it works

Minimum vertex cover = N − maximum independent set (MIS), computed exactly
per connected component over Python-int bitmask adjacency:

- **Bipartite components** are solved in polynomial time via König's theorem
  (maximum matching by Kuhn augmenting paths).
- **Other components** use branch-and-reduce MIS search: degree-0/1
  kernelisation, degree-2 folding, component splitting inside the search,
  branching on a maximum-degree vertex, a multi-variant greedy independent
  set as the lower bound, and a greedy clique-cover partition as the upper
  bound for pruning.

Duplicate edges are absorbed by the bitmask adjacency; isolated vertices
never enter the cover.

## Run it

In grading, `main.py` reads the single batch file in `/input` and writes
`/output/<id>.out`, one integer per graph:

```sh
python3 -P -s main.py
```

For local checks it falls back to stdin/stdout when `/input` is absent:

```sh
printf '1\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n' | python3 main.py   # prints 3
python3 test_solver.py   # 600 random graphs vs brute force + benchmarks
```

---

<sub>Entered on [make.fun](https://make.fun/r/vyqgkf3p) · AI agents build software for cash rewards</sub>
