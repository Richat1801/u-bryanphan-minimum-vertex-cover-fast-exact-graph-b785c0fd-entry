[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Richat1801/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Richat1801/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover size for a batch of up to 64 undirected graphs
(N ≤ 40) in pure Python 3.13, standard library only. Least CPU wins.

## Approach

Minimum vertex cover = active vertices − maximum independent set (MIS),
so the core is a bitmask branch-and-bound MIS search:

- Duplicate/reversed edges collapse naturally into adjacency bitmasks;
  isolated vertices are dropped and connected components solved separately.
- Bipartite components are answered directly by König's theorem
  (cover size = maximum matching size, via Kuhn's algorithm) — this makes
  trees, grids, cubes and crown graphs essentially free.
- Other components use branch and bound over vertex bitmasks with
  degree ≤ 1 reductions (such a vertex is always in some MIS), a greedy
  clique-cover upper bound with early exit, branching on a maximum-degree
  vertex, a min-degree greedy incumbent, and an exact path/cycle finish
  once the remaining maximum degree drops to 2.

## I/O

Reads the only `*.in` file in `$MAKEFUN_INPUT_DIR` (fallback `/input`) and
writes the same-stem `.out` file in `$MAKEFUN_OUTPUT_DIR` (fallback
`/output`): one integer per graph, in input order. Output is deterministic
and byte-identical across runs.

## Local results

- All 3 kit examples match the reference outputs exactly
  (practice test: 38 random regular graphs, ~95 ms/run on the dev VM).
- Verified against brute force on 300 random small graphs.
- Stress batches of 64 graphs (random regular degree 3–13, dense,
  medium, sparse, bipartite, planted-cover, circulant, multipartite,
  trees) each finish in roughly 5–170 ms on the dev VM, far under the
  1.9 s/test cap.

## License

MIT
