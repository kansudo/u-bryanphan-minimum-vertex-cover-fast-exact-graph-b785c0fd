# Minimum Vertex Cover — Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kansudo/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/kansudo/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An exact minimum-vertex-cover solver for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
one Python 3.13 program (standard library only) reads a batch of up to 64
undirected graphs of up to 40 vertices from `/input/<id>.in` and writes the
exact minimum vertex cover size of each to `/output/<id>.out`. Ranking is
by least CPU time among entries that pass every hidden case, so the solver
is built for speed as well as exactness.

## How it works

The answer is `N` minus the size of a maximum independent set. Per
connected component, after leaf and isolated-vertex reductions:

- **Bipartite components** are solved by König's theorem — minimum vertex
  cover equals maximum matching, found with augmenting paths.
- **Other components** use a Tomita-style branch and bound for a maximum
  clique in the complement graph, with greedy-colouring bounds over
  Python-int bitmasks and a degree-ordered greedy independent set as the
  initial bound. A root colouring that already meets the greedy bound
  finishes the component with no search at all.
- **Sparse cores** (average degree at most 7) are first relabelled in
  degeneracy order of the complement graph, which tightens the colouring
  bound and shrinks the search tree substantially on sparse regular
  graphs, the hardest shape in the kit's practice test.

Parsing is a single C-level split of the input; adjacency is kept as
bitmasks, so duplicate and reversed edge lines collapse naturally.

## Verification

- All 3 public examples (including the 38-graph practice test of random
  regular graphs) match the reference outputs.
- 410 small and structured cases (random graphs up to 15 vertices at
  several densities, duplicate/reversed edges, empty and complete graphs,
  a duplicated K40, K20,20) match a brute-force oracle.
- Generated batches shaped like the hidden tests (random regular, sparse,
  medium and dense random, bipartite/forest, planted covers, circulant
  and complement, complete multipartite) were cross-checked against an
  independent branch-and-bound implementation during development.
