[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/canvascn00-crypto/min-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/canvascn00-crypto/min-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of up to 64 graphs (N <= 40), in pure Python (standard library only). Reads `/input/<id>.in`, writes one integer per graph to `/output/<id>.out` (stdin/stdout fallback for local runs).

## Approach

Two exact engines, chosen per connected component by density, with adjacency as Python-int bit masks:

- **Sparse components:** kernelised branch-and-bound — degree-0/1 reductions, triangle forcing, degree-2 folding, branching on a maximum-degree vertex (take it, or take all its neighbours), greedy maximal-matching lower bound, greedy-cover upper bound.
- **Dense components:** maximum clique on the complement graph (= maximum independent set, so cover = N - alpha) with bitset branch-and-bound and greedy colouring bounds; vertices are relabelled by degree so colouring grabs strong vertices first.

Connected components are solved separately and summed, which makes disjoint unions exponentially cheaper.

## Verification

Public examples (including the 38-graph practice pack) match the reference outputs exactly; 900 random small graphs were checked against brute force with no mismatches.
