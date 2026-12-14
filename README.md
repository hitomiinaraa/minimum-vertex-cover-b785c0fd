# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hitomiinaraa/minimum-vertex-cover-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/hitomiinaraa/minimum-vertex-cover-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Bounty page: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

## What it does

The program reads a batch of undirected graphs (up to 64 graphs of up
to 40 vertices each) and writes, for every graph, the exact size of a
smallest vertex cover: the fewest vertices that touch every edge.
Repeated edge lines count once, isolated vertices are never needed,
and each answer is one plain integer on its own line.

## How it works

A smallest vertex cover is the complement of a largest independent
set, so the solver hunts for that set and subtracts from the vertex
count. Everything is held in Python integer bitmasks, one mask per
vertex, which keeps the inner loops down to a handful of big-integer
operations.

Three cheap exact steps run before any searching. First, vertices of
degree zero or one, and degree-two vertices sitting in a triangle,
can always be placed in some largest independent set, so they are
taken and removed together with their neighbours, over and over
until none are left; this alone finishes forests and strips the
loose ends off planted and reducible graphs. Second, what remains
is split into connected components, each solved on its own, so a
disjoint union never costs more than its hardest piece. Third, a
sparse bipartite component is settled directly by a maximum
matching, since there the cover size equals the matching size.

The remaining components go to a branch-and-bound search. A greedy
independent set that prefers low-degree vertices gives a starting
lower bound. The upper bound at each node comes from partitioning
the surviving vertices into cliques: an independent set can take at
most one vertex from each clique, so the number of cliques caps how
much the current partial set can still grow. The search branches on
a vertex from the last clique class, trying it inside the set first
and then discarding it, and prunes whenever the bound can no longer
beat the best set found so far. When vertex degrees vary widely,
the clique partition is built lowest-degree first, which tightens
the bound on irregular sparse graphs; on regular graphs the plain
order is kept because it is cheaper and just as tight. On very
sparse components the leaf reduction also runs inside the search.

Parsing is a single bulk conversion of the input bytes to integers,
and the output is one joined string, so fixed overhead stays small
next to the search itself.

## Running it

The entry point is `main.py`, Python 3.13, standard library only:

```
python3 -P -s main.py
```

It reads the single `.in` file in the directory named by
`MAKEFUN_INPUT_DIR` (falling back to `/input`) and writes the
matching `.out` file into `MAKEFUN_OUTPUT_DIR` (falling back to
`/output`). The input starts with the number of graphs; each graph
is a line `N M` followed by `M` edge lines `u v`.
