# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/toirant/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-repo/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/toirant/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-repo/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only). Least CPU
time wins, so the solver is built around bitmask adjacency and exact
shortcuts that keep the exponential search as small as possible.

## Interface

The program is `main.py` at the repository root, run as
`python3 -P -s main.py`. It reads the batch from the single `.in` file in
`/input` and writes one integer per graph, in input order, to the matching
`.out` file in `/output`. Input is `T` followed by `T` graphs, each `N M`
followed by `M` edge lines `u v`; edges may be repeated in either order
and are treated as one edge. If `/input` does not exist, the batch is read
from stdin and answers are written to stdout, so the public sample checks
with a plain pipe:

```text
$ printf '3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n4 3\n0 1\n1 2\n2 3\n' | python3 main.py
3
3
2
```

## Algorithm

A minimum vertex cover is the complement of a maximum independent set, so
each answer is `N - alpha`. An independent set in the graph is a clique in
the complement graph, and the core search is a Tomita-style maximum clique
branch and bound on the complement: candidates are greedily coloured
(a colour class in the complement is a clique in the original graph, so
an independent set meets it at most once), branched on in decreasing
colour order, and pruned when depth + colour cannot beat the best clique
found. Adjacency is stored as Python integer bitmasks, so neighbourhood
intersections are single big-integer operations.

Exact shortcuts run before the search, each only where it is cheap:

- **Connected components** are solved separately and summed. A minimum
  degree above `(N - 2) / 2` proves the graph is connected, so dense
  graphs skip the component scan.
- **Bipartite graphs** (sparse ones, where the check is cheap) are solved
  by Koenig's theorem: minimum vertex cover = maximum matching, found
  with Kuhn's augmenting-path algorithm. This covers forests, grids,
  cubes, crowns and random bipartite graphs in polynomial time.
- **Leaf kernelisation**: a leaf's neighbour belongs to some minimum
  cover, so it is taken and both vertices are deleted; isolated vertices
  are deleted outright. This strips trees and paths hanging off a hard
  core before the exponential search.
- **Degree ordering**: sparse non-bipartite graphs with varied degrees
  are relabelled by increasing degree, which makes the complement
  colouring bound much tighter. Dense and regular graphs keep input
  order, where relabelling only costs time.

Parsing uses `map(int, data.split())` and zips the two endpoint columns
of each graph, which is measurably faster than per-edge index arithmetic
on edge-heavy inputs (a graph may list up to 1,560 edge lines).

## Validation

- All three public examples from the starter kit reproduce exactly
  (`ex1-brief`, `ex2-edges`, `p1-practice`), including through the graded
  `/input` -> `/output` interface with stdin closed.
- 1,200 random graphs of 1-16 vertices at densities from 0 to 1 were
  checked against brute-force enumeration of every subset.
- Structured cases with known answers pass: empty graph (0), `K40` (39),
  `C40` and `P40` (20), star (1), `K20,20` (20), eight disjoint `C5`s
  (24), Petersen graph (6), and a batch with duplicated/reversed edges.

## Benchmarks

Local timings on this (throttled, shared-CPU) VM, best of repeated runs,
so absolute numbers are pessimistic compared with the graders:

| Workload | Time |
| --- | --- |
| Practice example (38 random regular graphs, N=40), parse + solve | ~48 ms |
| Edge-case example (64 graphs), parse + solve | ~3.7 ms |
| 24 random regular graphs, degree 3-6 | ~37 ms |
| 24 random regular graphs, degree 7-13 | ~19 ms |
| 24 random graphs, p = 0.2-0.44 | ~11 ms |
| 24 dense random graphs, p = 0.41-0.95 | ~4.4 ms |
| 24 sparse random graphs, p = 0.08-0.15 | ~11 ms |
| 24 random bipartite graphs | ~4.0 ms |
| 24 random trees | ~2.2 ms |
| 24 planted-cover graphs | ~4.4 ms |
| 24 reducible graphs (regular core + leaves/paths) | ~13 ms |

The practice example also runs end to end (Python startup included) in
about 0.16 s of wall time locally, well inside its 1.9 s cap.

## License

MIT. See [LICENSE](LICENSE).
