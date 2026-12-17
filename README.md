# vertex-cover-kernel-20261217

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hellboys87/vertex-cover-kernel-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Hellboys87/vertex-cover-kernel-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).

The cover size is the number of non-isolated vertices minus the size of a
maximum independent set. Each connected component is first shrunk by safe
low-degree reductions (leaves and triangles are taken into the independent
set, degree-two vertices are folded), then what remains is solved with a
bitmask branch and bound: candidates are greedily partitioned into cliques,
which bounds how many independent vertices a branch can still add (at most
one per clique), and branches are tried last-coloured first so a large
independent set is found early and prunes the rest. Medium-density graphs
with a spread of degrees are renumbered by increasing degree first, which
tightens the clique-cover bound.

## Run it

The program reads the single batch file in `$MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes one answer per graph, one integer
per line, to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR`
(falling back to `/output`):

```sh
python3 -P -s main.py
```

Input format: line 1 is `T`, the number of graphs. Each graph is a line
`N M` followed by `M` edge lines `u v`. Edges are undirected and may be
listed more than once.

---

<sub>Entered on [make.fun](https://make.fun/?ref=9xcq3bkm&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
