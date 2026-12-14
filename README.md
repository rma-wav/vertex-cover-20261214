# vertex-cover-20261214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rma-wav/vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rma-wav/vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 undirected graphs of up to
40 vertices, in pure Python (standard library only), built for least CPU time.

Each graph is split into connected components with bitmask flood fill.
Bipartite components are solved exactly by a maximum matching (Koenig's
theorem). Other components use a bitmask branch-and-bound maximum
independent set search with immediate reductions: degree-0/1 vertices are
taken, degree-2 vertices are folded (take the vertex or both neighbours),
universal vertices are dropped, and the search branches on a
maximum-degree vertex, pruned by a greedy incumbent and a
population-count / maximum-degree bound. The cover size is the component
size minus the independence number.

In grading the program reads the batch from `/input/<id>.in` and writes one
integer per graph to `/output/<id>.out`. With no input file present it reads
the batch from stdin and writes to stdout, for the public sample:

```sh
python3 main.py < sample.txt
```

## Run it

```sh
python3 main.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=jolly-ibis-10-1107&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
