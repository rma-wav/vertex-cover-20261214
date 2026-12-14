"""Exact minimum vertex cover for batches of up to 64 graphs (N <= 40).

Strategy, per connected component:
  * Bipartite components are solved exactly by a maximum matching
    (Koenig's theorem: min vertex cover = max matching).
  * Other components use a bitmask branch-and-bound search for a maximum
    independent set (cover = component size - independence number) with
    immediate reductions: vertices of degree <= 1 are taken, degree-2
    vertices are folded (take the vertex, or take both neighbours),
    universal vertices are dropped, and otherwise the search branches on
    a maximum-degree vertex.  A greedy independent set seeds the incumbent
    and a population-count / maximum-degree bound prunes the tree.

Adjacency is stored as Python integer bitmasks, so neighbourhood
operations are single big-int ops.  Standard library only.
"""

BIT = [1 << i for i in range(64)]


def _bipartite_cover(adj, comp):
    """Minimum vertex cover of a bipartite component, else None.

    Two-colours the component with bitmask BFS layers; if an edge joins
    vertices of one layer the component is not bipartite.  Otherwise a
    maximum matching (greedy seed plus augmenting-path BFS) gives the
    cover size by Koenig's theorem.
    """
    left = 0
    seen = 0
    start = comp & -comp
    frontier = start
    seen = start
    colour = 0
    while frontier:
        if colour == 0:
            left |= frontier
        nxt = 0
        fr = frontier
        while fr:
            low = fr & -fr
            fr ^= low
            nxt |= adj[low.bit_length() - 1]
        if nxt & frontier:
            return None
        nxt &= comp & ~seen
        colour ^= 1
        seen |= nxt
        frontier = nxt

    match_r = [-1] * 64
    matched = 0
    unmatched = []
    m = left
    while m:
        low = m & -m
        u = low.bit_length() - 1
        m ^= low
        nb = adj[u] & comp
        placed = False
        while nb:
            low2 = nb & -nb
            v = low2.bit_length() - 1
            nb ^= low2
            if match_r[v] < 0:
                match_r[v] = u
                matched += 1
                placed = True
                break
        if not placed:
            unmatched.append(u)

    for u0 in unmatched:
        parent_r = [-2] * 64
        parent_l = [-2] * 64
        parent_l[u0] = -1
        frontier_l = BIT[u0]
        seen_l = BIT[u0]
        seen_r = 0
        found = -1
        while frontier_l and found < 0:
            nxt_r = 0
            fr = frontier_l
            while fr:
                low = fr & -fr
                u = low.bit_length() - 1
                fr ^= low
                nb = adj[u] & comp & ~seen_r
                while nb:
                    low2 = nb & -nb
                    v = low2.bit_length() - 1
                    nb ^= low2
                    if parent_r[v] == -2:
                        parent_r[v] = u
                    nxt_r |= low2
            seen_r |= nxt_r
            m = nxt_r
            while m:
                low = m & -m
                v = low.bit_length() - 1
                m ^= low
                if match_r[v] < 0:
                    found = v
                    break
            if found >= 0:
                break
            nxt_l = 0
            m = nxt_r
            while m:
                low = m & -m
                v = low.bit_length() - 1
                m ^= low
                u = match_r[v]
                if u >= 0 and not (seen_l >> u) & 1:
                    parent_l[u] = v
                    seen_l |= BIT[u]
                    nxt_l |= BIT[u]
            frontier_l = nxt_l
        if found >= 0:
            matched += 1
            v = found
            while v >= 0:
                u = parent_r[v]
                prev = parent_l[u]
                match_r[v] = u
                v = prev
    return matched


def _independence_number(adj, comp):
    """Exact size of a maximum independent set inside bitmask `comp`."""
    verts = []
    m = comp
    while m:
        low = m & -m
        verts.append(low.bit_length() - 1)
        m ^= low
    # Greedy incumbent: take vertices in ascending degree order.
    best = 0
    taken = 0
    for v in sorted(verts, key=lambda i: (adj[i] & comp).bit_count()):
        if not (taken >> v) & 1:
            best += 1
            taken |= BIT[v] | adj[v]
    best = [best]
    bit = BIT

    def search(mask, cur):
        if not mask:
            if cur > best[0]:
                best[0] = cur
            return
        pc = mask.bit_count()
        if cur + pc <= best[0]:
            return
        bv = -1
        bd = -1
        m = mask
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            nb = adj[v] & mask
            d = nb.bit_count()
            if d <= 1:
                # Isolated vertex, or leaf: some optimum takes v.
                search(mask & ~low & ~nb, cur + 1)
                return
            if d == 2:
                # Fold v with neighbours a, b: either take v, or take
                # both a and b (when a-b is an edge, taking v is optimal).
                ab = nb & -nb
                bb = nb ^ ab
                a = ab.bit_length() - 1
                b = bb.bit_length() - 1
                rest = mask & ~low & ~nb
                if adj[a] & bb:
                    search(rest, cur + 1)
                else:
                    search(rest & ~adj[a] & ~adj[b], cur + 2)
                    search(rest, cur + 1)
                return
            if d > bd:
                bd = d
                bv = v
                if d == pc - 1:
                    # Universal vertex: an optimum exists without it.
                    search(mask & ~low, cur)
                    return
        # Every cover vertex accounts for at most bd+1 vertices, so the
        # independence number here is at most pc - ceil(pc / (bd+1)).
        if cur + pc - (pc + bd) // (bd + 1) <= best[0]:
            return
        search(mask & ~bit[bv] & ~adj[bv], cur + 1)
        search(mask & ~bit[bv], cur)

    search(comp, 0)
    return best[0]


def min_vertex_cover(adj, n):
    """Exact minimum vertex cover size of one graph (adjacency bitmasks)."""
    rest = (1 << n) - 1
    total = 0
    while rest:
        # Extract one connected component by bitmask flood fill.
        comp = rest & -rest
        frontier = comp
        while frontier:
            nxt = 0
            fr = frontier
            while fr:
                low = fr & -fr
                fr ^= low
                nxt |= adj[low.bit_length() - 1]
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest ^= comp
        pc = comp.bit_count()
        if pc == 1:
            continue
        cover = _bipartite_cover(adj, comp)
        if cover is None:
            cover = pc - _independence_number(adj, comp)
        total += cover
    return total


def solve_bytes(data):
    """Parse one batch: T, then per graph 'N M' followed by M edge lines.

    Integers are converted with map(int, ...) over the split bytes, and
    repeated edges are harmless because adjacency is a bitmask union.
    """
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    bit = BIT
    solve = min_vertex_cover
    out = []
    append = out.append
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        end = i + 2 + 2 * nums[i + 1]
        i += 2
        adj = [0] * n
        while i < end:
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        append(str(solve(adj, n)))
    return "\n".join(out) + "\n"


def main():
    """Grading path: /input/<id>.in -> /output/<id>.out.

    VC_INPUT_DIR / VC_OUTPUT_DIR override the directories for local
    simulation only.  With no .in file present, fall back to reading the
    batch from stdin and writing answers to stdout (public sample mode).
    """
    from os import environ, listdir, makedirs
    from sys import stdin, stdout

    in_dir = environ.get("VC_INPUT_DIR", "/input")
    out_dir = environ.get("VC_OUTPUT_DIR", "/output")
    try:
        names = [name for name in listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if not names:
        stdout.write(solve_bytes(stdin.buffer.read()))
        return
    makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(in_dir + "/" + name, "rb") as fh:
            answer = solve_bytes(fh.read())
        with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
            fh.write(answer)


if __name__ == "__main__":
    main()
