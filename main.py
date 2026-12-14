"""Exact minimum vertex cover for batches of small undirected graphs.

The grader runs this file once per test case: it reads the batch from the
single file in /input and writes one answer per graph to the matching file
in /output.  (If /input does not exist, the batch is read from stdin and
the answers are written to stdout, which is handy for the public sample.)

Input:  T, then T graphs, each "N M" followed by M lines "u v".
        1 <= T <= 64, 1 <= N <= 40, edges may repeat in either order.
Output: the size of a minimum vertex cover of each graph, one per line.

Method
------
A minimum vertex cover is the complement of a maximum independent set, so
the answer for a graph is N - alpha, where alpha is the size of a largest
set of pairwise non-adjacent vertices.  An independent set in a graph is a
clique in the complement graph, which lets us use a Tomita-style maximum
clique branch and bound with a greedy colouring bound on the complement.

Three exact shortcuts run before that search, each only where it is cheap:

* Connected components are solved separately and summed.  This matters a
  lot for disjoint unions (e.g. several odd cycles), where a single search
  over the whole graph would multiply the work instead of adding it.
* A bipartite graph is solved exactly by Koenig's theorem: the size of a
  minimum vertex cover equals the size of a maximum matching, found here
  with Kuhn's augmenting-path algorithm.  This covers forests, grids,
  cubes, crowns and random bipartite graphs in polynomial time.
* Leaf kernelisation: if v is a leaf with neighbour u, some minimum cover
  contains u (swap v for u in any cover that uses v), so u is taken into
  the cover and both vertices are deleted.  Isolated vertices are simply
  deleted.  Repeating this strips trees and paths hanging off a hard core
  before the exponential search starts.

For sparse non-bipartite graphs the vertices are relabelled by increasing
degree before the search; that ordering makes the greedy colouring of the
complement much tighter when degrees vary a lot.  Dense and regular
graphs keep their input order, where relabelling only costs time.

All adjacency is kept in Python integers used as bitmasks (N <= 40, so a
mask fits easily), which makes neighbourhood intersections single machine
operations in CPython's arbitrary-precision arithmetic.
"""

import os
import sys

BITS = [1 << i for i in range(64)]
BIT_INDEX = {1 << i: i for i in range(64)}


def extract(adj, verts, n_orig):
    """Return the induced subgraph on `verts`, relabelled 0..len(verts)-1."""
    pos = [-1] * n_orig
    vmask = 0
    for i, v in enumerate(verts):
        pos[v] = i
        vmask |= BITS[v]
    out = []
    for v in verts:
        m = adj[v] & vmask
        nm = 0
        while m:
            low = m & -m
            nm |= BITS[pos[BIT_INDEX[low]]]
            m ^= low
        out.append(nm)
    return out


def components(n, adj):
    """Return the connected components of the graph as vertex bitmasks."""
    full = (1 << n) - 1
    seen = 0
    comps = []
    while seen != full:
        rest = full ^ seen
        start = BIT_INDEX[rest & -rest]
        comp = BITS[start]
        frontier = adj[start]
        while frontier & ~comp:
            new = frontier & ~comp
            comp |= new
            nxt = 0
            q = new
            while q:
                low = q & -q
                nxt |= adj[BIT_INDEX[low]]
                q ^= low
            frontier = nxt
        seen |= comp
        comps.append(comp)
    return comps


def tomita_cover(n, adj, deg=None, ascending=False):
    """Minimum vertex cover via maximum clique search on the complement.

    Greedy colouring of the candidate set in the complement graph gives an
    upper bound on any clique inside it (a colour class in the complement
    is a clique in the original graph, so an independent set meets it at
    most once).  Candidates are tried in decreasing colour order, and a
    branch is pruned when depth + colour cannot beat the best clique found.
    """
    if ascending:
        verts = list(range(n))
        verts.sort(key=lambda v: deg[v])
        adj = extract(adj, verts, n)
    full = (1 << n) - 1
    # Complement adjacency: every vertex except v itself and its neighbours.
    comp = [full & ~adj[v] & ~BITS[v] for v in range(n)]
    best = 0  # size of the largest independent set found so far

    def colour_sort(candidates):
        """Greedily colour `candidates` in the complement graph.

        Returns (order, colours) with colours non-decreasing, so the last
        entries are the most promising branch vertices.
        """
        order = []
        colours = []
        order_append = order.append
        colours_append = colours.append
        colour = 0
        remaining = candidates
        while remaining:
            colour += 1
            avail = remaining
            while avail:
                low = avail & -avail
                v = BIT_INDEX[low]
                order_append(v)
                colours_append(colour)
                remaining ^= low
                # Same colour class: non-neighbours of v in the complement.
                avail &= ~(comp[v] | low)
        return order, colours

    def expand(order, colours, depth, mask):
        nonlocal best
        rest = mask
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            rest ^= BITS[v]
            # Candidates after taking v: earlier vertices that are adjacent
            # to v in the complement (i.e. non-adjacent in the original).
            new_candidates = rest & comp[v]
            if new_candidates:
                sub_order, sub_colours = colour_sort(new_candidates)
                if depth + 1 + sub_colours[-1] > best:
                    expand(sub_order, sub_colours, depth + 1, new_candidates)
            elif depth + 1 > best:
                best = depth + 1

    order, colours = colour_sort(full)
    expand(order, colours, 0, full)
    return n - best


def bipartite_cover(n, adj):
    """Minimum vertex cover size if the graph is bipartite, else None.

    By Koenig's theorem this equals the size of a maximum matching, found
    with Kuhn's algorithm (one augmenting-path search per left vertex,
    cheapest left vertices first).
    """
    colour = [-1] * n
    for start in range(n):
        if colour[start] >= 0:
            continue
        colour[start] = 0
        stack = [start]
        while stack:
            v = stack.pop()
            want = colour[v] ^ 1
            nb = adj[v]
            while nb:
                low = nb & -nb
                u = BIT_INDEX[low]
                nb ^= low
                if colour[u] < 0:
                    colour[u] = want
                    stack.append(u)
                elif colour[u] != want:
                    return None
    neighbours = []
    for u in range(n):
        lst = []
        nb = adj[u]
        while nb:
            low = nb & -nb
            lst.append(BIT_INDEX[low])
            nb ^= low
        neighbours.append(lst)
    matched_to = [-1] * n  # right vertex -> left vertex matched to it

    def augment(u, seen):
        for v in neighbours[u]:
            if seen[v]:
                continue
            seen[v] = True
            if matched_to[v] < 0 or augment(matched_to[v], seen):
                matched_to[v] = u
                return True
        return False

    left = [u for u in range(n) if colour[u] == 0]
    left.sort(key=lambda u: len(neighbours[u]))
    matching = 0
    for u in left:
        if augment(u, [False] * n):
            matching += 1
    return matching


def leaf_kernel(n, adj, deg):
    """Strip leaves (taking their neighbours) and isolated vertices.

    Returns (cover_taken, remaining_vertices).  If nothing was stripped,
    remaining_vertices is None.  `deg` is updated in place for the
    vertices that remain.
    """
    alive = (1 << n) - 1
    cover = 0
    queue = [v for v in range(n) if deg[v] <= 1]
    while queue:
        v = queue.pop()
        if not (alive >> v) & 1:
            continue
        if deg[v] == 0:
            alive ^= BITS[v]
            continue
        if deg[v] != 1:
            continue
        parent = BIT_INDEX[adj[v] & alive]
        cover += 1
        for x in (v, parent):
            if not (alive >> x) & 1:
                continue
            alive ^= BITS[x]
            nb = adj[x] & alive
            while nb:
                low = nb & -nb
                u = BIT_INDEX[low]
                nb ^= low
                deg[u] -= 1
                if deg[u] <= 1:
                    queue.append(u)
    if alive == (1 << n) - 1:
        return 0, None
    verts = []
    q = alive
    while q:
        low = q & -q
        verts.append(BIT_INDEX[low])
        q ^= low
    return cover, verts


def solve_connected(n, adj, deg):
    """Minimum vertex cover of one connected graph with degrees `deg`."""
    if n <= 2:
        return 1 if n == 2 and adj[0] else 0
    degree_sum = sum(deg)
    # Sparse graphs: bipartite graphs (including forests) are polynomial,
    # and the colouring bound benefits from degree ordering.  Dense graphs
    # skip both checks; the search below handles them directly.
    if degree_sum <= 6.5 * n:
        result = bipartite_cover(n, adj)
        if result is not None:
            return result
    if degree_sum <= 8 * n and min(deg) <= 1:
        cover, verts = leaf_kernel(n, adj, deg)
        if verts is not None:
            if not verts:
                return cover
            return cover + solve_graph(len(verts), extract(adj, verts, n))
    if degree_sum <= 6.5 * n and max(deg) - min(deg) >= 3:
        return tomita_cover(n, adj, deg, ascending=True)
    return tomita_cover(n, adj)


def solve_graph(n, adj):
    """Minimum vertex cover size of one graph given by adjacency masks."""
    if n == 0:
        return 0
    deg = [a.bit_count() for a in adj]
    # A disconnected graph has a component of at most n/2 vertices, whose
    # vertices have degree at most n/2 - 1.  So a large minimum degree
    # proves the graph is connected and the component scan can be skipped.
    if min(deg) * 2 < n - 1:
        comps = components(n, adj)
        if len(comps) > 1:
            total = 0
            for comp in comps:
                if comp & (comp - 1) == 0:
                    continue  # isolated vertex: never in a minimum cover
                verts = []
                q = comp
                while q:
                    low = q & -q
                    verts.append(BIT_INDEX[low])
                    q ^= low
                total += solve_graph(len(verts), extract(adj, verts, n))
            return total
    return solve_connected(n, adj, deg)


def solve_batch(data):
    """Solve one batch: raw input bytes -> answer text, one integer/line."""
    numbers = list(map(int, data.split()))
    if not numbers:
        return ""
    bits = BITS
    answers = []
    idx = 1
    for _ in range(numbers[0]):
        n = numbers[idx]
        m = numbers[idx + 1]
        idx += 2
        adj = [0] * n
        # Slicing out the two endpoint columns (C-speed copies) and zipping
        # them is measurably faster than index arithmetic per edge when a
        # graph lists many edges, duplicates included.
        end = idx + 2 * m
        for u, v in zip(numbers[idx:end:2], numbers[idx + 1:end:2]):
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        idx = end
        answers.append(str(solve_graph(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    try:
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    except OSError:
        names = []
    if not names:
        # No grader input directory: fall back to stdin/stdout so the
        # public sample can be checked with a plain pipe.
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    os.makedirs("/output", exist_ok=True)
    for name in names:
        with open(os.path.join("/input", name), "rb") as handle:
            answer = solve_batch(handle.read())
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as handle:
            handle.write(answer)


if __name__ == "__main__":
    main()
