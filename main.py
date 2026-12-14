"""Exact minimum vertex cover for batches of small undirected graphs.

The answer for a graph is N minus the size of a maximum independent set.
That set is found exactly, per connected component, by whichever of these
fits the component:

* leaf / isolated-vertex reductions first (a leaf is always in some
  maximum independent set, an isolated vertex always is);
* Koenig's theorem for a bipartite component: the minimum vertex cover
  equals a maximum matching, found with augmenting paths;
* otherwise a Tomita-style branch and bound for a maximum clique in the
  complement graph, with greedy-colouring bounds over bitmasks.  Sparse
  components are first relabelled in degeneracy order of the complement,
  which makes the colouring bound much tighter there.

Ranking is by CPU time, so parsing is a single C-level split, adjacency is
kept as Python int bitmasks, and the search loops are kept as small as
possible.  Standard library only.
"""

import os
import sys
from operator import itemgetter

BITS = [1 << i for i in range(40)]


def matching_size(adj, left_mask, right_mask):
    """Size of a maximum matching in a bipartite graph (Kuhn's algorithm)."""
    left = []
    m = left_mask
    while m:
        low = m & -m
        left.append(low.bit_length() - 1)
        m ^= low
    neighbours = {}
    for v in left:
        lst = []
        mm = adj[v] & right_mask
        while mm:
            low = mm & -mm
            lst.append(low.bit_length() - 1)
            mm ^= low
        neighbours[v] = lst
    left.sort(key=lambda v: len(neighbours[v]))
    matched_right = [-1] * 40
    seen = [0] * 40
    stamp = 0

    def augment(v):
        for u in neighbours[v]:
            if seen[u] == stamp:
                continue
            seen[u] = stamp
            if matched_right[u] < 0 or augment(matched_right[u]):
                matched_right[u] = v
                return True
        return False

    total = 0
    for v in left:
        stamp += 1
        if augment(v):
            total += 1
    return total


def max_independent_set(n, adj):
    """Exact size of a maximum independent set of the graph (adj masks)."""
    remaining = (1 << n) - 1
    total = 0

    # Reductions: take every isolated vertex, and a leaf (never its
    # neighbour), until neither exists.
    while remaining:
        isolated = 0
        leaf = -1
        m = remaining
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            d = (adj[v] & remaining).bit_count()
            if d == 0:
                isolated |= low
            elif d == 1:
                leaf = v
        if isolated:
            total += isolated.bit_count()
            remaining &= ~isolated
            continue
        if leaf >= 0:
            total += 1
            remaining &= ~BITS[leaf]
            remaining &= ~(adj[leaf] & remaining)
            continue
        break

    while remaining:
        # One connected component, with a bipartition attempt along the way.
        start = remaining & -remaining
        comp = start
        colour0 = start
        colour1 = 0
        frontier = start
        side = 0
        bipartite = True
        while frontier:
            nxt = 0
            f = frontier
            while f:
                low = f & -f
                nxt |= adj[low.bit_length() - 1]
                f ^= low
            if nxt & (colour0 if side == 0 else colour1):
                bipartite = False
            nxt &= remaining & ~comp
            if side == 0:
                colour1 |= nxt
            else:
                colour0 |= nxt
            comp |= nxt
            frontier = nxt
            side ^= 1
        remaining &= ~comp
        size = comp.bit_count()

        pairs = []
        degree_sum = 0
        m = comp
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            d = (adj[v] & comp).bit_count()
            pairs.append((d, v))
            degree_sum += d
        avg_degree = degree_sum / size

        if bipartite and size >= 18 and avg_degree <= 12:
            if colour0.bit_count() <= colour1.bit_count():
                matching = matching_size(adj, colour0, colour1)
            else:
                matching = matching_size(adj, colour1, colour0)
            total += size - matching
            continue

        # Greedy independent set, lowest degree first: the initial bound.
        pairs.sort()
        taken = 0
        best = 0
        for _, v in pairs:
            if not taken >> v & 1:
                best += 1
                taken |= adj[v] | BITS[v]

        # Complement adjacency within the component.
        cadj = [comp ^ BITS[v] ^ (adj[v] & comp) for v in range(n)]
        closed = [~(cadj[v] | BITS[v]) for v in range(n)]

        # Root colouring of the complement: an upper bound, and the first
        # node of the search if the bound does not already meet `best`.
        verts = []
        colours = []
        colour = 0
        rest = comp
        while rest:
            colour += 1
            avail = rest
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                verts.append(v)
                colours.append(colour)
                rest ^= low
                avail &= closed[v]
        if colour <= best:
            total += best
            continue
        gap = colour - best
        candidates = comp
        precoloured = (verts, colours)

        if avg_degree <= 7 and size >= 24 and gap >= 3:
            # Sparse core: relabel in degeneracy order of the complement
            # (repeatedly remove a highest-degree vertex of the original
            # graph, then reverse).  Colouring then picks vertices in a
            # far better order and the search tree shrinks a lot.
            degrees = [-1] * n
            for d, v in pairs:
                degrees[v] = d
            order = []
            for _ in range(size):
                v = degrees.index(max(degrees))
                order.append(v)
                degrees[v] = -1
                mm = adj[v] & comp
                while mm:
                    low = mm & -mm
                    u = low.bit_length() - 1
                    mm ^= low
                    if degrees[u] >= 0:
                        degrees[u] -= 1
            order.reverse()
            pick = itemgetter(
                *(n - 1 - order[i] for i in range(size - 1, -1, -1))
            )
            fmt = "0%db" % n
            cadj = [
                int("".join(pick(format(comp ^ BITS[v] ^ (adj[v] & comp), fmt))), 2)
                for v in order
            ]
            closed = [~(cadj[v] | BITS[v]) for v in range(size)]
            candidates = (1 << size) - 1
            precoloured = None

        # Branch and bound: maximum clique in the complement graph.
        # cadj/closed/BITS are bound as defaults so the hot loop reads
        # locals instead of closure cells.
        def expand(cand, depth, pre=None, cadj=cadj, closed=closed, bits=BITS):
            nonlocal best
            if pre is None:
                verts = []
                colours = []
                vappend = verts.append
                cappend = colours.append
                colour = 0
                rest = cand
                while rest:
                    colour += 1
                    avail = rest
                    while avail:
                        low = avail & -avail
                        v = low.bit_length() - 1
                        vappend(v)
                        cappend(colour)
                        rest ^= low
                        avail &= closed[v]
            else:
                verts, colours = pre
            i = len(verts) - 1
            while i >= 0:
                if depth + colours[i] <= best:
                    return
                v = verts[i]
                new_cand = cand & cadj[v]
                if new_cand:
                    expand(new_cand, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                cand ^= bits[v]
                i -= 1

        expand(candidates, 0, precoloured)
        total += best

    return total


def solve(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    answers = []
    pos = 1
    for _ in range(ints[0]):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        adj = [0] * n
        segment = ints[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(segment[0::2], segment[1::2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        answers.append(str(n - max_independent_set(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if not names:
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        result = solve(fh.read())
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
