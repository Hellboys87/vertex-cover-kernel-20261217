"""Exact minimum vertex cover sizes for a batch of small graphs.

The cover size of a graph is its number of non-isolated vertices minus
the size of a maximum independent set (MIS) among those vertices, so the
work is finding alpha, the independence number, exactly.

Each connected component is first shrunk by safe reductions, driven by a
work queue of low-degree vertices:

* a vertex of degree at most one is in some maximum independent set, so
  it is taken and it and its neighbour (if any) leave the graph;
* a degree-two vertex whose neighbours are adjacent forms a triangle,
  and some maximum independent set contains the vertex itself, so it is
  taken and all three leave;
* a degree-two vertex with non-adjacent neighbours is folded: the three
  vertices become one vertex joined to all their other neighbours, and
  alpha grows by exactly one over the folded graph.

What remains (minimum degree at least three) is solved by a bitmask
branch and bound.  Candidates are greedily partitioned into cliques of
the graph -- a proper colouring of the complement -- which bounds how
many more independent vertices a branch can still add, at most one per
clique.  Branches try the last-coloured candidate first, the order that
tends to reach a large independent set early and prune the rest.

For medium-density graphs whose degrees vary, vertices are first
renumbered by increasing degree: the colouring then starts from the
vertices that are hardest to place in the complement, which tightens
the bound where the search would otherwise be largest.
"""

import os

BITS = tuple(1 << i for i in range(40))


def kernel(candidates, adj):
    """Apply the low-degree reductions; return (rest, taken, adj).

    `adj` is copied because folding rewrites adjacency rows; the copy is
    the adjacency the remaining search must use.
    """
    adj = adj[:]
    taken = 0
    queue = []
    rest = candidates
    while rest:
        bit = rest & -rest
        rest ^= bit
        vertex = bit.bit_length() - 1
        if (adj[vertex] & candidates).bit_count() <= 2:
            queue.append(vertex)
    while queue:
        vertex = queue.pop()
        bit = BITS[vertex]
        if not candidates & bit:
            continue
        neighbours = adj[vertex] & candidates
        pair = neighbours & (neighbours - 1)
        if not pair:
            # Degree zero or one: take the vertex, drop it and its
            # neighbour; their other neighbours may drop in degree.
            removed = bit | neighbours
            taken += 1
            candidates &= ~removed
            affected = 0
            scan = removed
            while scan:
                low = scan & -scan
                scan ^= low
                affected |= adj[low.bit_length() - 1]
            affected &= candidates
            while affected:
                low = affected & -affected
                affected ^= low
                queue.append(low.bit_length() - 1)
        elif not pair & (pair - 1):
            # Degree exactly two.
            a_bit = neighbours & -neighbours
            b_bit = neighbours ^ a_bit
            a = a_bit.bit_length() - 1
            b = b_bit.bit_length() - 1
            taken += 1
            if adj[a] & b_bit:
                # Triangle: take the vertex, drop all three.
                removed = bit | neighbours
                candidates &= ~removed
                affected = 0
                scan = removed
                while scan:
                    low = scan & -scan
                    scan ^= low
                    affected |= adj[low.bit_length() - 1]
                affected &= candidates
                while affected:
                    low = affected & -affected
                    affected ^= low
                    queue.append(low.bit_length() - 1)
            else:
                # Fold: the vertex now stands for the three of them and
                # inherits every other neighbour of a and b.
                merged = (adj[a] | adj[b]) & candidates & ~bit & ~neighbours
                scan = merged
                while scan:
                    low = scan & -scan
                    scan ^= low
                    other = low.bit_length() - 1
                    adj[other] = (adj[other] & ~neighbours) | bit
                    queue.append(other)
                adj[vertex] = merged
                candidates &= ~neighbours
                queue.append(vertex)
    return candidates, taken, adj


def greedy_independent(candidates, adj, reverse):
    """Size of a greedy independent set, scanning vertices in one order."""
    blocked = 0
    taken = 0
    rest = candidates
    while rest:
        if reverse:
            bit = 1 << (rest.bit_length() - 1)
        else:
            bit = rest & -rest
        rest ^= bit
        if not blocked & bit:
            taken += 1
            blocked |= adj[bit.bit_length() - 1] | bit
    return taken


def independence_number(candidates, adj):
    """Exact size of a maximum independent set inside `candidates`."""
    best = greedy_independent(candidates, adj, False)
    other = greedy_independent(candidates, adj, True)
    if other > best:
        best = other
    if best == candidates.bit_count():
        return best

    def expand(cand, depth):
        nonlocal best
        # Cheap bound first: even taking every remaining candidate
        # cannot beat the incumbent, so skip the clique colouring.
        # This fires when the branched vertex had many neighbours and
        # shrank `cand` far below what the parent's colour bound
        # suggested, and it never prunes a branch that could improve
        # on `best`, since depth + |cand| is an upper bound on any
        # independent set reachable from here.
        if depth + cand.bit_count() <= best:
            return
        # Greedy clique cover of cand: each colour class below is a
        # clique (every later member is adjacent to all earlier ones,
        # because `avail` keeps only neighbours of each picked vertex),
        # so an independent set meets each class at most once.
        order = []
        bounds = []
        order_append = order.append
        bounds_append = bounds.append
        uncoloured = cand
        colour = 0
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                bit = avail & -avail
                vertex = bit.bit_length() - 1
                order_append(vertex)
                bounds_append(colour)
                uncoloured ^= bit
                avail &= adj[vertex]
        # Branch on the candidates from last coloured to first.  When
        # vertex order[i] is considered, the candidates still in play
        # are order[0..i], covered by bounds[i] cliques, so this branch
        # can add at most bounds[i] vertices.
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            vertex = order[i]
            bit = BITS[vertex]
            deeper = cand & ~adj[vertex] & ~bit
            if deeper:
                expand(deeper, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= bit

    expand(candidates, 0)
    return best


def renumber_by_degree(n, adj):
    """Renumber vertices by increasing degree when that helps the bound.

    Only medium-density graphs with a real spread of degrees gain; for
    regular, sparse or dense graphs the renumbering is skipped and the
    original adjacency is returned unchanged.
    """
    degrees = [adj[vertex].bit_count() for vertex in range(n)]
    average = sum(degrees) / n
    if not 6.0 <= average <= 11.0 or max(degrees) - min(degrees) < 4:
        return adj
    order = sorted(range(n), key=lambda vertex: degrees[vertex])
    position = [0] * n
    for new, old in enumerate(order):
        position[old] = new
    renumbered = [0] * n
    for old in range(n):
        mask = adj[old]
        row = 0
        while mask:
            bit = mask & -mask
            mask ^= bit
            row |= BITS[position[bit.bit_length() - 1]]
        renumbered[position[old]] = row
    return renumbered


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given as adjacency masks."""
    adj = renumber_by_degree(n, adj)
    active = 0
    for vertex in range(n):
        if adj[vertex]:
            active |= BITS[vertex]
    if not active:
        return 0
    alpha = 0
    rest = active
    while rest:
        # Flood-fill one connected component; components are independent
        # subproblems and their alphas simply add up.
        seed = rest & -rest
        component = seed
        frontier = seed
        while frontier:
            neighbours = 0
            wave = frontier
            while wave:
                bit = wave & -wave
                wave ^= bit
                neighbours |= adj[bit.bit_length() - 1]
            frontier = neighbours & rest & ~component
            component |= frontier
        rest &= ~component
        candidates, taken, reduced_adj = kernel(component, adj)
        alpha += taken
        if candidates:
            alpha += independence_number(candidates, reduced_adj)
    return active.bit_count() - alpha


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        numbers = list(map(int, handle.read().split()))

    answers = []
    pos = 1
    bits = BITS
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(cover_size(n, adj)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
