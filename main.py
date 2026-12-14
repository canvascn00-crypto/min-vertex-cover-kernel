#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of graphs with N <= 40.

Two exact engines, chosen per graph by density:

* Sparse graphs: kernelised branch-and-bound on the cover itself.
  Degree-0 vertices vanish, a degree-1 vertex forces its neighbour into
  the cover, a degree-2 vertex whose neighbours are adjacent forces both
  neighbours in, and a degree-2 vertex with non-adjacent neighbours is
  folded.  Branching picks a maximum-degree vertex v (take v, or take
  all of N(v)); a greedy maximal matching gives the lower bound and a
  greedy cover the initial upper bound.

* Dense graphs: the complement's maximum clique (= maximum independent
  set of the original, so cover = N - alpha) by bitset branch-and-bound
  with greedy colouring bounds (Tomita-style MCQ).  When the cover is
  most of the graph, alpha is small and colouring prunes almost
  everything.

Adjacency is kept in Python ints as bit masks, so neighbourhood
operations are single big-int ops.  Duplicate edges are collapsed by
the masks; self-loops cannot occur per the brief (u != v).
"""

import os
import sys

sys.setrecursionlimit(10000)


# --------------------------------------------------------------------------
# Dense engine: maximum clique on the complement graph (bitset MCQ).
# --------------------------------------------------------------------------

def max_clique_size(adj, n):
    """Size of a maximum clique.  adj[v] is a bit mask without v itself."""
    best = 0

    # Greedy colouring: returns vertices ordered by colour class and the
    # colour number of each (non-decreasing).  Colour i bounds any clique
    # inside the first i+1 ordered vertices.
    def colour_sort(cands):
        order = []
        colours = []
        colour = 0
        rest = cands
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest &= ~lsb
                avail &= ~lsb & ~adj[v]
        return order, colours

    def expand(cands, depth):
        nonlocal best
        order, colours = colour_sort(cands)
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new = cands & adj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cands &= ~(1 << v)

    if n:
        # Seed with a greedy clique (vertices are pre-sorted so low bits
        # are the highest-degree ones) to prune from the start.
        cands = (1 << n) - 1
        while cands:
            lsb = cands & -cands
            best += 1
            cands &= adj[lsb.bit_length() - 1]
        expand((1 << n) - 1, 0)
    return best


# --------------------------------------------------------------------------
# Sparse engine: kernelised branch-and-bound on the vertex cover.
# Vertices are bit positions in `alive`; adj[v] holds neighbours (masks may
# mention dead vertices, always intersected with alive before use).
# --------------------------------------------------------------------------

def min_cover_sparse(adj, n):
    full = (1 << n) - 1

    # Greedy upper bound: repeatedly take a maximum-degree vertex.
    alive = full
    ub = 0
    while alive:
        bv, bd = -1, 0
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (adj[v] & alive).bit_count()
            if d > bd:
                bv, bd = v, d
            m &= ~lsb
        if bd == 0:
            break
        ub += 1
        alive &= ~(1 << bv)
    best = [ub]

    # adj is mutated by folding; work on a copy with room for folded nodes.
    adj = list(adj) + [0] * (n + 8)
    next_id = [n]

    def matching_lb(alive):
        """Greedy maximal matching size: a lower bound on the cover."""
        used = 0
        cnt = 0
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m &= ~lsb
            if used & lsb:
                continue
            nb = adj[v] & alive & ~used & ~lsb
            if nb:
                used |= lsb | (nb & -nb)
                cnt += 1
        return cnt

    def solve(alive, taken):
        # Kernelisation loop: apply every forced rule until none fires.
        while True:
            if taken >= best[0]:
                return
            # One pass collecting degrees and rule candidates.
            deg1_nb = -1
            deg2 = -1
            maxv, maxd = -1, 0
            any_edge = False
            m = alive
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m &= ~lsb
                d = (adj[v] & alive).bit_count()
                if d == 0:
                    alive &= ~lsb
                elif d == 1:
                    any_edge = True
                    deg1_nb = (adj[v] & alive).bit_length() - 1
                elif d == 2:
                    any_edge = True
                    deg2 = v
                    if d > maxd:
                        maxv, maxd = v, d
                else:
                    any_edge = True
                    if d > maxd:
                        maxv, maxd = v, d
            if not any_edge:
                if taken < best[0]:
                    best[0] = taken
                return
            if deg1_nb >= 0:
                # Leaf: its neighbour is in some minimum cover.
                taken += 1
                alive &= ~(1 << deg1_nb)
                continue
            if deg2 >= 0 and maxd == 2:
                # Whole graph is paths/cycles: cover = ceil per component
                # is handled by branching cheaply; fall through.
                pass
            elif deg2 >= 0:
                v = deg2
                nb = adj[v] & alive
                a = (nb & -nb).bit_length() - 1
                b = (nb & (nb - 1)).bit_length() - 1
                if adj[a] >> b & 1:
                    # Triangle v-a-b: a and b are forced.
                    taken += 2
                    alive &= ~(1 << a) & ~(1 << b)
                    continue
                # Fold v: replace {v, a, b} by one vertex w adjacent to
                # (N(a) u N(b)) \ {v, a, b}; cover grows by exactly 1
                # plus w's status (standard degree-2 folding).
                w = next_id[0]
                next_id[0] += 1
                if w >= len(adj):
                    adj.extend([0] * 64)
                nbw = (adj[a] | adj[b]) & alive & ~(1 << v) & ~(1 << a) & ~(1 << b)
                adj[w] = nbw
                m2 = nbw
                while m2:
                    lsb = m2 & -m2
                    adj[lsb.bit_length() - 1] |= 1 << w
                    m2 &= ~lsb
                taken += 1
                alive = (alive & ~(1 << v) & ~(1 << a) & ~(1 << b)) | (1 << w)
                continue
            break

        if taken + matching_lb(alive) >= best[0]:
            return
        # Branch on a maximum-degree vertex: take it, or take all its
        # neighbours (and drop it).
        v = maxv
        nb = adj[v] & alive
        # Try the usually-better side first for a tighter bound early.
        if maxd >= 3:
            solve(alive & ~(1 << v), taken + 1)
            solve(alive & ~nb & ~(1 << v), taken + maxd)
        else:
            solve(alive & ~nb & ~(1 << v), taken + maxd)
            solve(alive & ~(1 << v), taken + 1)

    solve(full, 0)
    return best[0]


def solve_component(adj, n, m):
    if m == 0:
        return 0
    # Density switch: above ~14% density the complement clique (alpha is
    # then small) beats cover branching; below it kernelisation wins.
    if 2 * m > 0.28 * n * (n - 1) and n > 12:
        # Relabel by ascending degree so complement degrees descend with
        # bit position; colouring then grabs strong vertices first.
        order = sorted(range(n), key=lambda v: adj[v].bit_count())
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        full = (1 << n) - 1
        comp = [0] * n
        for i, v in enumerate(order):
            mask = 0
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                mask |= 1 << pos[lsb.bit_length() - 1]
                nb &= ~lsb
            comp[i] = full & ~mask & ~(1 << i)
        return n - max_clique_size(comp, n)
    return min_cover_sparse(adj, n)


def solve_graph(n, edges):
    if n == 0 or not edges:
        return 0
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    # Split into connected components: covers add up, and small
    # components are exponentially cheaper than the whole graph.
    seen = 0
    total = 0
    for s in range(n):
        if seen >> s & 1 or adj[s] == 0:
            seen |= 1 << s
            continue
        comp_mask = 0
        stack = [s]
        seen |= 1 << s
        while stack:
            v = stack.pop()
            comp_mask |= 1 << v
            nb = adj[v] & ~seen
            while nb:
                lsb = nb & -nb
                seen |= lsb
                stack.append(lsb.bit_length() - 1)
                nb &= ~lsb
        verts = []
        m2 = comp_mask
        while m2:
            lsb = m2 & -m2
            verts.append(lsb.bit_length() - 1)
            m2 &= ~lsb
        if len(verts) == n:
            m_edges = sum(a.bit_count() for a in adj) // 2
            return solve_component(adj, n, m_edges)
        pos = {v: i for i, v in enumerate(verts)}
        sub = [0] * len(verts)
        m_edges = 0
        for i, v in enumerate(verts):
            mask = 0
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                mask |= 1 << pos[lsb.bit_length() - 1]
                nb &= ~lsb
            sub[i] = mask
            m_edges += mask.bit_count()
        total += solve_component(sub, len(verts), m_edges // 2)
    return total


def main():
    data = None
    out_path = None
    try:
        names = [f for f in os.listdir('/input') if f.endswith('.in')]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open('/input/' + name, 'rb') as fh:
            data = fh.read()
        out_path = '/output/' + name[:-3] + '.out'
    else:
        data = sys.stdin.buffer.read()

    nums = list(map(int, data.split()))
    if not nums:
        result = b''
    else:
        t = nums[0]
        i = 1
        lines = []
        for _ in range(t):
            if i + 1 >= len(nums):
                break
            n, m = nums[i], nums[i + 1]
            i += 2
            edges = []
            for _ in range(m):
                edges.append((nums[i], nums[i + 1]))
                i += 2
            lines.append(str(solve_graph(n, edges)))
        result = ('\n'.join(lines) + ('\n' if lines else '')).encode()

    if out_path is not None:
        os.makedirs('/output', exist_ok=True)
        with open(out_path, 'wb') as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(result)


if __name__ == '__main__':
    main()
