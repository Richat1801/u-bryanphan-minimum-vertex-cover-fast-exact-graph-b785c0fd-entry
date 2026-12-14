"""Exact minimum vertex cover size for a batch of small graphs (N <= 40).

Minimum vertex cover = N_active - maximum independent set (MIS), so the
core is a bitmask branch-and-bound MIS search:

* isolated vertices are dropped, connected components solved separately;
* bipartite components are answered directly by Koenig's theorem
  (cover size = maximum matching size, Kuhn's algorithm);
* otherwise branch and bound over vertex bitmasks with
    - degree <= 1 reductions (such a vertex is always in some MIS),
    - a greedy clique-cover upper bound (an independent set takes at
      most one vertex from each clique of the cover),
    - branching on a maximum-degree vertex (in the set, or out of it),
    - a min-degree greedy incumbent to start pruning immediately.

Input: the only *.in file in $MAKEFUN_INPUT_DIR (fallback /input).
Output: same-stem *.out in $MAKEFUN_OUTPUT_DIR (fallback /output),
one integer per graph.
"""

import os
import sys

sys.setrecursionlimit(10000)


def bipartite_cover(adj, comp):
    """If the component `comp` is bipartite, return its minimum vertex
    cover size (= maximum matching size); otherwise return None."""
    # Two-colour with bitmask frontiers.
    left = 0
    right = 0
    rest = comp
    while rest:
        seed = rest & -rest
        left |= seed
        frontier = seed
        rest &= ~seed
        side = 0  # 0: frontier is in `left`, its neighbours go right
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            nbrs &= comp
            if side == 0:
                if nbrs & left:
                    return None
                frontier = nbrs & ~right
                right |= frontier
            else:
                if nbrs & right:
                    return None
                frontier = nbrs & ~left
                left |= frontier
            rest &= ~frontier
            side ^= 1
    # Kuhn's algorithm: match every left vertex.
    match_r = {}  # right vertex -> left vertex

    def augment(u, seen):
        nbrs = adj[u] & right
        while nbrs:
            b = nbrs & -nbrs
            v = b.bit_length() - 1
            nbrs ^= b
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = 0
    l = left
    while l:
        b = l & -l
        if augment(b.bit_length() - 1, set()):
            matching += 1
        l ^= b
    return matching


def mis_size(adj, comp):
    """Exact maximum independent set size of the induced subgraph on the
    vertex bitmask `comp` (adj[v] = neighbour bitmask of v)."""
    closed = [adj[v] | (1 << v) for v in range(len(adj))]

    # Greedy incumbent: repeatedly take a minimum-degree vertex.
    best = 0
    p = comp
    while p:
        bv = -1
        bd = 100
        q = p
        while q:
            b = q & -q
            v = b.bit_length() - 1
            d = (adj[v] & p).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d <= 1:
                    break
            q ^= b
        best += 1
        p &= ~closed[bv]

    def search(p, cur):
        nonlocal best
        # Degree <= 1 reductions; also find a maximum-degree vertex.
        while True:
            if not p:
                if cur > best:
                    best = cur
                return
            leaf = -1
            bv = -1
            bd = -1
            q = p
            while q:
                b = q & -q
                v = b.bit_length() - 1
                d = (adj[v] & p).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > bd:
                    bd = d
                    bv = v
                q ^= b
            if leaf < 0:
                break
            cur += 1
            p &= ~closed[leaf]
        if cur + p.bit_count() <= best:
            return
        if bd <= 2:
            # Disjoint paths/cycles: exact by component sizes.
            total = cur
            rest = p
            while rest:
                seed = rest & -rest
                seen = seed
                frontier = seed
                while frontier:
                    nbrs = 0
                    f = frontier
                    while f:
                        b = f & -f
                        nbrs |= adj[b.bit_length() - 1]
                        f ^= b
                    frontier = nbrs & rest & ~seen
                    seen |= frontier
                rest &= ~seen
                k = seen.bit_count()
                # A component with a degree < 2 vertex is a path.
                is_path = False
                s = seen
                while s:
                    b = s & -s
                    if (adj[b.bit_length() - 1] & seen).bit_count() < 2:
                        is_path = True
                        break
                    s ^= b
                total += (k + 1) // 2 if is_path else k // 2
            if total > best:
                best = total
            return
        # Greedy clique-cover bound, with early exit past the limit.
        limit = best - cur
        cnt = 0
        rest = p
        while rest:
            cnt += 1
            if cnt > limit:
                break
            cands = rest
            while cands:
                b = cands & -cands
                rest &= ~b
                cands &= adj[b.bit_length() - 1]
        if cur + cnt <= best:
            return
        # Branch on the maximum-degree vertex: out, then in.
        search(p ^ (1 << bv), cur)
        search(p & ~closed[bv], cur + 1)

    search(comp, 0)
    return best


def cover_size(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    if not active:
        return 0
    total = 0
    rest = active
    while rest:
        # Extract one connected component.
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nbrs & rest & ~comp
            comp |= frontier
        rest &= ~comp
        bc = bipartite_cover(adj, comp)
        if bc is not None:
            total += bc
        else:
            total += comp.bit_count() - mis_size(adj, comp)
    return total


_BITS = tuple(1 << i for i in range(40))


def solve(data):
    # Index-based scan over the split tokens: avoids iterator/next()
    # call overhead in the edge loop, the hottest parsing path when a
    # batch carries duplicated edges (up to 1,560 lines per graph).
    toks = data.split()
    if not toks:
        return ""
    t = int(toks[0])
    pos = 1
    bits = _BITS
    out = []
    append = out.append
    for _ in range(t):
        n = int(toks[pos])
        m = int(toks[pos + 1])
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = int(toks[pos])
            v = int(toks[pos + 1])
            pos += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        append(str(cover_size(n, adj)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in sorted(os.listdir(in_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
