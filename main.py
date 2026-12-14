# SPDX-License-Identifier: MIT
# Revised after local checks: kit examples and brute-force comparison exact, solver unchanged.
"""Exact minimum vertex cover size for a batch of undirected graphs.

Reads the single batch file in /input and writes one answer per graph to
/output/<id>.out.  Minimum vertex cover = N - maximum independent set (MIS),
computed exactly per connected component:

* bipartite components: Koenig's theorem via maximum matching;
* other components: branch-and-reduce MIS search over Python-int bitmasks
  (degree-0/1 kernelisation, degree-2 folding, component splitting) with a
  greedy independent-set lower bound and a greedy clique-cover upper bound.
"""
import os
import sys

sys.setrecursionlimit(10000)


def split_components(adj, mask):
    """Yield the connected-component vertex masks of the subgraph on mask."""
    while mask:
        frontier = mask & -mask
        mask ^= frontier
        comp = 0
        while frontier:
            comp |= frontier
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & mask
            mask &= ~frontier
        yield comp


def bipartite_mis(adj, mask):
    """MIS size if the (connected) component is bipartite, else None."""
    color = [-1] * len(adj)
    left = []
    start = (mask & -mask).bit_length() - 1
    color[start] = 0
    stack = [start]
    seen_count = 0
    while stack:
        v = stack.pop()
        seen_count += 1
        if color[v] == 0:
            left.append(v)
        nb = adj[v] & mask
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            c = color[u]
            if c < 0:
                color[u] = color[v] ^ 1
                stack.append(u)
            elif c == color[v]:
                return None
    if seen_count != mask.bit_count():
        return None  # not one component; caller splits first
    # Maximum matching from the left colour class (Kuhn augmenting paths).
    match_r = [-1] * len(adj)

    def augment(v, seen):
        nb = adj[v] & mask
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if seen[u]:
                continue
            seen[u] = True
            w = match_r[u]
            if w < 0 or augment(w, seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in left:
        if augment(v, [False] * len(adj)):
            matching += 1
    return mask.bit_count() - matching


def greedy_lb(adj, mask):
    """Best of a few greedy independent sets (a lower bound on the MIS)."""
    best = 0
    # Dynamic minimum-degree greedy, ties broken toward low / high index.
    for prefer_high in (False, True):
        rest = mask
        count = 0
        while rest:
            m = rest
            best_v = -1
            best_d = 99
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & rest).bit_count()
                if d < best_d or (prefer_high and d == best_d):
                    best_d = d
                    best_v = v
            count += 1
            rest &= ~((1 << best_v) | adj[best_v])
        if count > best:
            best = count
    # Static degree order greedy.
    verts = []
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        verts.append(((adj[v] & mask).bit_count(), v))
    verts.sort()
    blocked = 0
    count = 0
    for _, v in verts:
        if not (blocked >> v) & 1:
            count += 1
            blocked |= (1 << v) | adj[v]
    return best if best > count else count


def clique_cover_ub(adj, mask):
    """Greedy partition into cliques: an upper bound on the MIS size."""
    count = 0
    m = mask
    while m:
        count += 1
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        cand = m & adj[v]
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            m ^= b
            cand &= adj[v]
    return count


def mis_exact(adj, mask):
    """Exact maximum independent set size of the subgraph on mask."""
    if not mask:
        return 0
    bip = bipartite_mis(adj, mask)
    if bip is not None:
        return bip
    best = [greedy_lb(adj, mask)]
    if clique_cover_ub(adj, mask) <= best[0]:
        return best[0]

    def rec(adj, mask, cur):
        # Kernelise: degree <= 1 vertices join the set; degree-2 vertices
        # whose neighbours are non-adjacent are folded into one vertex.
        while mask:
            m = mask
            max_d = -1
            max_v = -1
            low_v = -1
            low_d = 99
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                d = (adj[v] & mask).bit_count()
                if d > max_d:
                    max_d = d
                    max_v = v
                if d < low_d:
                    low_d = d
                    low_v = v
            if low_d <= 1:
                cur += 1
                mask &= ~((1 << low_v) | adj[low_v])
                continue
            if low_d == 2:
                nb = adj[low_v] & mask
                b1 = nb & -nb
                a = b1.bit_length() - 1
                c = (nb ^ b1).bit_length() - 1
                if not (adj[a] >> c) & 1:
                    merged = (adj[a] | adj[c]) & mask & ~(
                        (1 << low_v) | (1 << a) | (1 << c)
                    )
                    new_adj = adj[:]
                    new_adj[low_v] = merged
                    mm = merged
                    while mm:
                        b = mm & -mm
                        u = b.bit_length() - 1
                        mm ^= b
                        new_adj[u] = (adj[u] & ~((1 << a) | (1 << c))) | (
                            1 << low_v
                        )
                    rec(new_adj, mask & ~((1 << a) | (1 << c)), cur + 1)
                    return
            break
        if not mask:
            if cur > best[0]:
                best[0] = cur
            return
        if cur + mask.bit_count() <= best[0]:
            return
        comps = list(split_components(adj, mask))
        if len(comps) > 1:
            total = cur
            for comp in comps:
                total += mis_exact(adj, comp)
            if total > best[0]:
                best[0] = total
            return
        if cur + clique_cover_ub(adj, mask) <= best[0]:
            return
        v = max_v
        rec(adj, mask & ~((1 << v) | adj[v]), cur + 1)  # v in the set
        rec(adj, mask & ~(1 << v), cur)  # v out of the set

    rec(adj, mask, 0)
    return best[0]


def cover_size(adj, n, forced):
    mask = ((1 << n) - 1) & ~forced
    answer = forced.bit_count()
    for comp in split_components(adj, mask):
        answer += comp.bit_count() - mis_exact(adj, comp)
    return answer


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        forced = 0
        for _ in range(m):
            if idx + 1 >= len(nums):
                break
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u == v:
                forced |= 1 << u
            else:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(cover_size(adj, n, forced)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    inputs = [name for name in names if name.endswith(".in")] or names
    if inputs:
        name = sorted(inputs)[0]
        with open("/input/" + name, "rb") as fh:
            result = solve(fh.read())
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        try:
            fh = open("/output/" + out_name, "w")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            fh = open("/output/" + out_name, "w")
        with fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
