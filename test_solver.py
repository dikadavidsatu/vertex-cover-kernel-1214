# SPDX-License-Identifier: MIT
"""Correctness (vs brute force) and benchmark checks for main.py."""
import itertools
import random
import time

from main import cover_size, solve


def brute(adj, n):
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if (adj[u] >> v) & 1]
    for k in range(n + 1):
        for combo in itertools.combinations(range(n), k):
            chosen = set(combo)
            if all(u in chosen or v in chosen for u, v in edges):
                return k
    return n


def random_graph(rng, n, p):
    adj = [0] * n
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < p:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
    return adj


def regular_graph(rng, n, d):
    while True:
        stubs = [i for i in range(n) for _ in range(d)]
        rng.shuffle(stubs)
        adj = [0] * n
        ok = True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (adj[u] >> v) & 1:
                ok = False
                break
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        if ok:
            return adj


def check_random(trials=600):
    rng = random.Random(20261214)
    for trial in range(trials):
        n = rng.randint(1, 16)
        p = rng.choice([0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
        adj = random_graph(rng, n, p)
        got = cover_size(adj, n, 0)
        want = brute(adj, n)
        assert got == want, (trial, n, p, got, want)
    # Structured families with known answers.
    assert solve(b"1\n1 0\n") == "0\n"          # single isolated vertex
    assert solve(b"1\n40 0\n") == "0\n"         # empty graph
    k40 = [((1 << 40) - 1) ^ (1 << i) for i in range(40)]
    assert cover_size(k40, 40, 0) == 39         # complete graph
    petersen = [0] * 10
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                 (5, 7), (7, 9), (9, 6), (6, 8), (8, 5),
                 (0, 5), (1, 6), (2, 7), (3, 8), (4, 9)]:
        petersen[u] |= 1 << v
        petersen[v] |= 1 << u
    assert cover_size(petersen, 10, 0) == 6     # Petersen: alpha = 4
    # Duplicate edges must not change the answer.
    assert solve(b"1\n2 3\n0 1\n0 1\n1 0\n") == "1\n"
    print(f"random-vs-brute: {trials} cases + structured cases OK")


def bench(label, graphs):
    start = time.perf_counter()
    total = sum(cover_size(adj, len(adj), 0) for adj in graphs)
    elapsed = (time.perf_counter() - start) * 1000
    print(f"{label}: {len(graphs)} graphs, {elapsed:.1f} ms, answer sum {total}")


def benchmarks():
    rng = random.Random(42)
    for d in (3, 5):
        bench(f"random regular n=40 d={d}", [regular_graph(rng, 40, d) for _ in range(64)])
    for p in (0.08, 0.5, 0.7):
        bench(f"G(40, {p})", [random_graph(rng, 40, p) for _ in range(64)])
    # Dense bipartite K(20,20) and a 40-vertex path/cycle sanity pair.
    bip = [0] * 40
    for u in range(20):
        for v in range(20, 40):
            bip[u] |= 1 << v
            bip[v] |= 1 << u
    bench("K(20,20)", [bip] * 64)


if __name__ == "__main__":
    check_random()
    benchmarks()
