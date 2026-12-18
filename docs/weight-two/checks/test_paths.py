"""Seeded smoke tests and adversarial quotient graphs for paths.py."""

import random
from collections import Counter
from itertools import permutations
import networkx as nx
from paths import partition, edge_order

rng = random.Random(1729)
stats = Counter()
ncase = 0


def check(g, F=None):
    global ncase
    paths = partition(g, F, stats)
    assert set(g) == set().union(*map(set, paths))
    order = edge_order(g, paths)
    assert {frozenset(e) for e in order} == {frozenset(e) for e in g.edges}
    assert sum(
        not set(e) & set(f) for e, f in zip(order, order[1:] + order[:1])
    ) <= len(paths)
    ncase += 1


def blocks(words, leaves):
    # Each listed symbol is one six-cycle leaf. A hub word gives leaf names at
    # consecutive positions. Use both parities equally often for each name.
    F = nx.Graph()
    G = nx.Graph()
    for j in range(leaves):
        nx.add_cycle(F, [(j, x) for x in range(6)])
    for i, w in enumerate(words):
        nx.add_cycle(F, [(leaves + i, x) for x in range(len(w))])
    G = F.copy()
    for j in range(leaves):
        sites = [
            (leaves + i, x)
            for i, w in enumerate(words)
            for x, k in enumerate(w)
            if k == j
        ]
        ev = [v for v in sites if v[1] % 2 == 0]
        od = [v for v in sites if v[1] % 2]
        assert len(ev) == len(od)
        for k, x in enumerate(ev):
            G.add_edge(x, (j, 2 * k + 3 if k < 2 else 1))
        for k, x in enumerate(od):
            G.add_edge(x, (j, 2 * k))
        for k in range(len(ev), 3):
            G.add_edge((j, 2 * k), (j, (2 * k + 3) % 6))
    assert nx.is_bipartite(G) and all(d == 3 for _, d in G.degree)
    check(G, F)


def quotient(words):
    # Named contacts, 'x' = internal chord, one pair per label.
    F = nx.Graph()
    sites = {}
    for i, w in enumerate(words):
        nx.add_cycle(F, [(i, x) for x in range(len(w))])
    G = F.copy()
    for i, w in enumerate(words):
        for x, k in enumerate(w):
            if k == "x":
                assert w[(x + len(w) // 2) % len(w)] == "x"
                G.add_edge((i, x), (i, (x + len(w) // 2) % len(w)))
            elif k in sites:
                G.add_edge(sites[k], (i, x))
            else:
                sites[k] = (i, x)
    check(G, F)


for n in [3, 4, 5]:
    first = list(range(n))
    for second in permutations(first):
        if any(i == j for i, j in zip(first, second)):
            continue
        for third in permutations(first):
            if any(k in (i, j) for i, j, k in zip(first, second, third)):
                continue
            g = nx.Graph()
            for perm in [first, second, third]:
                g.add_edges_from((i, n + j) for i, j in enumerate(perm))
            if nx.is_connected(g):
                check(g)

for n in range(6, 43):
    for _ in range(12):
        while True:
            g = nx.Graph()
            for k in range(3):
                p = list(range(n))
                rng.shuffle(p)
                while any(g.has_edge(i, n + j) for i, j in enumerate(p)):
                    rng.shuffle(p)
                g.add_edges_from((i, n + j) for i, j in enumerate(p))
            if nx.is_connected(g):
                break
        check(g)

for k in range(3, 19):
    for _ in range(20):
        a = list(range(k))
        b = a[:]
        rng.shuffle(b)
        blocks([[e for pair in zip(a, b) for e in pair]], k)
blocks([[0, 0, 1, 1, 2, 2]], 3)
blocks([[0, 1, 0, 1, 2, 2], [1, 0, 1, 0, 3, 3]], 4)
# Hub 0 only sees labels a,b. Hub 1 sees a,b adjacent and four other leaves.
quotient(
    ["axxbxx", "cdEFGHIJKL", "dxxaxx", "bxxcxx", "JxxExx", "IxxFxx", "LxxGxx", "KxxHxx"]
)
# Two adjacent contacts that cannot be paired without violating Hall.
for k in range(10):
    w = "cdEFGHIJKL"
    w = w[k:] + w[:k]
    if k % 2 == 0:
        quotient(
            ["axxbxx", w, "dxxaxx", "bxxcxx", "JxxExx", "IxxFxx", "LxxGxx", "KxxHxx"]
        )
print(ncase, "instances passed.", dict(sorted(stats.items())))
