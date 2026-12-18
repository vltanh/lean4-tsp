"""Build the SAT construction, check its degrees, cuts and assignment circuits.

The gate host here is K(d,d). The tests therefore use girth bound four.
No inference about asymptotic hardness relies on a finite sample.
"""

from itertools import product
import networkx as nx


def instance(clauses, n, d, r, k):
    """Return graph, one edge set per branch, and the junction pairs."""
    assert n >= 3 and n % 2 and d >= 4 and d % 2 == 0 and r > 0 and r % 2
    assert k > 0
    assert all(len(c) == 3 and all(1 <= abs(x) <= n for x in c) for c in clauses)
    G = nx.Graph()
    branches, terminals, first = {}, [], []

    def node():
        v = len(G)
        G.add_node(v)
        return v

    def join(a, b, kind=None):
        assert a != b and not G.has_edge(a, b)
        G.add_edge(a, b, kind=kind)

    def gate():
        x, y = [node() for _ in range(d)], [node() for _ in range(d)]
        for a, b in product(x, y):
            if a != x[0] or b != y[0]:
                join(a, b)
        return x[0], y[0]

    def force(a, b, reps=1):
        for _ in range(reps):
            u, v = gate()
            join(a, u)
            join(b, v)

    for copy in range(k):
        v = [node() for _ in range(n + 1)]
        s, t = v[0], v[-1]
        terminals.append((s, t))
        guards = []
        cycles = [[] for _ in clauses]
        for i, sign in product(range(n), (1, -1)):
            lit = sign * (i + 1)
            sites = []
            groups = [guards] * 4 + [
                cycles[j] for j, c in enumerate(clauses) for x in c if x == lit
            ]
            for group in groups:
                pair = [node(), node()]
                sites.extend(pair)
                # White first on the backbone and black first in clauses.
                if (i % 2 == 1) == (group is guards):
                    pair.reverse()
                group.extend(pair)
                force(*pair, d - 4)
            chain = [v[i], *sites, v[i + 1]]
            key = copy, lit
            branches[key] = list(zip(chain, chain[1:]))
            for a, b in branches[key]:
                join(a, b, key)
        for C in cycles:
            assert len(C) == 6
            for a, b in zip(C, C[1:] + C[:1]):
                force(a, b)
        for a, b in zip(guards, guards[1:] + [t]):
            force(a, b)
        first.append((s, guards[0]))
        for i in range(1, n, 2):
            force(v[i], v[i + 1], d - 4)
        if r == 1:
            for w in [s, t]:
                join(w, node(), "leaf")
            force(s, t, d - 4)
        else:
            force(s, t, r - 3)
    for (s, _), (_, a) in zip(first, first[1:] + first[:1]):
        u, v = gate()
        w, z = gate()
        join(s, u)
        join(v, w)
        join(z, a)
    return G, branches, terminals


def checks():
    signs = list(product((1, -1), repeat=3))
    clauses = [(a, 2 * b, 3 * c) for a, b, c in signs]
    cases = orders = 0
    for d, r, k in product((4, 6), (1, 3, 5), (1, 2, 3)):
        for phi in (clauses, clauses[1:], [(1, 1, -2), (-1, 2, 3)]):
            G, branches, ends = instance(phi, 3, d, r, k)
            assert nx.is_connected(G) and nx.is_bipartite(G)
            assert sum(q == r for _, q in G.degree) == 2 * k
            assert all(q in (d, r) for _, q in G.degree)
            if r >= 3:
                assert nx.is_biconnected(G)
            if r == d - 1:
                H = G.copy()
                H.add_edges_from(ends)
                assert nx.is_bipartite(H) and all(q == d for _, q in H.degree)
                assert nx.is_eulerian(H)
                if k == 1:
                    assert nx.has_eulerian_path(G)
            # Contract each connected component of the forced subgraph.
            F = nx.Graph((a, b) for a, b, c in G.edges(data="kind") if c is None)
            F.add_nodes_from(v for v, q in G.degree if q != 1)
            group = {x: i for i, S in enumerate(nx.connected_components(F)) for x in S}
            odds = {v for v, q in F.degree if q % 2}
            for values in signs:
                sat = all(any(values[abs(x) - 1] * x > 0 for x in c) for c in phi)
                T = nx.Graph()
                T.add_nodes_from(group.values())
                odd = odds.copy()
                for i, j in product(range(k), range(3)):
                    for a, b in branches[i, (j + 1) * values[j]]:
                        T.add_edge(group[a], group[b])
                        odd.symmetric_difference_update([a, b])
                assert not odd
                assert nx.is_connected(T) == sat
                orders += 1
            cases += 1
    print(cases, "SAT graph checks and", orders, "assignment circuit checks passed.")


if __name__ == "__main__":
    checks()
