"""Finite certificates for the path-partition reductions. Run with Python 3."""

from itertools import product
import networkx as nx


def selector():
    s = nx.path_graph(8)
    s.add_edges_from([(0, 5), (1, 6)])
    return s


def gate():
    g = nx.complete_bipartite_graph(3, 3)
    g.remove_edge(0, 3)
    return g


def module():
    g = nx.disjoint_union(selector(), selector())
    g.add_nodes_from(range(16, 20))
    g.add_edges_from([(16, 7), (16, 3), (18, 7), (19, 15), (19, 11), (17, 15)])
    for t in range(3):
        k = 20 + 6 * t
        g = nx.disjoint_union(g, gate())
        g.add_edges_from([(16 + t, k), (k + 3, 17 + t)])
    return g


def bipartite_lift(graph):
    """The 38-vertex replacement with local edges filling unused ports."""
    g = nx.Graph()
    H = module()
    ports = {v: {w: 2 * i for i, w in enumerate(graph[v])} for v in graph}
    for v in graph:
        g.add_edges_from(((v, i), (v, j)) for i, j in H.edges)
        for w in graph[v]:
            g.add_edge((v, 8 + ports[v][w]), (w, ports[w][v]))
        for i in range(graph.degree(v), 3):
            g.add_edge((v, 2 * i), (v, 2 * i + 8))
    return g


def table(g, ports, score):
    """Exhaust all linear forests and all subsets of external links.
    Each entry is the minimum total degree deficiency at the given score.
    No state assumes that separate local paths can be safely joined outside.
    """
    vals = {}
    for bitset in product((0, 1), repeat=len(g.edges)):
        h = nx.Graph()
        h.add_nodes_from(g)
        h.add_edges_from(e for b, e in zip(bitset, g.edges) if b)
        if max(dict(h.degree).values()) > 2 or not nx.is_forest(h):
            continue
        for bits in product((0, 1), repeat=len(ports)):
            d = dict(h.degree)
            for b, v in zip(bits, ports):
                d[v] += b
            if max(d.values()) > 2:
                continue
            deficit = 2 * len(g) - sum(d.values())
            key = score(bits)
            vals[key] = min(vals.get(key, 100), deficit)
    return vals


def check():
    H = module()
    assert len(H) == 38 and nx.is_bipartite(H)
    assert {x for x, d in H.degree if d == 2} == {0, 2, 4, 8, 10, 12}
    assert all(2 <= d <= 3 for v, d in H.degree)
    paths = [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [2, 3, 4, 5, 0, 1, 6, 7],
        [4, 3, 2, 1, 0, 5, 6, 7],
    ]
    spine = [16]
    for i in range(3):
        spine.extend(20 + 6 * i + x for x in [0, 4, 1, 5, 2, 3])
        spine.append(17 + i)
    for p, q in product(paths, repeat=2):
        path = p + spine + [v + 8 for v in reversed(q)]
        assert set(path) == set(H) and nx.is_simple_path(H, path)
    S = table(selector(), [0, 2, 4, 3, 7, 7], lambda b: (sum(b[:3]), sum(b[3:])))
    assert all(k <= r + h for (k, r), h in S.items())
    T = table(gate(), [0, 3], sum)
    assert T == {0: 2, 1: 1, 2: 0}
    print("All nine traversals passed. Selector local minima", sorted(S.items()))
    print("Gate local minima", sorted(T.items()))
    count = 0
    for g in nx.graph_atlas_g():
        if 3 <= len(g) and max(dict(g.degree).values()) <= 3 and nx.is_connected(g):
            h = bipartite_lift(g)
            assert len(h) == 38 * len(g) and nx.is_connected(h) and nx.is_bipartite(h)
            assert all(d == 3 for _, d in h.degree)
            count += 1
    print(
        "Structural checks passed on",
        count,
        "connected subcubic atlas graphs on 3 to 7 vertices.",
    )


if __name__ == "__main__":
    check()
