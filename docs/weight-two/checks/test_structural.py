"""Checks for the optional path, chain reduction and the LP perturbation."""

from itertools import combinations
from functools import lru_cache
import networkx as nx
from ordering import optimal_order, breaks, chains as decompose


def switches():
    count = 0
    for n in range(3, 102, 2):
        for offset in (0, 1):
            H = nx.Graph()
            H.add_edges_from((~i, (i + 2) % n) for i in range(n))
            H.add_edges_from((~i, i + offset) for i in range(n - 1))
            exit_port = n - 1 if offset == 0 else 0
            assert nx.is_connected(H) and len(H) == 2 * n
            assert {v for v, d in H.degree if d == 1} == {~(n - 1), exit_port}
            assert all(1 <= d <= 2 for _, d in H.degree)
            count += 1
    print(count, "alternating paths passed.")


def exact_breaks(H):
    """Exact costs by subset DP. Cyclic orders can start with edge zero."""
    E = [set(e) for e in H.edges]
    allmask = (1 << len(E)) - 1

    @lru_cache(None)
    def value(i, mask, cyclic):
        if not mask:
            return int(cyclic and E[i].isdisjoint(E[0]))
        return min(
            int(E[i].isdisjoint(E[j])) + value(j, mask ^ (1 << j), cyclic)
            for j in range(len(E))
            if mask & (1 << j)
        )

    return value(0, allmask ^ 1, True), min(
        value(i, allmask ^ (1 << i), False) for i in range(len(E))
    )


def shorten(H):
    K = nx.Graph()
    for path in decompose(H):
        if len(path) > 5:
            path = path[:4] + path[-1:]
        nx.add_path(K, path)
    return K


def compare(H):
    target = exact_breaks(H)
    assert target == exact_breaks(shorten(H))
    for cyclic, answer in zip((True, False), target):
        assert breaks(optimal_order(H, cyclic), cyclic) == answer


def chains():
    count = 0
    for H in nx.graph_atlas_g():
        if len(H) < 2 or not nx.is_connected(H) or H.number_of_edges() > 10:
            continue
        if any(d != 2 and d % 2 == 0 for _, d in H.degree) or all(
            d == 2 for _, d in H.degree
        ):
            continue
        K = shorten(H)
        if K.number_of_edges() != H.number_of_edges():
            compare(H)
            count += 1
    for length in (5, 6):
        for loop in (False, True):
            for tail in (1, 2, 3, 4):
                H = nx.Graph()
                nx.add_path(H, list(range(length)) + [0 if loop else length])
                nx.add_path(H, [0] + list(range(20, 20 + tail)))
                if not loop:
                    H.add_edge(0, 50)
                compare(H)
                count += 1
    J = nx.Graph()
    nx.add_cycle(J, range(5))
    nx.add_cycle(J, range(5, 10))
    J.add_edge(0, 5)
    compare(J)
    count += 1
    print(count, "strict chain shortenings matched both exact optima.")


def perturbation(G):
    # Build the set of edges lying in two-edge cuts by direct deletion.
    free = G.copy()
    for a, b in combinations(G.edges, 2):
        H = G.copy()
        H.remove_edges_from([a, b])
        if not nx.is_connected(H):
            free.remove_edges_from([a, b])
    cycle = nx.cycle_basis(free)[0]
    # Scale by four. Perturb the certificate by 1/4, independently
    # verifying all cut lower bounds through the global minimum cut.
    H = nx.Graph()
    for v, w in G.edges:
        H.add_edge((v, w), (w, v), weight=4)
    for v in G:
        nx.add_cycle(H, [(v, w) for w in G[v]], weight=2)
    for i, v in enumerate(cycle):
        u, w = cycle[i - 1], cycle[(i + 1) % len(cycle)]
        H[(v, w)][(w, v)]["weight"] -= 1
        H[(v, u)][(v, w)]["weight"] += 1
    assert all(d == 8 for _, d in H.degree(weight="weight"))
    assert nx.stoer_wagner(H)[0] == 8
    return free.number_of_edges() < G.number_of_edges()


def lp():
    count = cuts = 0
    for G in [
        nx.complete_bipartite_graph(3, 3),
        nx.complete_graph(4),
        nx.petersen_graph(),
        nx.cubical_graph(),
    ]:
        H = G.copy()
        for _ in range(4):
            cuts += perturbation(H)
            count += 1
            a, b = next(iter(H.edges))
            u, v = next(iter(G.edges))
            n = len(H)
            H = nx.disjoint_union(H, G)
            H.remove_edges_from([(a, b), (u + n, v + n)])
            H.add_edges_from([(a, v + n), (b, u + n)])
    print(
        count,
        "perturbed LP points passed, including",
        cuts,
        "roots with two-edge cuts.",
    )


def projected_lp():
    """Scale by 6 to check box directions and half-integral solutions exactly."""
    count = 0
    double = nx.disjoint_union(nx.complete_graph(4), nx.complete_graph(4))
    double.remove_edges_from([(0, 1), (4, 5)])
    double.add_edges_from([(0, 4), (1, 5)])
    for G in [nx.complete_graph(4), nx.complete_bipartite_graph(3, 3), double]:
        free = G.copy()
        for a, b in combinations(G.edges, 2):
            H = G.copy()
            H.remove_edges_from([a, b])
            if not nx.is_connected(H):
                free.remove_edges_from([a, b])
        keys = {frozenset(e) for e in free.edges}
        cases = [{e: 2} for e in keys] + [{e: 2 for e in keys}]
        if len(keys) == G.number_of_edges():
            basis = nx.cycle_basis(G)
            for mask in range(1 << len(basis)):
                S = set()
                for i, C in enumerate(basis):
                    if mask & (1 << i):
                        S.symmetric_difference_update(
                            frozenset((u, v)) for u, v in zip(C, C[1:] + C[:1])
                        )
                cases.append({e: 3 for e in S})
        for z in cases:
            H = nx.Graph()
            for u, v in G.edges:
                H.add_edge((u, v), (v, u), weight=6 - z.get(frozenset((u, v)), 0))
            for u in G:

                def loss(x):
                    return z.get(frozenset((u, x)), 0)

                for v, w in combinations(G[u], 2):
                    (x,) = set(G[u]) - {v, w}
                    numerator = 6 + loss(v) + loss(w) - loss(x)
                    assert numerator % 2 == 0 and 0 <= numerator <= 12
                    H.add_edge((u, v), (u, w), weight=numerator // 2)
            assert all(d == 12 for _, d in H.degree(weight="weight"))
            assert nx.stoer_wagner(H)[0] == 12
            count += 1
    print(count, "box and even-subgraph LP tests passed.")


if __name__ == "__main__":
    switches()
    chains()
    lp()
    projected_lp()
