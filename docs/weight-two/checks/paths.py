"""Construct a short path partition in a simple connected bipartite cubic graph.
Requires Python >=3.10 and NetworkX >=3.2. Vertices can be arbitrary hashables.
"""

import networkx as nx
from itertools import combinations
from collections import Counter


def matching(g):
    return nx.max_weight_matching(g, maxcardinality=True, weight=None)


def factor(g):
    """Construct a square-free 2-factor by the Kano--Lee--Suzuki induction."""
    h = g.copy()
    stack = []
    while True:
        M = nx.bipartite.maximum_matching(h)
        F = h.copy()
        F.remove_edges_from(M.items())
        D = next((c for c in nx.connected_components(F) if len(c) == 4), None)
        if D is None:
            break
        a, b, c, d = nx.cycle_basis(F.subgraph(D))[0]
        x, y = object(), object()
        X = {M[a]: a, M[c]: c}
        Y = {M[b]: b, M[d]: d}
        stack.append((x, y, X, Y))
        h.remove_nodes_from(D)
        h.add_edges_from([(x, y)] + [(x, u) for u in X] + [(y, u) for u in Y])
    while stack:
        x, y, X, Y = stack.pop()
        if F.has_edge(x, y):
            (s,) = set(F[x]) - {y}
            (t,) = set(F[y]) - {x}
            (u,) = set(X) - {s}
            (w,) = set(Y) - {t}
            nx.add_path(F, [s, X[s], Y[w], X[u], Y[t], t])
        else:
            s, u = X
            t, w = Y
            F.remove_nodes_from([x, y])
            if nx.has_path(F, s, t):
                t, w = w, t
            nx.add_path(F, [s, X[s], Y[t], t])
            nx.add_path(F, [u, X[u], Y[w], w])
        F.remove_nodes_from([x, y])
    assert all(F.degree(v) == 2 for v in g)
    assert all(g.has_edge(u, v) for u, v in F.edges)
    assert all(len(c) >= 6 for c in nx.connected_components(F))
    return F


def gallai(q):
    mu = len(matching(q))
    D = {x for x in q if len(matching(q.subgraph(set(q) - {x}))) == mu}
    A = set(nx.node_boundary(q, D))
    C = set(q) - D - A
    return A, list(nx.connected_components(q.subgraph(D))), C


def assign(A, R, N):
    h = nx.Graph()
    h.add_nodes_from(A)
    h.add_edges_from((a, i) for a in sorted(A) for i in sorted(N[a] & R))
    M = nx.bipartite.maximum_matching(h, top_nodes=A)
    return {a: M[a] for a in A} if A <= M.keys() else None


def small_set(A, R, N):
    """Minimize |N(S)|-|S| subject to two prescribed members by minimum cut."""
    for a in sorted(A):
        if len(N[a] & R) == 1:
            return {a}
    candidate = set()
    for a, b in combinations(sorted(A), 2):
        f = nx.DiGraph()
        inf = 1 + len(A) + len(R)
        for x in sorted(A):
            f.add_edge("source", x, capacity=inf if x in {a, b} else 1)
            for i in sorted(N[x] & R):
                f.add_edge(x, i, capacity=inf)
        for i in sorted(R):
            f.add_edge(i, "sink", capacity=1)
        v, (left, _) = nx.minimum_cut(f, "source", "sink")
        if v == len(A):
            return A & left
        if v == len(A) + 1:
            candidate = A & left
    return candidate


def partition(g, F=None, stats=None):
    """Return lists of vertices along disjoint paths. Optional F is a square-free 2-factor."""
    assert not g.is_multigraph() and not g.is_directed()
    assert nx.is_connected(g) and nx.is_bipartite(g)
    assert all(d == 3 for _, d in g.degree)
    if stats is None:
        stats = Counter()
    F = factor(g) if F is None else F.copy()
    cycles = nx.cycle_basis(F)
    assert set(F) == set(g) and all(d == 2 for _, d in F.degree)
    assert all(len(c) >= 6 for c in cycles) and all(g.has_edge(*e) for e in F.edges)
    ind = {v: i for i, c in enumerate(cycles) for v in c}
    mate = {v: next(iter(set(g[v]) - set(F[v]))) for v in g}
    q = nx.Graph()
    q.add_nodes_from(range(len(cycles)))
    links = {}
    for v, w in mate.items():
        i, j = ind[v], ind[w]
        if i != j:
            q.add_edge(i, j)
            links[i, j] = v, w
    A, parts, C = gallai(q)
    centers = A.copy()
    R = {-i - 1 for i in range(len(parts))}
    owner = {v: -i - 1 for i, c in enumerate(parts) for v in c}
    comp = {i: parts[-i - 1] for i in R}
    N = {a: {owner[j] for j in q[a] if j in owner} for a in A}
    ports = {
        a: {v: owner[ind[mate[v]]] for v in cycles[a] if ind[mate[v]] in owner}
        for a in A
    }
    out = F.copy()

    def cut(j, v=None):
        if v is None:
            v = cycles[j][0]
        out.remove_edge(v, next(iter(F[v])))

    def pair_off(V):
        M = matching(q.subgraph(V))
        assert 2 * len(M) == len(V)
        for i, j in M:
            u, v = links[i, j]
            cut(i, u)
            cut(j, v)
            out.add_edge(u, v)

    def expose(i, v=None):
        j = min(comp[i]) if v is None else ind[mate[v]]
        assert j in comp[i]
        pair_off(comp[i] - {j})
        if v is None:
            cut(j)
        else:
            cut(j, mate[v])
            out.add_edge(v, mate[v])

    def finish(S, T):
        M = assign(S, T, N)
        assert M is not None
        for a, i in M.items():
            v = next(x for x in ports[a] if ports[a][x] == i)
            # A previously inserted six-cycle may have changed one incident edge.
            out.remove_edge(v, next(iter(out[v])))
            expose(i, v)
        for i in T - set(M.values()):
            expose(i)
        A.difference_update(S)
        R.difference_update(T)

    def step():
        S = small_set(A, R, N)
        if S:
            stats["freeze"] += 1
            T = set().union(*(N[a] & R for a in S))
            centers.difference_update(S)
            finish(S, T)
            return True
        for a in sorted(centers):
            for u, v in F.subgraph(cycles[a]).edges:
                i, j = ports[a].get(u), ports[a].get(v)
                if i not in R or j not in R:
                    continue
                if i != j:
                    if assign(A - {a}, R - {i, j}, N) is None:
                        stats["obstruction"] += 1
                        continue
                    stats["first_cut" if a in A else "more_cuts"] += 1
                    out.remove_edge(u, v)
                    expose(i, u)
                    expose(j, v)
                    R.difference_update([i, j])
                    A.discard(a)
                    return True
                b = ind[mate[u]]
                if (
                    len(comp[i]) == 1
                    and len(cycles[b]) == 6
                    and sum(ind[mate[x]] != b for x in cycles[b]) == 2
                ):
                    stats["insert"] += 1
                    p = nx.all_simple_paths(
                        g.subgraph(cycles[b]), mate[u], mate[v], cutoff=5
                    )
                    path = next(z for z in p if len(z) == 6)
                    out.remove_edge(u, v)
                    out.remove_edges_from(list(out.subgraph(cycles[b]).edges))
                    nx.add_path(out, [u] + path + [v])
                    R.remove(i)
                    return True
        return False

    pair_off(C)
    while step():
        pass
    finish(A.copy(), R.copy())
    assert nx.is_forest(out) and max(dict(out.degree).values()) <= 2
    ans = []
    for c in nx.connected_components(out):
        start = next(v for v in c if out.degree(v) <= 1)
        ans.append(list(nx.dfs_preorder_nodes(out, source=start)))
    assert sorted(map(len, ans)) and sum(map(len, ans)) == len(g)
    assert all(g.has_edge(u, v) for p in ans for u, v in zip(p, p[1:]))
    assert len(ans) <= ((len(g) + 9) // 10 if len(g) < 20 else len(g) // 10)
    return ans


def edge_order(g, paths):
    """Order the edges of g by inserting leftover edges at a visited endpoint."""
    used = {frozenset((v, w)) for p in paths for v, w in zip(p, p[1:])}
    extra = {v: [] for v in g}
    for v, w in g.edges:
        if frozenset((v, w)) not in used:
            extra[v].append((v, w))
    order = []
    for p in paths:
        for j, v in enumerate(p):
            if j:
                order.append((p[j - 1], v))
            order.extend(extra[v])
    assert len(order) == g.number_of_edges()
    return order


def high_girth_partition(g, F=None):
    """Use a maximum matching of the contracted cycles as in the girth bound.
    On nonbipartite input the caller supplies a 2-factor F.
    """
    assert not g.is_multigraph() and not g.is_directed()
    assert nx.is_connected(g) and not nx.has_bridges(g)
    assert all(d == 3 for _, d in g.degree)
    girth = 2 * (int(nx.girth(g)) // 2)
    assert girth >= 6
    if F is None:
        assert nx.is_bipartite(g)
        F = factor(g)
    assert set(F) == set(g) and all(d == 2 for _, d in F.degree)
    assert all(g.has_edge(*e) for e in F.edges)
    cycles = nx.cycle_basis(F)
    ind = {v: i for i, c in enumerate(cycles) for v in c}
    q = nx.Graph()
    q.add_nodes_from(range(len(cycles)))
    for v, w in g.edges:
        if ind[v] != ind[w]:
            q.add_edge(ind[v], ind[w], link=(v, w))

    def opened(v):
        c = cycles[ind[v]]
        i = c.index(v)
        return c[i:] + c[:i]

    result = []
    remaining = set(q)
    for i, j in matching(q):
        v, w = q[i][j]["link"]
        result.append(opened(v)[::-1] + opened(w))
        remaining.difference_update([i, j])
    result.extend(cycles[i] for i in remaining)
    t = 2 * girth - 2
    assert len(result) <= (len(g) + t - 1) // t
    if len(g) >= (girth - 1) ** 2:
        assert len(result) <= len(g) // t
    return result
