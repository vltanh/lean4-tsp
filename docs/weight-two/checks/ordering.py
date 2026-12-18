"""Exact orders using the chain reduction. Input is a connected simple graph."""

from functools import lru_cache
import networkx as nx


def breaks(order, cyclic):
    steps = order[1:] + (order[:1] if cyclic else [])
    return sum(set(e).isdisjoint(f) for e, f in zip(order, steps))


def chains(H):
    """Partition the edges into maximal chains (including returning chains)."""
    seen = set()
    for u in H:
        if H.degree(u) == 2:
            continue
        for v in H[u]:
            if frozenset((u, v)) in seen:
                continue
            path = [u, v]
            seen.add(frozenset((u, v)))
            while H.degree(v) == 2:
                w = next(w for w in H[v] if w != path[-2])
                seen.add(frozenset((v, w)))
                path.append(w)
                v = w
            yield path
    assert len(seen) == H.number_of_edges()


def solve_small(edges, cyclic):
    """Minimize the number of breaks on the shortened instance."""
    n = len(edges)
    cost = [[int(set(e).isdisjoint(f)) for f in edges] for e in edges]

    @lru_cache(None)
    def solve(i, mask):
        if not mask:
            return (cost[i][0] if cyclic else 0, -1)
        return min(
            (cost[i][j] + solve(j, mask ^ (1 << j))[0], j)
            for j in range(n)
            if mask & (1 << j)
        )

    mask = (1 << n) - 1
    v = 0 if cyclic else min(range(n), key=lambda i: solve(i, mask ^ (1 << i))[0])
    out = []
    while v != -1:
        out.append(edges[v])
        mask ^= 1 << v
        v = solve(v, mask)[1]
    solve.cache_clear()
    return out


def optimal_order(H, cyclic=True):
    """Eulerian inputs are immediate. Otherwise only degree two may be even.

    For maximum degree Delta and 2k odd vertices, the subset DP works on
    at most 4*Delta*k entries. It is exponential in the reduced size.
    """
    if (
        H.is_multigraph()
        or H.is_directed()
        or not H
        or not nx.is_connected(H)
        or nx.number_of_selfloops(H)
    ):
        raise ValueError("Expected a connected simple undirected graph")
    odd = sum(d % 2 for _, d in H.degree)
    if not odd:
        return list(nx.eulerian_circuit(H))
    if not cyclic and odd == 2:
        return list(nx.eulerian_path(H))
    if any(d > 2 and d % 2 == 0 for _, d in H.degree):
        raise ValueError("A non-Eulerian input has even degree above two")
    edges, long_chains = [], []
    for path in chains(H):
        full = list(zip(path, path[1:]))
        if len(full) > 4:
            short = full[:2] + [(path[2], path[-2]), full[-1]]
            long_chains.append((short, full))
            edges.extend(short)
        else:
            edges.extend(full)
    order = solve_small(edges, cyclic)
    optimum = breaks(order, cyclic)
    for short, full in long_chains:
        pos = {e: i for i, e in enumerate(order)}
        for j in range(3):
            u, v = pos[short[j]], pos[short[j + 1]]
            if abs(u - v) == 1 or (cyclic and abs(u - v) == len(order) - 1):
                break
        else:
            # The two interior entries would be isolated. Joining them
            # would strictly improve the optimal order.
            raise AssertionError("no consecutive chain adjacency")
        # Expand the used adjacency, preserving both outer edge positions.
        left_first = (u + 1) % len(order) == v
        replacement = full[j + 1 : j + 1 + len(full) - 4]
        for i, e in enumerate(short):
            order[pos[e]] = full[i if i <= j else i + len(full) - 4]
        after = u if left_first else v
        order[after + 1 : after + 1] = replacement if left_first else replacement[::-1]
    assert breaks(order, cyclic) == optimum
    assert len(order) == H.number_of_edges() and {frozenset(e) for e in order} == {
        frozenset(e) for e in H.edges
    }
    return order
