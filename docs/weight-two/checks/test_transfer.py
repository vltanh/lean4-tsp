"""Check both path conversions and the triangle LP certificate on atlas graphs."""

import networkx as nx
from gadgets import bipartite_lift
from paths import partition
import random

rng = random.Random(2026)

R = [[0, 1, 2, 3, 4, 5, 6, 7], [2, 3, 4, 5, 0, 1, 6, 7], [4, 3, 2, 1, 0, 5, 6, 7]]
spine = [16]
for i in range(3):
    spine.extend(20 + 6 * i + j for j in [0, 4, 1, 5, 2, 3])
    spine.append(17 + i)


def check(graph, parts):
    assert {x for p in parts for x in p} == set(graph)
    assert sum(map(len, parts)) == len(graph)
    assert all(nx.is_simple_path(graph, p) for p in parts)


def lift(g, parts):
    ans = []
    for p in parts:
        path = []
        for j, v in enumerate(p):
            nbrs = list(g[v])
            i1 = nbrs.index(p[j - 1]) if j else 0
            i2 = nbrs.index(p[j + 1]) if j + 1 < len(p) else 0
            order = R[i1] + spine + [8 + k for k in reversed(R[i2])]
            path.extend((v, k) for k in order)
        ans.append(path)
    return ans


def contract(parts):
    # Link ends are exactly the six ports. Include a link inside the same
    # replacement at each unused index.
    ports = {0, 2, 4, 8, 10, 12}
    words = []
    keep = {}
    for i, p in enumerate(parts):
        word = [p[0][0]]
        for (v, x), (w, y) in zip(p, p[1:]):
            if v != w or (x in ports and y in ports):
                word.append(w)
        for j, v in enumerate(word):
            score = int(j > 0) + int(j + 1 < len(word))
            keep[v] = max(keep.get(v, (-1, -1, -1)), (score, i, j))
        words.append(word)
    out = []
    for i, word in enumerate(words):
        q = []
        for j, v in enumerate(word):
            if keep[v][1:] == (i, j):
                q.append(v)
            elif q:
                out.append(q)
                q = []
        if q:
            out.append(q)
    assert len(out) <= len(parts)
    return out


def greedy(g):
    left = list(g)
    rng.shuffle(left)
    seen = set()
    ret = []
    for v in left:
        if v in seen:
            continue
        p = [v]
        seen.add(v)
        while True:
            opts = [x for x in g[p[-1]] if x not in seen]
            if not opts:
                break
            w = rng.choice(opts)
            p.append(w)
            seen.add(w)
        ret.append(p)
    return ret


def check_lp(g):
    # Twice the proposed x, with min cut checked by Stoer-Wagner.
    H = nx.Graph()
    for v, w in g.edges:
        H.add_edge((v, w), (w, v), weight=2)
    for v in g:
        a, b, c = list(g[v])
        nx.add_cycle(H, [(v, a), (v, b), (v, c)], weight=1)
    assert all(d == 4 for _, d in H.degree(weight="weight"))
    assert nx.stoer_wagner(H)[0] == 4


count = checks = 0
for g in nx.graph_atlas_g():
    if len(g) < 3 or max(dict(g.degree).values()) > 3 or not nx.is_connected(g):
        continue
    H = bipartite_lift(g)
    p = greedy(g)
    expanded = lift(g, p)
    check(H, expanded)
    assert contract(expanded) == p
    check(g, contract(greedy(H)))
    p2 = partition(H)
    check(g, contract(p2))
    count += 1
    if len(g) == 3 or g.number_of_edges() == 5 and len(g) == 4:
        check_lp(H)
        checks += 1
print(count, "round trips, greedy projections and constructed projections passed.")
print(checks, "subtour minimum-cut checks passed.")
