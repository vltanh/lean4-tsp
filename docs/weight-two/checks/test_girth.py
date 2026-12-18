"""Examples of three different even girths and connected graphs with 2-edge cuts."""

from itertools import combinations
import networkx as nx
from paths import high_girth_partition


def incidence(nodes, blocks):
    G = nx.Graph()
    for i, t in enumerate(blocks):
        G.add_edges_from(((0, v), (1, i)) for v in t)
    assert G.number_of_nodes() == len(nodes) + len(blocks)
    return nx.convert_node_labels_to_integers(G)


# Generalized quadrangle of order two, from partitions into three pairs.
points = list(combinations(range(6), 2))
blocks = [t for t in combinations(points, 3) if len(set().union(*t)) == 6]
cage8 = incidence(points, blocks)
# A 70-vertex LCF graph of girth ten.
cage10 = nx.LCF_graph(
    70, [-29, -19, -13, 13, 21, -27, 27, 33, -13, 13, 19, -21, -33, 29], 5
)
num = 0
for G in [
    nx.heawood_graph(),
    nx.moebius_kantor_graph(),
    nx.desargues_graph(),
    cage8,
    cage10,
]:
    assert nx.is_bipartite(G) and nx.girth(G) >= 6
    print("base order", len(G), "girth", nx.girth(G))
    h = G.copy()
    for k in range(1, 6):
        res = high_girth_partition(h)
        assert {v for p in res for v in p} == set(h) and sum(map(len, res)) == len(h)
        assert all(nx.is_simple_path(h, p) for p in res)
        num += 1
        v, w = next(iter(h.edges))
        i, j = next(iter(G.edges))
        n = len(h)
        h = nx.disjoint_union(h, G)
        h.remove_edges_from([(v, w), (n + i, n + j)])
        h.add_edges_from([(v, n + i), (w, n + j)])
print(num, "girth tests passed.")
