"""Verify the base, the block reduction, and the exposed 54-city optimum."""
from itertools import combinations
from check import check, Q


def pair(i, j):
    return min(i,j), max(i,j)


def crosses(e, S):
    return (e[0] in S) != (e[1] in S)


def cut(x, S):
    return sum(v for e,v in x.items() if crosses(e,S))


def check_base():
    # Weights are in quarter units.
    x = {e: 1 for t in [(0,1,2),(3,4,5)] for e in combinations(t,2)}
    x.update({pair(6+i,(i+j)%6): 2 for i in range(6) for j in range(3)})
    x.update({(6+i,9+i): 2 for i in range(3)})
    check(len(x)==27 and all(cut(x,{i})==8 for i in range(12)))
    mins = [min(cut(x,S) for S in combinations(range(12),k))
            for k in range(2,7)]
    check(mins == [12,14,14,14,14])
    print("Base minimum cut weights for sizes 2 through 6 in quarters", *mins)
    return x


def replace(x):
    graph = {}
    blocks, squares = [], []
    ports = {}
    for i in range(6):
        k = 6+8*i
        blocks.append(set(range(k,k+8)))
        for s in [k,k+4]:
            squares.append(set(range(s,s+4)))
            graph[s,s+1] = graph[s+2,s+3] = 4
            graph[s,s+2] = graph[s+1,s+3] = 2
        graph[k,k+4] = graph[k+2,k+5] = 2
        for j,p in enumerate((1,3,6)):
            ports[6+i,(i+j)%6] = k+p
        ports[6+i,6+(i+3)%6] = k+7
    for (u,v),w in x.items():
        graph[pair(ports.get((u,v),u),ports.get((v,u),v))] = w
    check(len(graph)==87 and all(cut(graph,{i})==8 for i in range(54)))
    # Each split block can be rounded either way without increasing
    # the cut. The remaining small shores are subsets of a single block.
    for block in blocks:
        internal = {e:w for e,w in graph.items() if set(e)<=block}
        exterior = {e:w for e,w in graph.items() if crosses(e,block)}
        check(cut(graph,block)==8 and set(exterior.values())=={2})
        for k in range(1,8):
            for S in combinations(block,k):
                out = cut(exterior,S)
                check(cut(internal,S) >= max(out,8-out))
                value = cut(graph,S)
                check(value>=8 and value%4==0)
                check(all(w in (2,4) for e,w in graph.items() if crosses(e,S)))
    print("Six blocks, 1524 nonempty strict subsets, both rounding directions passed")
    return graph, squares


def verify_unique(x, squares):
    units = [e for e,w in x.items() if w==4]
    check(len(units)==24 and len(squares)==12 and list(x.values()).count(1)==6)
    check(all(cut(x,S)==8 for S in squares))
    cost = {e: 10+(e not in x)+sum(crosses(e,S) for S in squares)-(e in units)
            for e in combinations(range(54),2)}
    # These bounds imply all strict triangle inequalities.
    check(0 < min(cost.values()) and max(cost.values()) < 2*min(cost.values()))
    obj = sum(cost[e]*Q(w,4) for e,w in x.items())
    check(obj==10*54+2*len(squares)-len(units))
    # Optimality forces zero off support, all units saturated and all
    # four-port cuts tight. Check full column rank on the support.
    rows = [[Q(crosses(e,S)) for e in x] for S in [{i} for i in range(54)]+squares]
    rows.extend([[Q(e==f) for e in x] for f in units])
    for i in range(len(x)):
        j = next(j for j in range(i,len(rows)) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = [a/rows[i][i] for a in rows[i]]
        for j in range(i+1,len(rows)):
            if rows[j][i]:
                rows[j] = [a-rows[j][i]*b for a,b in zip(rows[j],pivot)]
    print("54-city strict metric, support rank", len(x), "unique LP value", obj)


if __name__ == '__main__':
    verify_unique(*replace(check_base()))
