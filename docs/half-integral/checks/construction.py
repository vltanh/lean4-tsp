"""Small end-to-end check of Section 8.3 with exact rational arithmetic.

Use enumeration as the probability and join oracles on a seven-city
example. This test is intentionally exponential and uses no LP package.
"""
from collections import defaultdict
from fractions import Fraction as Q
from outcomes import allcuts, make, mask, stars, check

def subtract(x, scale, y):
    return [a-scale*b for a, b in zip(x, y)] if scale else x

def dependence(columns):
    """Return a null vector, or None for affine independence."""
    basis = {}
    for i, col in enumerate(columns):
        v = [Q(1), *col]
        coeff = [Q(i == j) for j in range(len(columns))]
        for pivot, (old, rel) in basis.items():
            f = v[pivot]
            v = subtract(v, f, old)
            coeff = subtract(coeff, f, rel)
        pivot = next((j for j, a in enumerate(v) if a), None)
        if pivot is None:
            return coeff
        f = v[pivot]
        basis[pivot] = ([a/f for a in v], [a/f for a in coeff])
    return None

def compress(law):
    """Expose one bit at a time, keeping the entire expected vector."""
    width = len(next(iter(law)))
    m = len(next(iter(law.values()))[1])
    mass = defaultdict(Q)
    sums = defaultdict(lambda: [Q(0)]*m)
    for key, (p, vec) in law.items():
        for i in range(width+1):
            prefix = key[:i]
            mass[prefix] += p
            sums[prefix] = subtract(sums[prefix], -p, vec)
    check(mass[()]==1)
    mean = {s: [a/mass[s] for a in v] for s,v in sums.items()}
    weights = {(): Q(1)}
    for i in range(width):
        weights = {s+(bit,): p*mass[s+(bit,)]/mass[s]
                   for s,p in weights.items() for bit in (0,1) if mass[s+(bit,)]}
        while True:
            relation = dependence([mean[s] for s in weights])
            if relation is None:
                break
            delta = min(p/a for p,a in zip(weights.values(), relation) if a>0)
            weights = {s:p-delta*a for (s,p),a in zip(weights.items(),relation)
                       if p-delta*a}
        check(len(weights)<=m+1 and sum(weights.values())==1)
        check(min(weights.values())>0)
        check([sum(p*mean[s][j] for s,p in weights.items())
               for j in range(m)]==mean[()])
    return weights,mean[()]

def pack(joins, y):
    """Pack mass one on joins subject to capacities y. Bland pivot rule."""
    if 0 in joins:
        return {0:Q(1)}
    m,n = len(y),len(joins)
    basis = list(range(n,n+m))
    rows = [[Q((a>>i)&1) for a in joins]+[Q(i==j) for j in range(m)]+[y[i]]
            for i in range(m)]
    cost = [Q(-1)]*n+[Q(0)]*(m+1)
    while cost[-1]<1:
        j = next(j for j,x in enumerate(cost[:-1]) if x<0)
        i = min((i for i,row in enumerate(rows) if row[j]>0),
                key=lambda i:(rows[i][-1]/rows[i][j],basis[i]))
        basis[i] = j
        row = [x/rows[i][j] for x in rows[i]]
        rows = [subtract(r,r[j],row) for r in rows]
        rows[i] = row
        cost = subtract(cost,cost[j],row)
    ans = {joins[j]:r[-1]/cost[-1] for j,r in zip(basis,rows) if j<n and r[-1]}
    check(sum(ans.values())==1 and min(ans.values())>0)
    for i in range(m):
        check(sum(p for a,p in ans.items() if (a>>i)&1)<=y[i])
    return ans

def audit():
    edges, outcomes = make('chain-clique-chain')
    m = len(edges)
    cuts = allcuts(edges)
    verts = sorted({v for e in edges for v in e})
    star = [mask(stars(edges,v)) for v in verts]
    def odd(a):
        return tuple((a&c).bit_count()%2 for c in star)
    # Initial four labels, a new pair, K4's six edges, and the last pair.
    # The two cycle reductions encode the two effective coin outcomes.
    law, sample = {}, {}
    for p,s,r,d in outcomes:
        key = tuple((s>>j)&1 for j in range(m))+(int(r[4]),int(r[12]))
        check(key not in law)
        y = [Q(1,4)-a/12 for a in d]
        law[key] = p,[a+bit for a,bit in zip(y,key)]
        sample[key] = s,y
    weights,bound = compress(law)
    by_odd = defaultdict(list)
    for a in range(1<<m):
        by_odd[odd(a)].append(a)
    tours = defaultdict(Q)
    for key,weight in weights.items():
        s,y = sample[key]
        for join,p in pack(by_odd[odd(s)],y).items():
            check(all((s|join)&c for c in cuts))
            check(not any(odd(s^join)))
            tours[tuple(((s>>i)&1)+((join>>i)&1) for i in range(m))] += weight*p
    check(sum(tours.values())==1 and min(tours.values())>0)
    means = [sum(x[i]*p for x,p in tours.items()) for i in range(m)]
    check(all(x<=y<=Q(".74431") for x,y in zip(means,bound)))
    print("Cities",len(verts),"labels",m,"initial outcomes",len(outcomes))
    print("Retained outcomes",len(weights),"distinct tours",len(tours))
    print("Maximum expected label multiplicity",max(means),"certificate",max(bound))
    print("Every tour is connected, spanning and even. All label bounds passed.")

if __name__=='__main__':
    audit()
