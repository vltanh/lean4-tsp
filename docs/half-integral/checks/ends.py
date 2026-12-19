"""Compare the endpoint theorem to exhaustive auxiliary parity cuts.
All quantities are integers in units of 1/600.
"""
from itertools import combinations_with_replacement, product
from collections import Counter
from check import check

unit = 600
triangle = [(0,1),(1,2),(0,2)]


def means(labels):
    check(unit%len(labels)==0)
    return tuple(unit//len(labels)*sum(b[j] for b in labels) for j in range(3))


def distance(values,parity):
    # Enumerate binary strings for the original distance tests.
    return min(sum(abs(x-b*unit) for x,b in zip(values,f))
               for f in product((0,1),repeat=len(values)) if sum(f)%2==parity)


def direct(edges,M,p,expanded):
    for S in range(1,expanded+1):
        if S & ~expanded:
            continue
        a = []
        for (i,j),(x,y,z) in zip(edges,M):
            a.append([0,x,y,z][(S>>i&1)+2*(S>>j&1)])
        if distance(a,(S.bit_count()+1)%2)<unit-S.bit_count()*(unit-p):
            return False
    return True


def auxiliary(edges,M,p,expanded):
    slack = unit-p
    keep = []
    for i in range(3):
        if not (expanded>>i&1):
            continue
        inc = [t[e.index(i)] for e,t in zip(edges,M) if i in e]
        if distance(inc,1)>=slack:
            keep.append(i)
    # Bit 0 of each shore mask represents the first retained vertex.
    # A zero incidence mask denotes the root.
    orig = {v:1<<k for k,v in enumerate(keep)}
    graph = [(v,slack) for v in orig.values()]
    for k,((i,j),(x,y,z)) in enumerate(zip(edges,M),len(keep)):
        h = 1<<k
        graph.extend([(h|orig.get(i,0),x),(h|orig.get(j,0),y),(h,z)])
    for shore in range(1,1<<(len(keep)+len(M))):
        # Dynamic programming for both parity costs on each cut.
        d0,d1 = 0,10**8
        for endpoints,x in graph:
            if (endpoints&shore).bit_count()%2:
                d0,d1 = min(d0+x,d1+unit-x),min(d1+x,d0+unit-x)
        parity = (shore&((1<<len(keep))-1)).bit_count()%2
        if (d1,d0)[parity]<unit:
            return False
    return True


def exhaustive():
    labels = [(i,j,i^j) for i,j in product((0,1),repeat=2)]
    tables = [means(t) for t in combinations_with_replacement(labels,2)]
    check(len(set(tables))==10)
    for p in (300,306,400,450,600):
        counts = Counter()
        for M in product(tables,repeat=3):
            ok = direct(triangle,M,p,7)
            check(ok==auxiliary(triangle,M,p,7))
            counts[ok] += 1
        check(sum(counts.values())==1000 and counts[True] and counts[False])
        print('p',p,'/ 600, triangle tables',1000,'feasible',counts[True])


def boundary():
    fair = (300,300,0)
    zero = (0,0,0)
    M = [fair,fair,zero,(600,0,600),zero,zero]
    edges = [e for e in triangle for _ in range(2)]
    for f in (direct,auxiliary):
        for v in (1,2):
            check(f(edges,M,600,v))
        check(f(edges,M,300,3) and not f(edges,M,306,3))
        check(f(triangle,[fair]*3,400,7) and not f(triangle,[fair]*3,401,7))
    draws = [b for b in product((0,1),repeat=3) if 0<sum(b)<3]
    for i in range(3):
        check(sum(b[i] for b in draws)==3)
        check(sum(b[i]^b[i-1] for b in draws)==4)
    # Single expanded vertex on a triangle. The two incident occurrences
    # have the same biased law. Disjoint uses of end 1 attain twice its mass.
    for a in (152,153,154):
        M = [(a,0,a),zero,(a,0,a)]
        for f in (direct,auxiliary):
            check(f(triangle,M,306,1)==(a>=153))
        check(2*a+(unit-2*a)==unit)
    # All choices of aligned or opposite endpoint labels at the threshold.
    tables = [(x,y,0 if x==y else 600) for x,y in product((153,447),repeat=2)]
    for M in product(tables,repeat=3):
        check(direct(triangle,M,306,7) and auxiliary(triangle,M,306,7))
    print('pair obstruction, 2/3 cutoff, .255 threshold and 64 correlated tables passed')


if __name__=='__main__':
    exhaustive()
    boundary()
