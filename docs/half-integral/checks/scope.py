"""Exact witnesses for the nine-city example in scope.md."""
from itertools import combinations, permutations
from fractions import Fraction as Q
from check import check

V = "012345678"
E = ["".join(pair) for pair in combinations(V, 2)]
U = set("06 07 14 28 35".split())
A = set("12 13 17 46 56 68".split())
B = set("27 38 45".split())
support = U | A | B
S = set("1345")

def crosses(e, block):
    return (e[0] in block) != (e[1] in block)

cost = {e: 5+(e not in support)+crosses(e,S)-(e in U) for e in E}
optimal = {e: Q(e in U)+Q(e in A,3)+Q(2*(e in B),3) for e in E}
half = set("13 17 25 27 38 45 46 68".split())
competitor = {e: Q(e in U)+Q(e in half,2) for e in E}

def verify(x):
    check(all(0<=x[e]<=1 for e in E))
    count = 0
    for k in range(1,5):
        for part in combinations(V,k):
            v = sum(x[e] for e in E if crosses(e, part))
            check(v>=2 and (k>1 or v==2))
            count += 1
    check(count==255)
    return sum(x[e]*cost[e] for e in E)

def tight_rank():
    # Once off-support entries vanish and U entries equal 1, there
    # are nine variables. The degrees and tight S cut force all nine.
    free = sorted(A|B)
    rows = [[Q(crosses(e,p)) for e in free] for p in [*V,S]]
    rank = 0
    for i in range(len(free)):
        j = next(j for j in range(rank,len(rows)) if rows[j][i])
        rows[rank],rows[j] = rows[j],rows[rank]
        pivot = [a/rows[rank][i] for a in rows[rank]]
        for j in range(rank+1,len(rows)):
            rows[j] = [a-rows[j][i]*b for a,b in zip(rows[j],pivot)]
        rank += 1
    return rank

def edge(i,j):
    return cost[min(i,j)+max(i,j)]

check(all(edge(i,k)<edge(i,j)+edge(j,k) for i,j,k in permutations(V,3)))
check(verify(optimal)==5*len(V)+2-len(U)==42)
check(tight_rank()==9)
check(sorted(optimal[e] for e in support if crosses(e,S))==[Q(1,3)]*4+[Q(2,3)])
check(any((2*v).denominator!=1 for v in optimal.values()))
# Uniqueness and the half-unit grid force cost >= 42.5 on every
# half-integral point. Verify a point attaining that lower bound.
check(all((2*v).denominator==1 for v in competitor.values()))
check(verify(competitor)==Q(85,2))
tour = "0614538270"
check(set(tour[:-1])==set(V) and len(tour)==10 and tour[0]==tour[-1])
check(sum(edge(i,j) for i,j in zip(tour,tour[1:]))==43)
check(Q("1.48862")*Q(85,2)>Q("1.49")*42)
print("Strict metric, 255 cuts per witness, rank 9 on 9 free variables")
print("LP optimum 42, best half-integral point 85/2, optimal tour 43")
