"""An exact check of both reductions on a 16-city lift of a square."""
from itertools import combinations
from math import lcm
from fractions import Fraction as Q
from check import check


def verify(matching):
    n,N = 4,4
    M = n*N
    delta = Q(1,100003)
    x = {(i,j):Q((i-j)%2) for i,j in combinations(range(n),2)}
    z,w = {},{}
    for a,b in combinations(range(M),2):
        i,j = a//N,b//N
        if i!=j:
            z[a,b] = x[i,j]/(N*N)
        elif matching:
            z[a,b] = Q(1) if a//2==b//2 else Q(1,N)
        else:
            z[a,b] = Q(2,N)
        if matching:
            w[a,b] = Q(1) if a//2==b//2 else Q(1,M-2)
        else:
            w[a,b] = Q(2,M-1)
    for i,j in x:
        check(sum(v for (a,b),v in z.items() if a//N==i and b//N==j)==x[i,j])
    y = {e:(1-delta)*z[e]+delta*w[e] for e in z}
    for (a,b),v in y.items():
        check(0<v<=1)
        check(v==1 if matching and a//2==b//2 else v<Q(51,100))
        if a//2!=b//2:
            check(y[a^1,b]==v==y[a,b^1])
    def values(point):
        den = lcm(*(v.denominator for v in point.values()))
        rows = [[int(den*point[j,i]) for j in range(i)] for i in range(M)]
        cuts = [0]
        for i in range(M):
            prev = len(cuts)
            for mask in range(prev):
                cuts.append(cuts[mask]+2*den-2*sum(rows[i][j] for j in range(i) if mask>>j&1))
        check(cuts[-1]==0 and min(cuts[1:-1])==2*den)
        check(all(cuts[i]==cuts[-1-i] for i in range(len(cuts))))
        return [i for i in range(1,1<<(M-1)) if cuts[i]==2*den and 1<i.bit_count()<M-1]
    values(z)
    tight = values(y)
    check(len(tight)==(M//2 if matching else 0))
    for i in tight:
        check(any(i in (3<<j,((1<<M)-1)^(3<<j)) for j in range(0,M,2)))
    print('matching',matching,'cities',M,'proper tight cuts',len(tight),'projection passed')


if __name__=='__main__':
    verify(True)
    verify(False)
