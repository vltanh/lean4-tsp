"""Check the block cycle generating polynomial and the separation constants."""
from collections import Counter
from itertools import combinations, product
from math import prod
from check import check, Q
from near import exponential


def pgf(q,M,A):
    n = q*M
    links = []
    for v in range(q):
        links += [(i,j,-1) for i,j in combinations(range(v*M,(v+1)*M),2)]
        links += [(v*M+i,((v+1)%q)*M+j,v) for i,j in product(range(M),repeat=2)]
    actual = Counter()
    num = 0
    for tree in combinations(links,n-1):
        parts = list(range(n))
        counts = [0]*q
        w = 1
        for i,j,k in tree:
            a,b = parts[i],parts[j]
            if a==b:
                break
            parts = [a if z==b else z for z in parts]
            if k<0:
                w *= A
            else:
                counts[k] += 1
        else:
            num += 1
            actual[tuple(counts)] += w
            # Patching makes both interfaces at each block odd.
            patched = [c+(c%2==0) for c in counts]
            check(all((patched[i-1]+patched[i])%2==0 for i in range(q)))
    expected = Counter()
    choices = [[(-1,A),((i-1)%q,1),(i,1)] for i in range(q) for _ in range(M-1)]
    for z in product(*choices):
        w = prod(t for i,t in z)
        extra = Counter(i for i,t in z)
        same = 0
        for L in range(q):
            y = tuple(int(i!=L)+extra[i] for i in range(q))
            same += len(set(c%2 for c in y))==1
            expected[y] += w
        check(same<=1)
    S = sum(actual.values())
    U = sum(expected.values())
    check(set(actual)==set(expected))
    check(all(U*w==S*expected[c] for c,w in actual.items()))
    if A==2*(n-1):
        for i in range(q):
            check(sum(w*c[i] for c,w in actual.items())*n==S*(n-1))
        caught = sum(w for c,w in actual.items()
                     if any(c[i]==0 and c[(i+1)%q]%2==1 for i in range(q)))
        check(Q(caught,S)>=1-Q(2,q))
    print(q,'blocks of',M,'conductance',A,'trees',num,'count vectors',len(actual))


def constants():
    q = M = 128
    n = q*M
    xi = Q(1,1000*n*n)
    k = Q(n-1,n)
    # All errors decrease as the size parameters increase.
    check(1/Q(n)+n*xi/4+Q(1,4)*(Q(2,q)+2*n*xi)<Q('.01'))
    add = Q(2,q)+2*n*xi
    check(add/(1-xi)+n*xi/2<Q('.017'))
    check((M-1)*2*(1-xi)/M>=Q('1.98'))
    check(2*(M-2)*2*(1-xi)/M>=Q('3.5'))
    check(4*k*(1-Q(1,M))>=Q('3.96'))
    check(exponential(2*(2*k-1))<Q('.136'))
    check(max(exponential(Q('1.92')),Q(1,16))<Q('.147'))
    check((1-2*Q('.136')-Q('.147'))/4>=Q('.144'))
    check(Q('.144')-n*xi-4*add/M>Q('.143'))
    y = 1/Q('1.98')-Q('.143')*(1/Q('1.98')-1/Q('3.5'))
    check(y<Q('.475'))
    print('shared correction upper rate in millionths',1+int(y*10**6))


if __name__=='__main__':
    constants()
    pgf(3,2,10)
    pgf(4,2,14)
    pgf(4,2,5)
