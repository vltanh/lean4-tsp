"""Check the prism law, the cycle breaking rule and all scalar estimates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from check import check


def edge(a,b):
    return tuple(sorted((a,b)))


rungs = [edge(2*i,2*i+1) for i in range(3)]
sides = [edge(2*i+h,2*j+h) for i,j in combinations(range(3),2) for h in range(2)]
X = {e:Q(5,6) if e in rungs else Q(7,12) for e in rungs+sides}


def connected(edges,n):
    seen = {0}
    for _ in range(n):
        for e in edges:
            if seen.intersection(e):
                seen.update(e)
    return len(seen)==n


def parity(edges):
    odd = set()
    for e in edges:
        odd.symmetric_difference_update(e)
    return odd


def breakable(C,v):
    for i,(a,b) in enumerate(C):
        if v in (a,b) and connected(C[:i]+C[i+1:],6):
            B = C[:i]+[(6,a+b-v)]+C[i+1:]
            check(connected(B,7) and len(B)==6)
            return True
    return False


def prism_law(n):
    # Spanning-tree draw, symmetrizing both templates.
    for prob,C in [(Q(1,12),rungs+[(0,2),(2,4)]),
                   (Q(11,12),rungs[:2]+[(0,2),(2,4),(3,5)])]:
        for perm,flip in product(permutations(range(3)),range(2)):
            def image(u):
                return perm[u//2]*2+(u%2^flip)
            T = [edge(image(a),image(b)) for a,b in C]
            if len(set(T)&set(rungs))==3:
                J = T
            else:
                J = []
                for h in range(2):
                    odd = sorted(v for v in parity(T) if v%2==h)
                    if odd:
                        check(len(odd)==2)
                        J.append(tuple(odd))
            yield 'tree',Q(6,n)*prob/12,T,J
    # Hamiltonian cycles.
    for i,j in combinations(range(3),2):
        C = [rungs[i],rungs[j]]+[e for e in sides if {v//2 for v in e}!={i,j}]
        yield 'cycle',(1-Q(6,n))/6,C,[]
    # Anchored unicycle.
    for a,b in product((0,1),repeat=2):
        C = rungs+[(a,2+a),(1-a,5-a),(2+b,4+b)]
        k = min(parity(C))//2
        check(k in (1,2) and parity(C)==set(rungs[k]))
        w = (1-Q(6,n))/8
        yield 'anchored',w*Q(2,3),C,[rungs[k]]
        yield 'anchored',w/3,C,[rungs[0],(0,2*k),(1,2*k+1)]


def verify(q,M):
    check(q>=256 and M>q+5 and all(M%k for k in range(2,int(M**.5)+1)))
    n = (q+5)*M
    kappa = 1-Q(1,n)
    prob = Counter()
    trees = Counter()
    joins = Counter()
    for case,w,C,J in prism_law(n):
        check(connected(C,6) and not parity(C+J) and set(C+J)<=set(X))
        check(len(C)==(5 if case=='tree' else 6))
        if case=='cycle':
            check(all(breakable(C,v) for v in range(6)))
        if case=='anchored':
            check(breakable(C,0))
        prob[case] += w
        for e in C:
            trees[e] += w
        for e in J:
            joins[e] += w
    check(sum(prob.values())==1)
    check(all(trees[e]==kappa*X[e] and joins[e]<=X[e]/5 for e in X))
    ordinary = Q(M-1,n)
    anchor = Q(6*M-1,n)
    check(5*ordinary<=prob['cycle'])
    check(ordinary==M-1-kappa*(M-1))
    check(anchor+1-Q(6,n)-5*ordinary==M-1-kappa*(M-2))
    R = [anchor]+[ordinary]*(q-1)
    omit = [r+Q(1,n) for r in R]
    check(sum(R)==1-Q(q,n) and sum(omit)==1)
    check(all(1+r-u==kappa and r+u<=Q(1,5) for r,u in zip(R,omit)))
    check(sum(r*u for r,u in zip(R,omit))<=Q(6,q+5))
    for d in (2,4):
        b = (2-Q(d,M))/(M-1)
        check((M-1)*b+d*Q(1,M)==2)
        check((M-1)*b>1 and 2*(M-2)*b>2)
        check(Q(2,M*(M-1)//2)<=b/5)
    xi = Q(1,1000*n*n)
    price = sum(w*(1 if e in rungs else 2) for e,w in X.items())
    check(price==Q(19,2) and Q('1.05')*(price+3*n*xi)<10)
    upper = Q(1,n)+n*xi/4+(Q(6,q+5)+2*n*xi)/4
    check(upper<Q('.01'))
    print(q,'ring blocks',M,'copies',n,'cities, upper saving in millionths',
          1+int(upper*10**6),'shared factor 6/5')


def ring():
    # Exhaust all configurations on a small ring.
    q = 7
    for missing,extra in product(range(q),range(-1,q)):
        T = [(i,(i+1)%q) for i in range(q) if i!=missing]
        if extra>=0:
            T.append((extra,(extra+1)%q))
        J = [(i,(i+1)%q) for i in range(q) if T.count((i,(i+1)%q))%2==0]
        check(not parity(T+J))
        check(bool(J)==(extra!=missing))
        if extra>=0:
            T[-1] = (q,(extra+1)%q)
        check(connected(T,q+(extra>=0)))
    print('7-block ring, all 56 omission and extra-edge cases passed')


if __name__=='__main__':
    ring()
    verify(256,263)
    verify(500,509)
    verify(1000,1009)
