"""Exact tests of the path theorem on correlated rational distributions."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from check import check


def edge(u,v):
    return tuple(sorted((u,v)))


def verify(p,eta):
    q = max((2-2*p)/(4-3*p),1/(2+p))
    # Three vertices on the first path, two on each other path.
    blocks = [(0,1,2),(3,4),(5,6),(7,8)]
    links = [[edge(a,b) for a,b in zip(B,B[1:])] for B in blocks]
    cycles = [((0,1,2,3),1-eta), ((0,2,1,3),eta)]
    outcomes = []
    mass = Counter()
    for (order,weight),bit,mode in product(cycles,(0,1),(0,1)):
        prob = weight*(p if mode else 1-p)/2
        # First and second path have opposite types on every draw.
        flags = [mode,1-mode,1,mode]
        old = set()
        for v,w in zip(order,order[1:]+order[:1]):
            old.add(edge(blocks[v][-bit],blocks[w][-(bit^flags[w])]))
        check(len(old)==4)
        for e in old:
            mass[e] += prob
        outcomes.append((prob,old,flags))
    ps = [sum(w*f[v] for w,C,f in outcomes) for v in range(4)]
    check(min(ps)==p)
    check(sum(w for w,_,_ in outcomes)==1)
    all_links = set().union(*links)
    x = {**mass,**{e:Q(1) for e in all_links}}
    check(all(sum(x[e] for e in x if i in e)==2 for i in range(9)))
    means = Counter()
    draws = []
    for prob,C,flags in outcomes:
        T = C|all_links
        y = {e:q*w for e,w in mass.items()}
        for v,L in enumerate(links):
            y.update({e:1-q-(1-2*q)*flags[v]/ps[v] for e in L})
            check(y[L[0]]>=q/2)
            B = blocks[v]
            check(all(sum(i in e for e in C)==1 for i in (B[0],B[-1]))==bool(flags[v]))
        draws.append((T,y))
        for e,w in y.items():
            means[e] += prob*(int(e in T)+w)
    check(all(means[e]==(1+q)*w for e,w in x.items()))
    two = set()
    near = False
    for mask in range(1,1<<8):
        def cross(e):
            a,b = e
            return ((mask>>a)^(mask>>b))&1
        cut = {e for e in x if cross(e)}
        value = sum(x[e] for e in cut)
        check(value>=2)
        near |= value==2+2*eta
        for T,y in draws:
            if len(T&cut)%2==0:
                continue
            check(sum(y[e] for e in cut)>=1)
            if len(cut&all_links)==2:
                split = [v for v,L in enumerate(links) if cut.intersection(L)]
                check(len(split)==2)
                h = sum(mass[e] for e in cut-all_links)
                check(all(h>=1-ps[v] for v in split))
                two.add(mask)
    check(near and two)
    print('p',p,'eta',eta,'factor',1+q,'two-path cuts tested',len(two))
    return 1+q


if __name__=='__main__':
    check(verify(Q(4,53),Q(1,100003))==Q(149,100))
    check(verify(Q(1,2),Q(1,1009))==Q(7,5))
    check(verify(Q(1,3),Q(1,128))==Q(13,9))
    check(verify(Q(1,20),Q(1,10007))>Q(149,100))


def prism():
    # Zero-based pair i has vertices 2i,2i+1. Split vertex zero
    # into ends 0 and 6, assigning half of every incidence to each.
    from itertools import combinations
    from collections import defaultdict
    rungs = {(2*i,2*i+1) for i in range(3)}
    sides = {edge(2*i+h,2*j+h) for i,j in combinations(range(3),2) for h in range(2)}
    z = {e:Q(2,3) for e in rungs|sides}
    base = {e:(5*w+(1 if e in rungs else Q(1,2)))/6 for e,w in z.items()}
    check(sum((1 if e in rungs else 2)*w for e,w in base.items())==10-Q(1,6))
    x = {(0,6):Q(1)}
    for (i,j),w in base.items():
        if i==0:
            x[i,j] = x[j,6] = w/2
        else:
            x[i,j] = w
    for p in (Q(1,4),Q(1,2)):
        means = defaultdict(Q)
        for i,j in combinations(range(3),2):
            C = rungs|sides
            C = C-{(2*k,2*k+1) for k in range(3) if k not in (i,j)}
            C = C-{(2*i+h,2*j+h) for h in (0,1)}
            check(all(sum(v in e for e in C)==2 for v in range(6)))
            ends = sorted(e[1] for e in C if e[0]==0)
            for a,b in product((0,6),repeat=2):
                w = (p if a!=b else 1-p)/6
                T = {e for e in C if 0 not in e}|{edge(a,ends[0]),edge(b,ends[1]),(0,6)}
                y = {e:Q(44,100)*w0 for e,w0 in x.items()}
                y[0,6] = Q(56,100)-(Q(7,100)/p if a!=b else 0)
                for e in x:
                    means[e] += w*(int(e in T)+y[e])
                for m in range(1,64):
                    cut = {e for e in x if ((m>>e[0])^(m>>e[1]))&1}
                    check(sum(x[e] for e in cut)>=2)
                    if len(T&cut)%2:
                        check(sum(y[e] for e in cut)>=1)
        check(all(means[e]<=Q(149,100)*w for e,w in x.items()))
    for u in (Q(1,4),Q(3,4),Q(1)):
        check(Q(112,100)-Q(7,100)/u+Q(44,105)*max(0,Q(3,4)-u)>1)
    print('Prism core outside the cycle hull, p = 1/4 and 1/2, passed')


if __name__=='__main__':
    prism()
