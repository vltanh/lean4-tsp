"""Reproduce the finite checks in the manuscript. Python 3.10 or later."""
from itertools import combinations,chain
from construction import edges_of,seed,transform

def connected(n,E,skip=()):
    A=[[] for _ in range(n)]
    for e in E:
        if e in skip:
            continue
        i,j=e
        A[i].append(j)
        A[j].append(i)
    queue=[0];seen={0}
    for i in queue:
        for j in A[i]:
            if j not in seen:
                queue.append(j);seen.add(j)
    return len(seen)==n

def check_host(n,E,T):
    augmented=E+[(i,n) for i in T]
    assert all(connected(n+1,augmented,cut) for cut in combinations(augmented,2))
    assert all(connected(n,E,[e]) for e in E)

def profile(big):
    C,M,t,_=seed(big)
    n=sum(map(len,C))
    E=M+list(chain.from_iterable(map(edges_of,C)))
    check_host(n,E,t)
    A=[set() for i in range(n)]
    for u,v in E:
        A[u].add(v);A[v].add(u)
    # Simple path enumeration in the vertex graph, independent of the
    # local cycle matching enumeration in the text.
    def rec(u,v,S,reserve=()):
        if u==v:
            if not reserve:
                return int(not S)
            a,b=reserve
            return rec(a,b,S-{a})
        return sum(rec(w,v,S-{w},reserve) for w in (A[u]&S)-set(reserve))
    V=set(range(n))
    counts=[rec(i,j,V-{i}) for i,j in combinations(t,2)]
    counts.extend(rec(t[0],v,V-{t[0]},tuple(set(t)-{t[0],v})) for v in t[1:])
    assert counts==([0,7,7,3,7,0,15,0,0] if big else [0,3,1,1,3,0,15,0,0])
    print('Four terminals, order',n,'spanning path and pairing counts',counts)

def triple(E,T,W,marked,links):
    check_host(15,E,T)
    for (a,b),p in zip(combinations(T,2),W):
        assert p[0]==a and p[-1]==b and sorted(p)==list(range(15))
        s={frozenset(e) for e in zip(p,p[1:])}
        assert s<={frozenset(e) for e in E}
        assert all(frozenset(e) in s for e in marked)
        assert any(frozenset(e) in s for e in links)
    print('Three terminals',T,'connectivity, paths and marked edges passed')

def triples():
    triple([(i,5*(i//5)+(i+1)%5) for i in range(15)]
           +[(1,8),(2,9),(6,13),(7,14),(11,3),(12,4)],[0,5,10],
           [[0,1,8,7,6,13,14,10,11,12,4,3,2,9,5],
            [0,1,8,7,14,13,6,5,9,2,3,4,12,11,10],
            [5,9,2,3,11,12,4,0,1,8,7,6,13,14,10]],
           [(0,1),(7,8),(11,12)],[(1,8),(2,9)])
    triple([(0,1),(1,2)]+[(g+i,g+(i+1)%6) for g in (3,9) for i in range(6)]
           +[(3,9),(4,10),(5,12),(6,13),(0,7),(1,8),(2,11)],[0,2,14],
           [[0,7,6,5,4,10,11,12,13,14,9,3,8,1,2],
            [0,7,6,13,12,5,4,10,11,2,1,8,3,9,14],
            [2,1,0,7,8,3,4,5,6,13,12,11,10,9,14]],
           [(1,2),(4,5),(10,11)],[(0,7),(1,8)])

def audit(C,M,T,k,b):
    n=sum(map(len,C))
    assert sorted(chain(*C))==sorted(chain(*M))==list(range(n))
    assert all(len(c) in {4,k} for c in C)
    assert sum(len(c) for c in C if len(c)!=4)==b
    which={u:g for g,c in enumerate(C) for u in c}
    edges={frozenset(e):(g,(-1)**i) for g,c in enumerate(C) for i,e in enumerate(edges_of(c))}
    assert all(which[u]!=which[v] for u,v in M)
    # Every shore consists of two fractional pairs joined by matching links.
    mate={u:v for e in M for u,v in [e,e[::-1]]}
    seen=set()
    eq=[[] for c in C]
    for x,y in T:
        S=set(x+y)
        assert len(S)==4 and not S&seen and set(map(mate.get,S))==S
        seen.update(S)
        i,s=edges[frozenset(x)]
        j,t=edges[frozenset(y)]
        assert i!=j
        eq[i].append((j,-s*t));eq[j].append((i,-s*t))
    # Exact rank by propagating signs along each connected component.
    assigned={}
    for root in range(len(C)):
        if root in assigned:continue
        assigned[root]=1
        stack=[root];fixed=False
        for i in stack:
            fixed |= len(C[i])%2==1
            for j,w in eq[i]:
                if j in assigned:
                    fixed |= assigned[i]*w!=assigned[j]
                else:
                    assigned[j]=assigned[i]*w;stack.append(j)
        assert fixed

def suite():
    K=list(combinations(range(4),2))
    P=edges_of(list(range(5)))+edges_of([5,7,9,6,8])+[(i,i+5) for i in range(5)]
    count=0
    for n,E,M in [(4,K,[(0,1),(2,3)]),(10,P,[(i,i+5) for i in range(5)])]:
        for k in [3,5,6,7,8,9,10,11,12,13,14,25,40,101]:
            b=(3*n if k==3 else 3*k*n if k%2 else 36*n if k==6 else 9*k*n//2)
            for padding in [0,1,2,5]:
                audit(*transform(n,E,M,k,padding),k,b)
                count+=1
    print(count,'sample instances passed vertex, matching, induced cycle and cut-rank checks')

if __name__=='__main__':
    if not __debug__: raise SystemExit('Assertions required')
    profile(False);profile(True);triples();suite()
