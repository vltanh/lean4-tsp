"""A nonuniform determinantal example, tested by exact enumeration.
The local degree graph is an octahedron, with the exterior removed.
"""
from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction as Q
from outcomes import init,validate,mask,split,chain,stars,check
from check import t,mixed,weak,L,eps
from math import prod

def conditional(a):
    # The rim is 0..3 and the centre is 4. Edges 0..3 are the rim in
    # cyclic order, edges 4..7 the spokes by rim vertex.
    b,c,d=[(a+i)%4 for i in range(1,4)]
    tri=[c,4+c,4+d]
    bundles=[[a],[d,4+a],[b,4+b]]
    for pair in combinations(tri,2):
        for x,y in combinations(bundles,2):
            for u,v in product(x,y):
                yield Q(1,9*len(x)*len(y)),mask([*pair,u,v])
def repair():
    """Test the face and exact repair on one factor. Enumerate for this test."""
    edges = [(i,(i+1)%4) for i in range(4)]+[(i,4) for i in range(4)]
    m = len(edges)
    w = [Q(1+(i in (0,2,6,7)),3) for i in range(m)]
    sets = []
    for size in range(2,5):
        for vertices in combinations(range(5),size):
            inside = [i for i,(u,v) in enumerate(edges) if u in vertices and v in vertices]
            check(sum(w[i] for i in inside)<=size-1)
            if sum(w[i] for i in inside)==size-1:
                sets.append(inside)
    score = [sum(i in A for A in sets) for i in range(m)]
    check(sets==[[2,6,7]])
    trees = {}
    for T in combinations(range(m),4):
        seen = {4}
        for _ in range(4):
            for i in T:
                if seen.intersection(edges[i]):
                    seen.update(edges[i])
        if len(seen)==5:
            trees[mask(T)] = sum(score[i] for i in T)
    face = [s for s,x in trees.items() if x==max(trees.values())]
    exact = {s:p for p,s in conditional(0)}
    check(set(face)==set(exact))
    # On this face weights (2,1,...,1) give the exact target. Exercise
    # nonzero final error by perturbing one weight within the stopping rule.
    eta = eps/(6*m*m)
    weights = [2+eta]+[Q(1)]*(m-1)
    z = {s:prod(lam for i,lam in enumerate(weights) if s>>i&1) for s in face}
    main = {s:x/sum(z.values()) for s,x in z.items()}
    # Here an explicit residual distribution is available.
    residual = {s:(exact[s]-(1-eps)*main[s])/eps for s in face}
    check(sum(residual.values())==1 and min(residual.values())>=0)
    def marginals(law):
        return [sum(p for s,p in law.items() if s>>i&1) for i in range(m)]
    q = marginals(main)
    check(all(x<=y+eta for x,y in zip(q,w)))
    check(0<sum(abs(x-y) for x,y in zip(q,w))<=eps/3)
    check([(1-eps)*x+eps*y for x,y in zip(q,marginals(residual))]==w)
    print("Face repair passed for",len(face),"maximizing trees out of",len(trees))

def audit():
    E,O=init()
    split(E,'X',[[i] for i in range(4)])
    E.extend([('X'+str(i),'X'+str((i+1)%4)) for i in range(4)])
    E.extend([('X'+str(i),'X4') for i in range(4)])
    law=defaultdict(Q)
    for a in range(4):
        b,c,d=[(a+i)%4 for i in range(1,4)]
        F={a,c,4+c,4+d}
        ov=list(conditional(a))
        for i in range(8):
            check(sum(p for p,w in ov if w>>i&1)==Q(1+(i in F),3))
        for p,w in ov:law[w]+=p/4
    base=[(q*p,s|(w<<4)) for q,s,_,_ in O for w,p in law.items()]
    S=[mask(stars(E,'X'+str(j))) for j in range(5)]
    def even(m,s):return (m&s).bit_count()%2==0
    def events(s):return [even(c,s) for c in S]
    def good(s):return even(S[-1],s) and not even(mask([8,10]),s)
    phi=[]
    for j in range(4):
        i=(j+1)%4
        q=sum(p for p,s in base if events(s)[j] and events(s)[i])
        check(q>=weak)
        first=sum(p for p,s in base if events(s)[j] and good(s))
        second=sum(p for p,s in base if events(s)[j] and events(s)[4] and not good(s))
        x=min(mixed,L*first)
        vals=[weak/q,x/first if first else 0,(mixed-x)/second if second else 0]
        check(min(vals)>=0 and vals[0]<=1 and max(vals[1:])<=L)
        phi.append(vals)
    out=[]
    quota=mixed-t+weak-t
    rim=(weak-t)/2/quota
    spoke=(mixed-t)/quota
    for p,s in base:
        ok=events(s)
        r=[t]*4;d=[t]*4
        for j,(r0,_,_) in enumerate(phi):
            i=(j+1)%4
            r.append(r0*(ok[j] and ok[i]))
            d.append(r[-1]-rim*t*(2-ok[j]-ok[i]))
        for j,(_,r1,r2) in enumerate(phi):
            r.append((r1 if good(s) else r2)*(ok[j] and ok[4]))
            d.append(r[-1]-spoke*t*(not ok[j]))
        out.append((p,s,r,d))
    for i in range(4,12):
        check(sum(p*r[i] for p,s,r,d in out)==(weak if i<8 else mixed))
    validate(E,out,'octahedron')
    # Prescriptions at the centre and at vertex 0 are respected by all factors.
    out=chain(E,out,'X4',0,([8,10],[9,11]))
    out=chain(E,out,'X0',0,([0,8],[4,7]))
    validate(E,out,'octahedron with two cycle children')
if __name__=='__main__':
    repair()
    audit()
