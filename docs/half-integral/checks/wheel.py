"""A nonuniform determinantal example, tested by exact enumeration.
The local degree graph is an octahedron, with the exterior removed.
"""
from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction as Q
from outcomes import init,validate,mask,split,chain,stars,check
from check import t,mixed,weak,L,h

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
if __name__=='__main__':audit()
