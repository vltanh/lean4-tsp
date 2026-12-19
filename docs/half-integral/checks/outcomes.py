"""Exact audit of small graphs containing cliques and crossed cycle nodes.
Enumerate local trees, reduction coins and cuts directly from the expanded graph.
No asymptotic or probabilistic approximation is used.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import defaultdict
from check import check,t,b,special
def weighted(v,mask):
    return sum(x for i,x in enumerate(v) if mask>>i&1)
def mask(S):
    return sum(1<<i for i in S)
def stars(E,v):
    return [i for i,e in enumerate(E) if v in e]
def split(E,v,groups):
    for j,G in enumerate(groups):
        for i in G:E[i]=tuple((v+str(j)) if z==v else z for z in E[i])
def init():
    return [('*','X') for i in range(4)],[(Q(1,6),mask(p),[t]*4,[t]*4) for p in combinations(range(4),2)]
def k5(E,O,v):
    F=list(combinations(range(4),2))
    trees=[mask(A) for A in combinations(range(6),3) if len({i for j in A for i in F[j]})==4]
    ins=stars(E,v); check(len(ins)==4 and len(trees)==16)
    split(E,v,[[i] for i in ins]);n=len(E)
    E.extend((v+str(i),v+str(j)) for i,j in F)
    cuts=[mask(stars(E,v+str(j))) for j in range(4)]
    out=[]
    for p,s,r,d in O:
        for a in trees:
            S=s|(a<<n)
            odd=[(c&S).bit_count()%2 for c in cuts]
            R=[4*special*(not (odd[i] or odd[j])) for i,j in F]
            D=[x-(r[ins[i]]*odd[i]+r[ins[j]]*odd[j])/3 for x,(i,j) in zip(R,F)]
            out.append((p/16,S,r+R,d+D))
    return out
def chain(E,O,v,j,groups=None,length=2):
    ins=stars(E,v);check(len(ins)==4)
    if groups is None:groups=(ins[:2],ins[2:])
    a,c=groups
    check(sorted(a+c)==ins)
    beta=(b,Q('.24'),Q('.25'))[min(j,2)]
    n=len(E)
    split(E,v,[a]+[[] for _ in range(length-2)]+[c])
    for i in range(length-1):E.extend([(v+str(i),v+str(i+1))]*2)
    possible=[]; mass=0
    for p,S,r,d in O:
        ok=all((mask(g)&S).bit_count()%2 for g in groups)
        M=max(sum(r[i] for i in g) if (mask(g)&S).bit_count()%2==0 else Q(0) for g in groups)
        possible.append((p,S,r,d,ok,M))
        if ok:mass+=p
    check(mass>=beta)
    out=[]
    for p,S,r,d,ok,M in possible:
        chance=beta/mass if ok else Q(0)
        for coin,u in [(chance,Q(1)),(1-chance,Q(0))]:
            if not coin:continue
            w=length-1
            for bits in product(range(2),repeat=w):
                Y=S|mask([n+2*i+x for i,x in enumerate(bits)])
                out.append((p*coin/(2**w),Y,r+[u]*(2*w),d+[u-M/2]*(2*w)))
    return out
def cross(E,v):
    i,j,k,m=stars(E,v)
    return ([i,k],[j,m])
def allcuts(E):
    V=sorted({i for e in E for i in e})
    check(len(E)==2*len(V))
    check(all(len(stars(E,v))==4 for v in V))
    S=[mask(stars(E,v)) for v in V[1:]]
    A=[0]
    for s in S:A+=[e^s for e in A]
    check(min(u.bit_count() for u in A[1:])==4)
    return A[1:]
def validate(E,O,tag):
    cuts=allcuts(E)
    tight=[[i for i in range(len(E)) if (c>>i)&1] for c in cuts if c.bit_count()==4]
    check(sum(p for p,S,r,d in O)==1)
    means=[Q(0)]*len(E);prob=[Q(0)]*len(E)
    # The explicit cut census includes all non-tight cuts. For those cuts
    # use the exact implication y >= 1/6, |cut| >= 6. Connectivity is checked
    # by graph traversal on every outcome.
    for p,s,r,d in O:
        check(p>0 and max(d)<=1 and min(r)>=0 and max(r)<=1)
        seen={'*'}
        adj=defaultdict(set)
        for i,(u,v) in enumerate(E):
            means[i]+=p*d[i]
            if s>>i&1:
                prob[i]+=p;adj[u].add(v);adj[v].add(u)
        stack=['*']
        while stack:
            v=stack.pop()
            for u in adj[v]-seen:seen.add(u);stack.append(u)
        check(len(seen)*2==len(E))
        for c in tight:
            if sum((s>>i)&1 for i in c)%2: check(sum(d[i] for i in c)<=0)
    check(set(prob)=={Q(1,2)})
    check(all(x>=t for x in means))
    print(tag,'cities',len(E)//2,'outcomes',len(O),'cuts',len(cuts),'tight',len(tight),'min noninitial reduction',min(means[4:]))
def make(tag):
    E,O=init()
    if tag=='two-cliques':
        O=k5(E,O,'X');O=k5(E,O,'X0')
    if tag=='clique-chain':
        O=k5(E,O,'X');O=chain(E,O,'X0',0,length=3)
        O=chain(E,O,'X01',1,cross(E,'X01'))
    if tag=='chain-clique-chain':
        O=chain(E,O,'X',0);O=k5(E,O,'X0');O=chain(E,O,'X02',0)
    if tag=='deep-crossing':
        for j in range(6):
            v='X'+'0'*j
            O=chain(E,O,v,j,cross(E,v) if j else None)
    if tag=='long-chain':
        O=chain(E,O,'X',0,length=7)
    return E,O
if __name__=='__main__':
    for tag in ('two-cliques','clique-chain','chain-clique-chain','long-chain','deep-crossing'):
        E,O=make(tag);validate(E,O,tag)
