"""Check the finite constants and finite case analyses of the proof with rationals.
Only the standard library is needed. These checks do not prove the general theorem.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter

def check(test):
    if not test:
        raise ArithmeticError("failed certificate check")

t=Q(".06024"); b=Q(".259"); h=Q(".241"); L=Q(".56")
weak=Q(".092"); strong=Q(".14"); special=Q(".147")
mixed=Q(".134"); ordinary=Q(".09")
mD=special*Q(".639"); mC=b/2
eps=Q(1,10**6)

def spectrum(n,trace,parity):
    # Allow total trace error n*eps. Use the smallest possible
    # discrepancy for each number of upper eigenvalues.
    res=[]
    for j in range(parity,n+1,2):
        size = n-j if trace>j else j
        delta=max(Q(0),abs(trace-j)-n*eps)
        if 2*delta>size:continue
        res.append((1-2*delta/size)**size if size else Q(1))
    return max(res,default=0)+2*eps

def spectral():
    star=Q(".0371")
    check(max((Q(1,3)+8*eps/3)**3,(8*eps)**2)+2*eps<star)
    check((1-star)/4>=Q(".24"))
    check(Q(1,2)-4*eps>1-Q(".639"))
    check(sum(1-s+s*s/2 for s in (Q(1,3),Q(2,3)))/2==Q(23,36))
    check(Q(23,36)+4*eps<Q(".639"))
    check(-Q(1,27)+6*eps<-Q(".037"))
    check(Q(1,9)+6*eps<Q(".112"))
    check(1+Q(".112")<2*Q(".63"))
    check((1+Q(".074")-star)/4>b)
    check((1+Q(".037"))/4>b and Q(1,2)-b==h)
    for m in (Q(8,3),Q(10,3)):
        check(spectrum(6,m,1)<Q(".471"))
    check((1-2*star-Q(".471"))/4>ordinary)
    for m in (Q(5,3),Q(7,3)):
        check(spectrum(4,m,0)<Q(".445"))
    check((1+2*Q(".445"))/3==Q(".63"))
    check((1-Q(".63"))/4>weak)
    check(L*Q(".24")>mixed and mixed-L*b/2<ordinary)
    check(4*strong==L and mD<Q(".094")<mC)
    print("Parity envelopes with rational tree repair, error",eps,"passed")

def kfour():
    E=list(combinations(range(4),2));deg=[]
    for edges in combinations(E,3):
        d=[sum(i in e for e in edges) for i in range(4)]
        if min(d):deg.append((d,edges))
    check(len(deg)==16)
    check(Counter(d[0] for d,_ in deg)=={1:9,2:6,3:1})
    check(sum((d[0]+d[1])%2==0 for d,_ in deg)==8)
    check(sum((0,1) in e and (0,2) in e for _,e in deg)==3)
    check(Q(1,4)*Q(".588")==special)
    print("All 16 spanning trees of K4 passed")

def payments():
    # Include every triangle-free terminal graph, all types, and every possible
    # matching of companions among the cycle terminals (also allowing nonedges).
    V=list(range(4)); E=list(combinations(V,2));cases=0;worst=None
    for keep in product((0,1),repeat=6):
        B=[e for e,k in zip(E,keep) if k]
        if any(all(e in B for e in combinations(s,2)) for s in combinations(V,3)):continue
        degree=[sum(v in e for e in B) for v in V]
        for types in product("DC",repeat=4):
            C=[e for e in E if all(types[i]=="C" for i in e)]
            for size in range(3):
                for F in combinations(C,size):
                    if len(set(x for e in F for x in e))!=2*size:continue
                    cap=[(3-d)*(mixed-t) for d in degree]
                    for e in B:
                        r=weak if e in F or all(types[i]=="D" for i in e) else strong
                        available=r-t; used=0
                        for i in e:
                            if degree[i]==1:continue
                            part=available if degree[i]==3 else available/2
                            cap[i]+=part;used+=part
                        check(used<=available)
                    for i,c in enumerate(cap):
                        slack=c-(mD if types[i]=="D" else mC)
                        check(slack>=0)
                        worst=slack if worst is None else min(worst,slack)
                    cases+=1
    check(special-2*mC/3>=t)
    print("Terminal graphs, types and companion matchings",cases,"minimum capacity slack",worst)

def maxima():
    # Verify pointwise inequalities before taking expectations. For each
    # box, the difference between the actual maximum and the affine upper
    # bound is convex, so its maximum is attained at a corner.
    ct=0
    for where in (-1,0,1,2):
        for V,a,c in product((0,1),repeat=3): # older reduction, two even flags
            H=a*c
            domains=[(0,) if not H else (0,1 if where==i else L) for i in range(3)]
            for R in product(*domains):
                M=max(a*(V+R[0]),c*(R[1]+R[2]))
                certificate=V*a+(2*L-L*V)*H
                if where>=0 and V==int(where==0):certificate+=(1-L)*R[where]
                check(M<=certificate)
                ct+=1
    print("Pointwise type C maximum checks",ct)

def cycles():
    margins={"initial":b-t,"ordinary":b-2*ordinary,
             "K5":b-b/4-Q(".588")*Q(3,16),
             "D at least two":b-special/4-weak-strong/2,
             "D at most one":b-special/4-L*h-(1-L)*weak/2,
             "interior":Q(".24")-b/2}
    for u in (Q(0),Q(".24"),Q(".25"),b):
        z=b-u/4-L*h*(1-u/2)-(1-L)*(1-u)*weak/2
        margins['C at '+str(u)]=z
    check(margins['C at '+str(b)]==Q(1544237,25000000))
    check(Q(1,4)-L*h/2-(1-L)*weak/2>0)
    def beta(j):return (b,Q(".24"),Q(".25"))[min(j,2)]
    for j in range(1,6):
        first=special if j==1 else beta(j-2)
        margins["end depth "+str(j)]=beta(j)-(beta(j-1)+first+b)/4
    for case,val in margins.items():
        check(val>=t)
        print("Net reduction",case,val,"margin",val-t)
    check(Q(3,2)-t/6==Q("1.48996"))
    check(min(margins.values())-t==Q(1,100000))
    print("All inequalities passed. Minimum cycle slack",min(margins.values())-t)
def consecutive():
    # a,c are the older bits, U the preceding common reduction.
    # Average over the new fair choice, with the complement on its companion.
    n=0
    for a,c,U,x,y in product((0,1),repeat=5):
        if U and a==c:continue
        M=sum(max((x+U)*(a==f),(y+U)*(c!=f)) for f in (0,1))
        check(M<=U+x+y);n+=1
    print("Consecutive cycle endpoint cases",n)
if __name__=='__main__':
    spectral();kfour();payments();maxima();consecutive();cycles()
