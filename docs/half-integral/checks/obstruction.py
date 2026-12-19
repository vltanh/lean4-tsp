"""All samples of the eight-city obstruction. Edge numbers start at 0."""
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as Q
from outcomes import check,mask,stars,allcuts,split

def graph():
    E=[('*','X')]*4
    for v,g,h in [('X',[0,1],[2,3]),('X0',[0,4],[1,5]),
                  ('X00',[0,7],[4,6]),('X000',[0,8],[7,9]),
                  ('X0000',[0,10],[8,11]),('X0001',[7,11],[9,10])]:
        check(sorted(g+h)==stars(E,v))
        split(E,v,[g,h])
        E.extend([(v+'0',v+'1')]*2)
    return E
def verify():
    E=graph();cuts=allcuts(E)
    L=[[0,10,12,13],[7,11,14,15],[4,6,8,9]]
    R=[[8,11,12,13],[9,10,14,15],[0,4,6,7]]
    active=mask(sum(L,[]))
    check(active==mask(sum(R,[])) and active.bit_count()==12)
    check(all(mask(c) in cuts for c in L+R))
    check(all(len(set(i)&set(j))>=1 for i in L for j in R))
    ct=Counter();margins=Counter()
    for top in combinations(range(4),2):
        for bits in product(range(2),repeat=6):
            T=list(top)+[4+2*i+v for i,v in enumerate(bits)]
            s=mask(T);margins.update(T)
            check(all(s&c for c in cuts))
            lr=tuple(sum((s&mask(c)).bit_count()%2 for c in side) for side in [L,R])
            ct[lr]+=1
    check(set(margins.values())=={192} and len(margins)==16)
    for i in range(4):print("row",i,[Q(ct[i,j],12) for j in range(4)])
    expected=Q(sum(n*max(l,r) for (l,r),n in ct.items()),sum(ct.values()))
    check(expected==2)
    for f in [Q(0),Q(1,10),Q(1,8),Q(1,6),Q(1,4)]:
        ratio=1+(12*f+(1-4*f)*expected)/6
        check(ratio==Q(4,3)+2*f/3)
        print("floor",f,"fixed-price ratio",ratio)
    print("All",sum(ct.values()),"samples on eight cities passed")
if __name__=='__main__':verify()
