"""Independent check of the tight-set hierarchy for small labelled multigraphs.
Enumerate all multiplicities in {0,1,2}, since three parallel edges give a cut
of size at most two if the order exceeds two. Root at city 0.
"""
from itertools import combinations
from collections import Counter
from check import check

def graphs(n):
    def visit(i,need,E):
        if i==n-1:
            if need[i]==0:yield E
            return
        def add(j,need,E):
            if need[i]==0:
                if max(need[i+1:])<=2*(n-i-2):yield from visit(i+1,need,E)
                return
            if j>=n:return
            for k in range(min(need[i],need[j],2)+1):
                work=need[:];work[i]-=k;work[j]-=k
                if work[i]<=2*(n-1-j):
                    yield from add(j+1,work,E+[(i,j)]*k)
        yield from add(i+1,need,E)
    yield from visit(0,[4]*n,[])
def verify(n,E):
    star=[0]*n
    for i,(a,b) in enumerate(E):
        star[a]|=1<<i;star[b]|=1<<i
    delta=[0]
    for m in star[1:]:delta.extend([z^m for z in delta])
    if min(c.bit_count() for c in delta[1:])!=4:return
    sets={i for i,c in enumerate(delta) if c.bit_count()==4}
    def cross(i,j):return i&j and i&~j and j&~i
    uncrossed={i for i in sets if not any(cross(i,j) for j in sets)}
    generated=set(uncrossed); chain={}
    for s in sorted(uncrossed):
        if s.bit_count()==1:continue
        sub=[i for i in uncrossed if i!=s and not (i&~s)]
        child=[i for i in sub if not any(i!=j and not (i&~j) for j in sub)]
        check(sum(child)==s)
        if len(child)==2 or any((i|j) in sets for i,j in combinations(child,2)):
            # Construct a path order, then generate all its intervals.
            endpoints=[i for i in child if (delta[s]&delta[i]).bit_count()==2]
            check(len(endpoints)==2)
            order=[endpoints[0]]
            while len(order)<len(child):
                ok=[j for j in child if j not in order and (delta[j]&delta[order[-1]]).bit_count()==2]
                check(len(ok)==1);order.append(ok[0])
            check(order[-1]==endpoints[1])
            chain[s]=[delta[s]&delta[i] for i in endpoints]
            for k,x in enumerate(order):
                if x in chain:
                    left=delta[x]&delta[s if k==0 else order[k-1]]
                    check(all((left&y).bit_count()==1 for y in chain[x]))
                for l in range(k+1,len(order)+1):generated.add(sum(order[k:l]))
        else:
            check(len(child)>=4)
            cuts=[delta[i] for i in child]+[delta[s]]
            check(max((x&y).bit_count() for x,y in combinations(cuts,2))==1)
            for k in range(2,len(child)):
                check(all(sum(a) not in sets for a in combinations(child,k)))
    check(generated==sets)
    return len(sets)
if __name__=='__main__':
    for n in range(3,8):
        passed=Counter(verify(n,e) for e in graphs(n));passed.pop(None,0)
        print('order',n,'labelled graphs',sum(passed.values()),'tight cuts',sum(i*m for i,m in passed.items()))
