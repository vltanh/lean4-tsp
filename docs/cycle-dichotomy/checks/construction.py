"""Exact cycle-factor transformation. Python 3.10+ with no dependencies.

transform(n,edges,perfect,k,padding) takes a simple 3-connected cubic graph
on range(n) with a perfect matching. Use any k>=3 except 4. Returns (cycles,
matching, pairs). Every vertex is an integer. The pairs are pairs of fractional
edges whose four endpoints define tight cuts. See README for examples.
"""
from itertools import chain

def edges_of(C):
    return list(zip(C,C[1:]+C[:1]))


def seed(ladders):
    """Vertices here are local to the four-terminal graph."""
    cycles=[list(range(i,i+6)) for i in (0,6,12)]
    links=[(15,6),(5,7),(10,0),(12,4),(9,17),(14,8),(1,13)]
    pins=[11,16,3,2]
    cuts=[]
    if ladders:
        where=list(range(18))
        rungs=[]
        for s,(i,j) in zip((18,22,26),((2,3),(11,6),(12,13))):
            cycles.append(list(range(s,s+4)))
            rungs.extend([(i,s),(j,s+1)])
            cuts.append(((i,j),(s,s+1)))
            where[i]=s+3
            where[j]=s+2
        links=[(where[i],where[j]) for i,j in links]+rungs
        pins=[where[i] for i in pins]
    return cycles,links,pins,cuts


class Builder:
    def __init__(self):
        self.n=0
        self.cyc=[]
        self.mat=[]
        self.tight=[]

    def alloc(self,k):
        v=self.n
        self.n+=k
        return list(range(v,v+k))

    def chain_squares(self,X,Y,count):
        for _ in range(count):
            a,b,c,d=self.alloc(4)
            self.cyc.append([a,b,c,d])
            self.mat.extend(zip(X,(a,b)))
            self.tight.append((tuple(X),(a,b)))
            X=(d,c)
        self.mat.extend(zip(X,Y))
        self.tight.append((tuple(X),tuple(Y)))

    def split(self,rows,spots):
        """Subdivide one edge in each row twice and join new vertices cyclically."""
        inserted=[]
        for C,i in zip(rows,spots):
            u,v=self.alloc(2)
            C[i+1:i+1]=[u,v]
            inserted.append((u,v))
        for j,(u,v) in enumerate(inserted):
            self.mat.append((v,inserted[(j+1)%len(rows)][0]))

    def odd(self,k,pad):
        if k==3:
            x,y,z=self.alloc(3)
            self.cyc.append([x,y,z])
            if not pad:
                return [x,y,z]
            a,b,c,d=self.alloc(4)
            self.cyc.append([a,b,c,d])
            self.chain_squares((x,y),(a,b),pad-1)
            return [d,c,z]
        a=self.alloc(15)
        R=[a[i:i+5] for i in (0,5,10)]
        self.cyc.extend(R)
        self.mat.extend((a[i],a[j]) for i,j in [(6,13),(7,14),(11,3),(12,4)])
        self.chain_squares((a[1],a[2]),(a[8],a[9]),pad)
        for _ in range((k-5)//2):
            self.split(R,[0,2,1])
        return [a[0],a[5],a[10]]

    def expand(self,k,pad):
        a=self.alloc(15)
        P,A,B=a[:3],a[3:9],a[9:]
        self.cyc.extend([A,B])
        self.mat.extend([(a[2],a[11]),(a[3],a[9]),(a[4],a[10]),(a[5],a[12]),(a[6],a[13])])
        self.tight.extend([((a[3],a[4]),(a[9],a[10])),((a[5],a[6]),(a[12],a[13]))])
        self.chain_squares((a[0],a[1]),(a[7],a[8]),pad)
        if k>=8:
            self.split([A,B],[1,1])
            for _ in range((k-8)//2):
                self.split([P,A,B],[1,1,1])
        return P,a[14]

    def even(self,k,pad):
        cycles,links,pins,pairs=seed(k==6)
        a=self.alloc(sum(map(len,cycles)))
        self.tight.extend(((a[i],a[j]),(a[u],a[v])) for (i,j),(u,v) in pairs)
        for C in cycles:
            if (len(C)==4 if k==6 else len(C)==6):
                i=2 if k==6 else 0
                P,f=self.expand(k,pad)
                self.cyc.append([a[j] for j in C[:i]]+P+[a[j] for j in C[i+1:]])
                a[C[i]]=f
            else:
                self.cyc.append([a[j] for j in C])
        self.mat.extend((a[i],a[j]) for i,j in links)
        return [a[i] for i in pins]


def transform(n,edges,perfect,k,padding=0):
    assert k>=3 and k!=4 and padding>=0
    E={tuple(sorted(e)) for e in edges}
    M={tuple(sorted(e)) for e in perfect}
    assert M<=E and sorted(chain(*M))==list(range(n))
    W=Builder()
    ports=[[] for _ in range(n)]
    if k%2:
        for u in range(n):
            ports[u]=W.odd(k,padding)
        remaining=E
    else:
        for u,v in sorted(M):
            a,b,c,d=W.even(k,padding)
            ports[u]=[a,b]
            ports[v]=[c,d]
        remaining=E-M
    for i,j in sorted(remaining):
        W.mat.append((ports[i].pop(),ports[j].pop()))
    assert not any(ports)
    # Compact labels after replacement of degree-three vertices.
    ix={x:i for i,x in enumerate(chain(*W.cyc))}
    C=[[ix[x] for x in c] for c in W.cyc]
    M=[(ix[i],ix[j]) for i,j in W.mat]
    T=[((ix[a],ix[b]),(ix[c],ix[d])) for (a,b),(c,d) in W.tight]
    return C,M,T
