"""Cycle-matching enumeration independent of the direct traversal counter."""
from itertools import chain,combinations,product


def pairings(C,S):
    """Pairs connected by the retained portions of a cycle after edge deletion."""
    if not S:
        return []  # an isolated cycle
    if len(S)==len(C):
        return [[(C[i],C[(i+1)%len(C)]) for i in range(k,len(C),2)] for k in [0,1]]
    start=next(i for i in range(len(C)) if C[i] in S and C[i-1] not in S)
    order=C[start:]+C[:start]
    # Match each marked run consecutively. The other way around the
    # cycle connects the second member of each pair to the next first.
    pairs=[]
    i=0
    while i<len(C):
        if order[i] not in S:
            i+=1
            continue
        if i+1==len(C) or order[i+1] not in S:
            return []
        pairs.append((order[i],order[i+1]))
        i+=2
    return [[(pairs[i-1][1],pairs[i][0]) for i in range(len(pairs))]]


def calculate(large):
    C=[list(range(i,i+6)) for i in [0,6,12]]
    # Literal terminal lists and final matching edges after all moves.
    if large:
        C.extend(list(range(i,i+4)) for i in [18,22,26])
        pins=[25,16,20,21]
        links=[(15,24),(5,7),(10,0),(29,4),(9,17),(14,8),(1,28),
               (2,18),(3,19),(11,22),(6,23),(12,26),(13,27)]
    else:
        pins=[11,16,3,2]
        links=[(15,6),(5,7),(10,0),(12,4),(9,17),(14,8),(1,13)]
    totals=[]
    profile=[0]*9
    for j,ends in enumerate(list(combinations(pins,2))+[tuple(pins)]):
        total=0
        for mask in range(1<<len(links)):
            use=[e for i,e in enumerate(links) if mask>>i&1]
            S=set(ends)|set(chain(*use))
            opts=[pairings(c,S.intersection(c)) for c in C]
            for choice in product(*opts):
                total+=1
                adj={i:[] for i in S}
                for a,b in use+list(chain(*choice)):
                    adj[a].append(b)
                    adj[b].append(a)
                seen=set()
                output=[]
                for a in ends:
                    if a in seen:continue
                    u=a
                    while u not in seen:
                        seen.add(u)
                        nexts=set(adj[u])-seen
                        if not nexts:break
                        assert len(nexts)==1
                        u=nexts.pop()
                    assert u in ends and u!=a
                    output.append((a,u))
                if seen==S:
                    col=j if j<6 else 5+pins.index(output[0][1])
                    profile[col]+=1
        totals.append(total)
    print('Order',sum(map(len,C)),'local choices',totals,'profiles',profile)
    assert totals==([104,12,10,4,11,54,252] if large else [9,5,2,2,5,4,19])
    assert profile==([0,7,7,3,7,0,15,0,0] if large else [0,3,1,1,3,0,15,0,0])


if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    calculate(False)
    calculate(True)
