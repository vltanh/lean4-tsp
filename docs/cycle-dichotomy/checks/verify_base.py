#!/usr/bin/env python3
"""Check the finite data in the cycle-length paper. Requires Python 3.10+ only."""
from itertools import permutations, combinations

# Extra edges of a Hamiltonian cubic host, in addition to the cyclic order.
SMALL = [(0,7),(1,6),(2,10),(3,12),(4,9),(5,11),(8,13)]
LARGE = list(zip(range(0,70,2),
    [35,9,13,53,15,5,7,1,3,23,25,37,39,11,49,51,27,29,
     41,43,19,21,59,31,33,45,47,67,69,63,65,55,17,57,61]))


def pole(chords):
    n = 2*len(chords)
    mate = {u:v for a,b in chords for u,v in [(a,b),(b,a)]}
    assert sorted(mate) == list(range(n))
    assert all(abs(i-mate[i]) not in (0,1,n-1) for i in range(n))
    if n==70:
        assert all((u-v)%2==1 for u,v in chords)
    # Every 2-edge cut would isolate a proper interval of the cycle,
    # and we may choose its shore avoiding 0.
    for lo in range(1,n):
        for hi in range(lo+1,n+1):
            assert any(mate[i] not in range(lo,hi) for i in range(lo,hi))
    adj = [(1<<((i-1)%n)) | (1<<((i+1)%n)) | (1<<mate[i]) for i in range(n)]

    def paths(start,end):
        def go(v,remaining):
            if v==end:
                return int(not remaining)
            allowed = remaining & adj[v]
            # A nonterminal neighbor with fewer than two later neighbors
            # must be visited next or can never become an internal vertex.
            candidates = allowed
            forced = 0
            while candidates:
                bit = candidates & -candidates
                candidates ^= bit
                w = bit.bit_length()-1
                if w!=end and (adj[w]&remaining).bit_count()<2:
                    if forced:
                        return 0
                    forced = bit
            choices = forced or allowed
            total = 0
            while choices:
                bit = choices & -choices
                choices ^= bit
                total += go(bit.bit_length()-1,remaining^bit)
            return total
        return go(start,((1<<n)-2)^(1<<start))

    counts = (paths(1,n-1), paths(1,mate[0]), paths(n-1,mate[0]))
    assert counts == ((6,0,0) if n==14 else (2560,0,0))
    print(f'Host of order {n}: cubic, no cut below 3, pole path counts {counts}')


def path_cover_tests(n,k):
    # Compute both minima over every loopless digraph on n labeled vertices.
    # First fix exactly the selected external arcs. Saturated ports force
    # deletions. Each remaining cycle needs one internal deletion, unless
    # it lies wholly in the selected external arcs, in which case reject.
    arcs = list(permutations(range(n),2))
    m = len(arcs)
    size = 1<<m
    directed = [10**6]*size
    undirected = [10**6]*size
    for mask in range(size):
        N = n*k
        deg = [0]*N
        parent = list(range(N))
        def root(x):
            while x!=parent[x]:
                x = parent[x]
            return x
        def link(u,v):
            a,b = root(u),root(v)
            if a==b:
                return False
            parent[a] = b
            deg[u]+=1
            deg[v]+=1
            return True

        for j,(s,t) in enumerate(arcs):
            if mask>>j&1:
                u,v = k*s+k-1,k*t
                if deg[u]>=2 or deg[v]>=2 or not link(u,v):
                    break
        else:
            h = 0
            for a in range(0,N,k):
                for u in range(a,a+k-1):
                    if deg[u]==2 or deg[u+1]==2 or not link(u,u+1):
                        h += 1
            undirected[mask] = n-mask.bit_count()+h
            # The full chains coexist with precisely the directed linear forests.
            if h==0:
                directed[mask] = n-mask.bit_count()
    # Minimize over all subsets of the available arcs.
    for j in range(m):
        for mask in range(size):
            if mask>>j&1:
                s = mask^(1<<j)
                for table in [directed,undirected]:
                    table[mask] = min(table[mask],table[s])
    assert directed==undirected
    print(f'Path covers: all {size} labeled digraphs of order {n}, chains of order {k}')


def skeleton(n,arcs,k):
    B = [(k*v+j,k*v+j+1) for v in range(n) for j in range(k-1)]
    B += [(k*u+k-1,k*v) for u,v in arcs]
    z = k*n-1
    W = [v for v in range(z+1) if sum(v in e for e in B+[(0,z)])==2]
    d = len(W)
    new = list(range(z+1,z+1+d))
    path = [0]+new+[z]
    links = [(new[0],z),(new[-1],0)] if k==3 else [(new[1],z),(new[-2],0)]
    for v in W[1:-1]:
        w = next(b for b in new if all(b!=t for t,_ in links) and (k==3 or (b-v+1)%2))
        links.append((w,v))
    E = B+list(zip(path,path[1:]))+links
    N = z+1+d
    assert len(set(tuple(sorted(e)) for e in E))==len(E)
    if k==4:
        color = lambda x: (x+int(x>z))%2
        assert all(color(u)!=color(v) for u,v in E)
    A = [set() for _ in range(N)]
    for u,v in E:
        A[u].add(v)
        A[v].add(u)
    assert all(len(a)==3 for a in A)
    for i,j in combinations(range(N),2):
        r = next(iter(set(range(N))-{i,j}))
        reached = {r,i,j}
        queue = [r]
        for u in queue:
            for v in A[u]-reached:
                queue.append(v)
                reached.add(v)
        assert len(reached)==N


def skeleton_tests(n):
    possible = [(u,v) for u in range(n-1) for v in range(1,n) if u!=v]
    def full(root,arcs):
        seen = {root}
        for _ in range(n):
            seen.update(v for u,v in arcs if u in seen)
        return len(seen)==n
    total = 0
    for j in range(1<<len(possible)):
        arcs = [a for i,a in enumerate(possible) if j>>i&1]
        if any(sum(a[t]==v for a in arcs)>2 for t in [0,1] for v in range(n)):
            continue
        if not full(0,arcs) or not full(n-1,[(v,u) for u,v in arcs]):
            continue
        for k in [3,4]:
            skeleton(n,arcs,k)
        total += 1
    print(f'Skeletons: {total} admissible inputs of order {n} with fixed source/sink, both variants')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Please enable Python assertions (omit -O).')
    pole(SMALL)
    pole(LARGE)
    for n in range(2,5):
        for k in [3,4]:
            path_cover_tests(n,k)
    for n in range(2,6):
        skeleton_tests(n)
    print('All checks passed.')
