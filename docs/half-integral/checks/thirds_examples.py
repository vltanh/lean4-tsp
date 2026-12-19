"""Replay the third-integral proof on two unique LP optima.
Indistinguishable parallel copies of the same edge are pooled here.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from thirds import require, KNOTS, TARGET

T = Q(2,25)


def cross(e,S):
    return (e[0] in S)!=(e[1] in S)


def verify_rank(graph,sets):
    rows = [[Q(cross(e,S)) for e in graph] for S in sets]
    for i in range(len(graph)):
        j = next(j for j in range(i,len(rows)) if rows[j][i])
        rows[i],rows[j] = rows[j],rows[i]
        r = [x/rows[i][i] for x in rows[i]]
        for j in range(i+1,len(rows)):
            rows[j] = [x-rows[j][i]*u for x,u in zip(rows[j],r)]


def fill(states,limits):
    # Clip each limit at a common threshold to get exact mean 2/25.
    mass = Counter()
    for (p,_,_),lim in zip(states,limits):
        mass[lim] += p
    left,weight = T,Q(1)
    for level in sorted(mass):
        if left<=weight*level:
            cap=left/weight
            break
        left-=mass[level]*level
        weight-=mass[level]
    else:
        raise ArithmeticError('unattainable score')
    result = [min(lim,cap) for lim in limits]
    require(sum(state[0]*v for state,v in zip(states,result))==T)
    for k,b in zip(KNOTS,TARGET):
        require(sum(state[0]*min(Q(k,12),v) for state,v in zip(states,result))>=Q(b,2400))
    return result


def run(graph,root,splits):
    n = len(set().union(*root))
    V = set(range(n))
    def mass(S):
        return sum(w for e,w in graph.items() if cross(e,S))
    require(all(mass({i})==6 for i in V))
    cuts = [set(a) for k in range(1,n) for a in combinations(range(1,n),k)]
    require(min(map(mass,cuts))==6 and 8 in set(map(mass,cuts)))
    tight = [S for S in cuts if mass(S)==6]
    require(any(1<len(S)<n-1 and any(cross(e,S) and graph[e]!=3 for e in graph)
                for S in tight))
    verify_rank(graph,tight)
    # A common constant plus unsupported-edge penalties and tight cut prices
    # exposes the point. This constant makes the costs a strict metric.
    cost = {e:len(tight)+2+(e not in graph)+sum(cross(e,S) for S in tight)
            for e in combinations(range(n),2)}
    require(max(cost.values()) < 2*min(cost.values()))
    require(sum(Q(w,3)*cost[e] for e,w in graph.items())==n*(len(tight)+2)+2*len(tight))

    def bundle(A,B):
        return [e for e in graph if (e[0] in A and e[1] in B) or (e[0] in B and e[1] in A)]
    initial = {e:T for A,B in combinations(root,2) for e in bundle(A,B)}
    def add_link(states,link,den):
        require(sum(graph[e] for e in link)==den)
        return [(p*Q(graph[e],den),chosen|{e},d)
                for p,chosen,d in states for e in link]
    # Uniform undirected Hamiltonian cycle of the triangle or K4.
    paths = [[root[0],*x,root[0]] for x in permutations(root[1:])]
    states=[]
    for path in paths:
        if min(path[1])>min(path[-2]):
            continue
        local = [(Q(2,len(paths)),set(),initial)]
        for a,b in zip(path,path[1:]):
            local = add_link(local,bundle(a,b),6//(len(root)-1))
        states.extend(local)
    live = root[:]
    incident_pairs = {}
    for children in splits:
        shore = set().union(*children)
        live.remove(shore)
        live.extend(children)
        A,B = [bundle(child,V-shore) for child in (children[0],children[-1])]
        links = [bundle(a,b) for a,b in zip(children,children[1:])]
        require(all(sum(graph[e] for e in group)==3 for group in (A,B)))
        if frozenset(shore) in incident_pairs:
            previous = incident_pairs[frozenset(shore)]
            require(sum(graph[e] for e in A if e in previous) in (1,2))
        for i,child in enumerate(children):
            incident_pairs[frozenset(child)] = A if i==0 else links[i-1]
        limits = [min([Q(1)]+[-sum(graph[e]*d[e] for e in group)/3
                    for group in (A,B) if len(chosen.intersection(group))%2==0])
                  for p,chosen,d in states]
        scores = fill(states,limits)
        states = [(p,chosen,{**d,**{e:v for link in links for e in link}})
                  for (p,chosen,d),v in zip(states,scores)]
        for link in links:
            states = add_link(states,link,3)
    require(all(len(S)==1 for S in live))
    require(sum(p for p,_,_ in states)==1)
    for e,w in graph.items():
        require(sum(p for p,C,_ in states if e in C)==Q(w,3))
        require(sum(p*d[e] for p,_,d in states)==T)
    # Test connectivity and every odd tight cut directly. Larger cuts are
    # covered by the uniform lower bound 3x/8.
    for p,C,d in states:
        require(p>0 and len(C)==n and min(d.values())>=-1 and max(d.values())<=1)
        reached = {0}
        for _ in range(n):
            for e in C:
                if reached.intersection(e):
                    reached.update(e)
        require(reached==V)
        for S in tight:
            if sum(cross(e,S) for e in C)%2:
                require(sum(graph[e]*d[e] for e in graph if cross(e,S))<=0)
    print(n,'cities, rank',len(graph),'tight cuts',len(tight),
          'cuts of value 8/3',sum(mass(S)==8 for S in cuts),'outcomes',len(states))


def parse(s):
    return {tuple(sorted(int(v,16) for v in e)):w for w,row in enumerate(s,1)
            for e in row.split()}


if __name__=='__main__':
    run(parse(('12 13 17 46 56 68','27 38 45','06 07 14 28 35')),
        [{0,6,7},{2,8},{1,3,4,5}],
        [[{6},{0},{7}],[{2},{8}],[{1,4},{3,5}],[{1},{4}],[{3},{5}]])
    run(parse(('02 03 05 18 46 47 48 9a','12 67 58 89 3a','04 19 26 37 5a')),
        [{0,4},{1,5,8,9,10},{2,6},{3,7}],
        [[{0},{4}],[{2},{6}],[{3},{7}],[{1,8,9},{5,10}],
         [{1,9},{8}],[{1},{9}],[{5},{10}]])
