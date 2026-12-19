"""Exact tour covers for Pritchard's Fibonacci family, with a forced path.
The finite proof uses the eight rows of certificates for t=3,...,10.
The final loop is an independent check on the path substitution.
"""
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from check import check
import json


def fib(n):
    a,b = 0,1
    for _ in range(n):
        a,b = b,a+b
    return a


def edges(t,k):
    # For k<t, the last position denotes the virtual edge b_{k-1} b_k.
    # Its weight is the minimum on the path used for expansion.
    def z(i):
        return Q(fib(t-i),fib(t))
    x = {}
    for i in range(1,k+1):
        x[2*i-1,2*i] = Q(1)
    for i in range(2,k+1):
        x[1,2*i] = z(i) if i<t else Q(1,fib(t))
    for i in range(3,k+1):
        x[2*i-3,2*i-1] = z(i-1)
        x[2*i-4,2*i-1] = 1-z(i-2)
    x[2,3] = z(1)
    x[2*k-2,2*k] = 1-z(k-1)
    return x


def tour(k,x,row):
    check(len(row)==len(x) and set(row)<=set('012'))
    degree = [0]*(2*k+1)
    adj = [set() for _ in degree]
    for (i,j),c in zip(x,row):
        degree[i] += int(c)
        degree[j] += int(c)
        if c!='0':
            adj[i].add(j)
            adj[j].add(i)
    check(all(d>0 and d%2==0 for d in degree[1:]))
    seen = {1}
    for _ in range(2*k):
        seen.update(set().union(*(adj[v] for v in seen)))
    check(len(seen)==2*k)


def verify(t,distribution):
    k = min(8,t)
    x = edges(t,k)
    denom = sum(distribution.values())
    for row,m in distribution.items():
        check(type(m) is int and m>0)
        tour(k,x,row)
        if t>k:
            check(row[-1]=='1')
    means = [Q(sum(int(row[i])*m for row,m in distribution.items()),denom)
             for i in range(len(x))]
    ratio = max(y/w for y,w in zip(means,x.values()))
    check(ratio<=Q(10,9))
    print('t',t,'cities in certificate',2*k,'tours',len(distribution),
          'denominator',denom,'largest ratio',ratio)
    return means


def path_check(t,X,Y):
    # The two strands start at b7,b8. The last link joins their far ends.
    x = edges(t,t)
    h = edges(t,8)
    tail = [(2*i-4,2*i-1) for i in range(9,t+1)]
    tail += [(2*i-1,2*i) for i in range(9,t+1)]
    tail.append((2*t-2,2*t))
    check(min(x[e] for e in tail)==h[14,16])
    check(all(sum(v in e for e in tail)==(1 if v in (14,16) else 2)
              for v in [14,16]+list(range(17,2*t+1))))
    reached = {14}
    # Full connectivity check by closure, independent of the ordering.
    for _ in range(len(tail)):
        for e in tail:
            if reached.intersection(e):
                reached.update(e)
    check(len(reached)==len(tail)+1)
    a,b = Q(21,34),Q(34,55)
    p = (Q(fib(t-1),fib(t))-b)/(a-b)
    check(0<=p<=1)
    check(all(p*u+(1-p)*v==w for u,v,w in
              zip(edges(9,8).values(),edges(10,8).values(),h.values())))
    means = {e:p*u+(1-p)*v for e,u,v in zip(h,X,Y)}
    check(means.pop((14,16))==1)
    check(not set(means).intersection(tail))
    means.update({e:Q(1) for e in tail})
    check(all(v<=Q(10,9)*x[e] for e,v in means.items()))
    check(sum(x[e] for e in x if len(set(e)&{2*t-2,2*t})==1)==2+Q(2,fib(t)))


if __name__=='__main__':
    data = json.loads(Path(__file__).with_name('fibonacci_tours.json').read_text())
    means = {t:verify(t,data[str(t)]) for t in range(3,11)}
    for t in list(range(9,51))+[100,200]:
        path_check(t,means[9],means[10])
    print('Path substitution and interpolation passed for t = 9 through 50, 100 and 200')
    def price(i,j):
        a = (i+1)//2
        b = (j+1)//2
        return int((i in (1,4,6)) != (j in (1,4,6))) + 2*int(a!=b)
    check(sum(price(*e)*v for e,v in edges(3,3).items())==9)
    check(min(sum(price(i,j) for i,j in zip((1,)+p,p+(1,)))
              for p in permutations(range(2,7)))==10)
    print('Six-city sharp example: LP 9, tour 10')
