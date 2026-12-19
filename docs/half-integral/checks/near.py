"""Exact bounds and a cut-by-cut test for the charging arguments."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from check import check

eps = Q(1,10**6)
p = Q('.571')


def exponential(t):
    # exp(-t) <= even Taylor truncation on the nonnegative half-line.
    check(t>=0)
    return sum((-t)**i/Q(factorial(i)) for i in range(19))


def pairs():
    check(exponential(Q(2))<Q('.13534'))
    check(Q('.152')**2<Q('.13534'))
    check(Q('.608')**4<Q('.137'))
    check(Q(1,2)-1/Q('2.064')>=Q('.0155'))
    check(Q(1,2)-1/Q('2.152')>=Q('.0353'))
    check((1-Q('.13534'))/2>Q('.432'))
    for gs,aa in zip('2.32 2.36 2.41 2.50 2.64 2.90 3.00 3.40'.split(),
                     '.01 .05 .10 .15 .20 .25 .26 .29'.split()):
        g,a = Q(gs),Q(aa)
        beta = Q(1,2)-1/g
        L = max(Q('.137'),exponential(2*(1-2*a)))
        mu = min(Q('.0155'),Q('.0353')*Q('.432'),beta*(1-2*Q('.13534')-L)/4)
        target = Q('.010005')*(2-a)/(2-3*a)
        check(mu>target and target-Q('.9')/101-eps>0)
        check(beta*Q('8.432')/2<Q('.9') and beta*3/2<1)
        check(Q('.0353')*Q('2.064')<Q('.9'))
        check((1-eps)*(Q('.010005')-eps)>Q('.01'))
        print('pairs',gs,aa,'mean margin in billionths',int(10**9*(mu-target)))


def diffuse():
    check(exponential(2*(Q('.98')-eps))<2*p-1)
    check((Q('.35')+eps)**2<2*p-1)
    for gs,aa,ll in zip('2.10 2.11 2.12 2.15 2.30 2.35'.split(),
                          '.00001 .0001 .0005 .0015 .0035 .004'.split(),
                          '.0086 .0272 .0609 .1063 .1681 .1816'.split()):
        g,a,r = Q(gs),Q(aa),Q(ll)
        B = 2/(2-a)
        V = 2*(g+eps)*2*a/(2-a)
        F = B*(p+r/2+V/(2*p*r)+3*V/p)
        saving = (1-eps)*(Q(1,2)-1/g)*(1-F)
        check(saving>Q('.01'))
        print('variance',gs,aa,'saving in billionths',int(10**9*saving))
    # Test the realized inequality with nonuniform weights, including
    # an unclipped pair, two clipped pairs and endpoint values of Z.
    q = [Q(1,5),Q(1,3),Q(7,15)]
    check(sum(q)==1)
    c = [min(1/p,p/z) for z in (Q('.2'),Q('.4'),p)]
    for r in (Q('.0086'),Q('.1816')):
        for flags in product((0,1),repeat=3):
            Z = sum(w*j for w,j in zip(q,flags))
            y = sum(w*t*j for w,t,j in zip(q,c,flags))
            D = (p-Z+r)**2/(4*r*p)+sum(w*(1/p-t)*j for w,t,j in zip(q,c,flags))
            check(y+D>=1 and D>=0)


def laminar():
    # Two degree-eight nodes with 7 leaves each. Epsilon mixing
    # moves the single internal tree cut strictly above two.
    n = 14
    eta = Q(1,10000)
    E = list(combinations(range(n),2))
    x = {e:(1-eta)*Q(2,7 if e[0]//7==e[1]//7 else 49)+eta*Q(2,n-1) for e in E}
    S = frozenset(range(7))
    cuts = []
    for m in range(1,1<<(n-1)):
        A = frozenset(i for i in range(n) if m>>i&1)
        w = sum(w for (i,j),w in x.items() if (i in A)!=(j in A))
        check(w>=2)
        if w<Q('3.40'):
            check(len(A) in (1,n-1) or A==S)
            if A==S:
                check(w>2)
            cuts.append(A)
    check(len(cuts)==15)
    for B in [S,set(range(n))-S]:
        for i in B:
            check(sum(w for e,w in x.items() if i in e and not set(e)<=B)<=Q('.29'))
    check(max(x.values())<=Q('.29'))
    print('14 cities, 8191 cuts, 15 listed, internal tree cut strictly above two')


if __name__=='__main__':
    pairs()
    diffuse()
    laminar()
