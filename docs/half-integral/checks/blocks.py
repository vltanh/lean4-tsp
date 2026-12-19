"""Exact verification of the internal costs and the crossing-cut family."""
from fractions import Fraction as Q
from itertools import combinations
from near import exponential, eps
from check import check


def bounds():
    for aa,bb,gg,rr in [('.005','.05','2.5','1.49'),('.01','.10','3','1.487'),
                        ('.02','.05','3.5','1.488'),('.025','.01','3.8','1.488')]:
        a,b,g,r = map(Q,(aa,bb,gg,rr))
        l = 2-a
        k = 2/l
        m1,M1 = l-eps,2*k+eps
        m2,M2 = 2*l-2*k*b-eps,4*k+eps
        check(1<m1<2<M1<Q(5,2) and 3<m2<4<M2<5)
        L1 = max(exponential(2*(m1-1)),(M1-2)**2)
        L2 = max(exponential(2*(m2-3)),(1-(5-M2)/2)**4)
        check(exponential(2*(m2-1))<L2 and exponential(2*(7-M2))<L2)
        joint = (1-2*L1-L2)/4
        check(joint>0)
        factor = k+1/l-(1-eps)*(1-2*Q('1.49')*a)*(1/l-1/g)*joint
        check(factor<r)
        check(Q(3,2)-Q(1,76)<r)
        check(exponential(Q('1.6'))<Q('.202') and exponential(2)<Q('.136'))
        check((1-2*Q('.136')-Q('.202'))/4-3*eps/2>Q('.13'))
        beta = Q(1,2)-1/g
        check(4*beta<1 and Q(3,2)-(1-eps)*beta*Q('.13')<r)
        print('internal bound',aa,bb,gg,'upper millionths',1+int(factor*10**6))


def prism(r,M):
    eta = Q(1,100*r*r)
    path = [0]+list(range(6,r))+[1]
    base = {tuple(sorted(e)):Q(1) for e in zip(path,path[1:])}
    base[2,3] = base[4,5] = Q(1)
    for row in ((0,2,4),(1,3,5)):
        base.update({e:Q(1,2) for e in combinations(row,2)})
    quotient = {e:base.get(e,0)+eta/(r-1) for e in combinations(range(r),2)}
    def cut(S):
        return sum(w for (i,j),w in quotient.items() if (i in S)!=(j in S))
    check(all(cut({i})==2+eta for i in range(r)))
    a = (2+eta)/M
    b = (2-a)/(M-1)
    check(a<=Q('.02') and b<=Q('.05') and 2*(M-2)*b>=Q('3.5'))
    check((M-1)*b+(M-1)*a>2 and (M-1)*b+1-eta/2>2)
    count = 0
    for s in range(1,r-5):
        for start in range(6,r-s+1):
            check(2+eta*s*(r-s)/(r-1)==cut(set(range(start,start+s)))<Q('2.1'))
            count += 1
    check(count==(r-6)*(r-5)//2)
    def price(u,v):
        i,j = [w if w<6 else 0 for w in (u,v)]
        return (i%2!=j%2)+2*(i//2!=j//2)
    check(sum(price(*e)*v for e,v in base.items())==9)
    check(sum(price(*e)*v for e,v in quotient.items())<=9+3*r*eta/2)
    check(Q('1.05')*(9+3*r*eta/2)<10)
    print('crossing family',r*M,'cities',count,'intervals')


if __name__=='__main__':
    bounds()
    prism(9,128)
    prism(19,128)
    prism(36,257)
    r,M=1000,128
    count=(r-6)*(r-5)//2
    check((r*M+count)*(2-Q('.29'))>2*r*M)
    print('double-assignment obstruction',r*M,'cities',count,'intervals')
