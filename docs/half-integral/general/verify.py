"""Exact arithmetic for the two-row certificate in general.tex.

Inputs are the five fields used here from rows 10 and 20 of
Song, arXiv:2609.34600v1, Definition 4.2. This does not recheck
the upstream event probabilities, the hierarchy or the payment proof.
"""
from fractions import Fraction as Q

def check(cond):
    if not cond:
        raise ArithmeticError("certificate inequality failed")

e = Q(1,10**9)
H = Q("1.4")*e
d = 20*e
R = Q("3.54")
u = Q("0.00002")
N = 10_000
check(14*H < d)
check((Q(7,2)*(1+8*H)+4*(57*u*(2+H)/(1-Q(7,2)*H)+225*H))
      /(1-7*H)<R)
check(5*(2+H)/(1-H)<Q("10.000001"))
check(2+H+32*e<Q("2.0000001"))
print('repair coefficient < 3.54, two-sided coefficient < 10.000001')

rows = [
    (10,".00479624453261",".00217224497700","5.31644856301738",
     ".00000963760377","1.75556848699708","31.074","30.553"),
    (20,".00477774383791",".00212525639700","5.32768327848892",
     ".00000975591695","1.75610977474780","30.780","36.299")
]

def evaluate(number,h,r,k,p,s,Amin,Bmin):
    h,r,k,p,s,Amin,Bmin = map(Q,(h,r,k,p,s,Amin,Bmin))
    check(0<p<s*p<u)
    theta = (1-r)*(1-2*r-2*d)/(1+d)-e
    chi = theta*r
    sigma = chi+2*chi**2+d
    check(0<sigma<1-2*d)
    rho = 1-(sigma+5*d+2*d*sigma+6*d*d)/(1-sigma-2*d)
    a = p*r*(theta*rho-2*d/r-e)
    bot = p*(s-(1+d)*(Q(7,4)+h/2+3*d/2)-2*d*s)
    four = p*(1-(1-chi)*(1+2*d))
    v = Q(1,2)+k*h
    check(0<a<four and bot-R*H>a and 0<v<Q('.9'))
    A0 = a*(2-2*d*(2+d))/(1+a/p)
    A1 = four*(Q(3,2)-h-v)+a*v
    check(Amin*e<min(A0,A1)<32*e)
    check((20753 if number==10 else 20557)*e/1000<a)
    check((1-d)*bot>Bmin*e)
    print('row',number,'A, (1-d0)bottom in units 1e-12, rounded down:',
          int(min(A0,A1)*10**12),int((1-d)*bot*10**12))
    return Amin*e,Bmin*e

(A,B),(C,D) = [evaluate(*r) for r in rows]
lo,hi = Q("31.047")*e,Q("30.806")*e
for w,t,m in [(Q(".91"),0,lo),(Q(".09"),H,hi)]:
    check(w*A+(1-w)*C>m and w*B+(1-w)*D-R*t>m)

def kappa(z):
    return ((lo*(1-z)+hi*z)/Q("2.0000001")
            -Q("10.000001")*H*z)

check(kappa(0)>kappa(1)>0)
bound = H*kappa(Q(N+1,2*N))/(2+H)**2
check(bound>Q("2.9618")*e*e)
check(bound-e*e/1000>Q("2.96")*e*e)
print("saving lower bound",bound)
print("in units 1e-18, rounded down to six places:",
      "%d.%06d"%divmod(int(bound*10**24),10**6))
# Separately verify the finite sum using a common denominator.
denom = kappa(Q(1,N)).denominator*kappa(0).denominator
start,step = denom*kappa(0),denom*(kappa(0)-kappa(Q(1,N)))
check(start.denominator==step.denominator==1)
sum_num = sum(int(start)-i*int(step) for i in range(1,N+1))
check(Q(sum_num,denom)*H/N/(2+H)**2==bound)
print("all 10000 layers agree with the arithmetic series")
