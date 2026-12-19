"""Rational inequalities for general.tex.

The event probability estimates of Song (arXiv:2609.34600v1,
Definition 4.2, rows 1 and 3) and the structural arguments are inputs.
All comparisons below use integers or exact fractions.
"""
from fractions import Fraction as Q


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


unit = Q(1, 10**9)
d = 20*unit
H = Q("1.98")*unit
split = Q("1.58")*unit
nu = Q("0.00002")
R = Q("3.54")
D = Q("2.0000001")
K = Q("10.000001")
check(0 < split < H < Q(1,10) and 7*H < d < 1, "geometry")
check((1+d)*(1-d/2) >= 1, "admissible interfaces")
check((Q(7,2)*(1+8*H)+4*(57*nu*(2+H)/(1-Q(7,2)*H)+225*H))
      / (1-7*H) < R, "polygon repair")
check(5*(2+H)/(1-H) < K, "two-sided coefficient")
print("geometry and repair inequalities passed")

rows = [
    (1, ".00474337168262", ".00202678149813", "5.35418823079187",
     ".00001003268213", "1.75695012458503", "20.14", split),
    (3, ".00471839213351", ".00194637284476", "5.37792621474281",
     ".00001028003047", "1.75743198589334", "19.83", H),
]


def check_row(i, h, r, k, p, s, A, end):
    h, r, k, p, s = map(Q, (h,r,k,p,s))
    a = Q(A)*unit
    alpha = a/p
    C = 1-alpha
    chi = r*((1-r)*(1-2*r-2*d)/(1+d)-unit)
    sigma = chi+2*chi**2+d
    F = 1-(2*((k+1)*h+2*d*h)/(1+2*k*h)+Q(1,10**11))
    V = Q(1,2)+k*h
    J = Q(1,2)+h
    B = p*(s-(1+d)*(Q(7,4)+h/2+3*d/2)-2*d*s)-R*end
    g = 1-chi+alpha*chi
    f = (1-chi)*F
    check(0 < p < s*p < nu and 0 < chi < sigma < Q(".1"), "parameters")
    check(0 < alpha < Q(".003") and 0 < F < 1 and 0 < h < Q(".005"),
          "parameter signs")
    check(Q(".92") < f < 1 and Q(".1") < V < Q(".53"), "bad endpoint")
    check(B*(1-d) > 2*a, "bottom cut credit")
    check(B > Q("40.33" if i == 1 else "45.13")*unit, "bottom table")
    check(2+H+2*a < D and 2*a/D > K*end, "positive residual")
    regular = C*(1-d) - max(sigma, g*(1+d))
    # The two affine alternatives over the simplex of upward masses.
    marked = C*(1-J-d) - max(Q(".1")+alpha*J, f*V,
                  alpha*J+V*max(0,Q(".92"),f-(B/p-alpha)))
    check(min(regular,marked) > 2*10**3*unit, "proper subsets")
    check(1+d+2*sigma < 2, "at most one small child in a triple")
    triple = C*(2-d/2) - g*(2+d) - chi*sigma
    check(triple > 0, "three children")
    check(C*(3-d/2-J) > 2+d+4*alpha*J, "four children, at most one bad bundle")
    check(C*(3-d/2-2*J) > 4*C*(1-J-d), "four children, two bad bundles")
    check(C*(1-J/2) > alpha*J, "slope for five or more")
    check(C*(4-d/2-5*J/2) > 2+d+5*alpha*J, "five children")
    print("row",i,"lower margins in units 1e-9 (regular, marked, triple):",
          *(int(x/unit) for x in (regular, marked, triple)))
    return a


a1, a3 = [check_row(*row) for row in rows]
lower = (2*(a1*split+a3*(H-split))/D - K*H**2/2)/(2+H)**2
check(lower > Q("5.0377")*unit**2, "exact tree law")
check(lower-Q(1,10**21) > Q("5.03")*unit**2, "finite precision")
print("integral lower bound", lower)
print("in units 1e-18, rounded down to six places:",
      "%d.%06d" % divmod(int(lower*10**24),10**6))
check((1+Q(".225"))/(2+Q(".5")) == Q(".49"), "macroscopic target")
print("target arithmetic passed; the 0.225 packing bound is open")
check((Q(1,2)-1/(2+Q(1,2)))/10 == Q(".01"), "lost capacity target")
check(H/(2*(2+H)) < Q(1,2)*unit, "short interval ceiling")

# Independent parity checks. On the unit metric a uniform tree on m
# ordinary cities, plus the two leaves, is a word of length m (Pruefer
# word followed by the leaf attachments). Check all signed cofactors.
from itertools import product


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j*a[0][j]*determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j in range(len(a)) if a[0][j])


def signed_cofactor(m, mask):
    # Use unit weights on ordinary edges and sum the two independent
    # leaf signs separately.
    sign = [(-1)**((mask >> i) & 1) for i in range(m)]
    mat = [[sign[i]*(sum(sign)-sign[i]) if i == j else -sign[i]*sign[j]
            for j in range(m-1)] for i in range(m-1)]
    return determinant(mat)*sum(sign)**2


m = 5
hist = [0]*(1 << m)
for word in product(range(m), repeat=m):
    pattern = (1 << m)-1
    for vertex in word:
        pattern ^= 1 << vertex
    hist[pattern] += 1
for mask in range(1 << m):
    obs = sum(count*(-1)**bin(mask & bits).count("1")
              for bits, count in enumerate(hist))
    check(obs == signed_cofactor(m, mask), "parity moment")
odd = Q(sum(hist[1::2]), m**m)
check(odd == (1+Q(m-2,m)**m)/2, "singleton law")
# The deletion optimum is attained with price 1/2 on remaining vertices.
deleted = 1-Q(m-1,2*m)
Dhalf = m*(1-odd)*deleted
check(Dhalf/(m+1) == (1-Q(m-2,m)**m)/4 > Q(".21"), "deletion")
# k odd singletons can pack k/2 for k >= 2, and 1 if k = 1.
packed = sum(count*max(Q(bin(bits).count("1"),2),int(bits != 0))
             for bits,count in enumerate(hist))/m**m
check(Dhalf <= m+1-2*packed, "residual from the small cuts")
print("unit metric: 3125 trees, 32 signed cofactors and lost capacity passed")
