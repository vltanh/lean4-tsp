"""Rational checks for Section 9. All decimals are exact."""
from math import comb, factorial
from check import Q, check, payments, maxima, cycles, b, eps


def exp_upper(x):
    # Taylor's remainder after an even degree is nonpositive for exp(-x).
    check(x >= 0)
    return sum((-x)**k / factorial(k) for k in range(19))


def bernstein(poly):
    # Extract power coefficients for a cubic and elevate to degree four.
    zero, one, minus, two = [poly(Q(i)) for i in (0, 1, -1, 2)]
    c2 = (one+minus)/2-zero
    c3 = ((two-zero-4*c2)/2-(one-minus)/2)/3
    power = [zero, (one-minus)/2-c3, c2, c3]
    return [sum(c*comb(j,k)/comb(4,k) for k,c in enumerate(power))
            for j in range(5)]


def quad_max(poly):
    c, one, minus = [poly(Q(i)) for i in (0, 1, -1)]
    lin, sq = (one-minus)/2, (one+minus)/2-c
    values = [c, one]
    if sq and 0 < -lin/(2*sq) < 1:
        values.append(poly(-lin/(2*sq)))
    return max(values)


def signs():
    lo, mid, hi = map(Q, ('.264', '.368', '.514'))
    for x, y in [(Q(4,3),lo), (Q(1),mid), (Q(2,3),hi), (Q(2),Q('.1354'))]:
        check(exp_upper(x) < y)
    check(Q('.506')*exp_upper(Q('1.506')) < Q('.113'))
    check(Q('.1354')-Q('.113') > Q('.022'))
    check((1-Q('.1354')-4*eps)/2 > Q('.432'))
    check(Q('.5')+(lo+hi)/4+4*eps < Q('.695'))
    check((Q(100,101)/2-eps)/2 > Q('.247'))
    check((3*lo+1)/4 <= Q('.448'))
    upper = [['.4426','.4635','.4766','.4825','.4822'],
             ['.4822','.4885','.4877','.4807','.4683']]
    for i in (0, 1):
        def cubic(u):
            z = (i+u)/2
            a = (1+z)/4
            chord = (lo,mid)[i]*(1-u)+(mid,hi)[i]*u
            return (1-a)*chord+a*((1-z/3)**2-Q('.022'))
        coeff = bernstein(cubic)
        check(all(v <= Q(cap) < Q('.489') for v,cap in zip(coeff,upper[i])))
        print("Ordinary pair Bernstein row", i, *coeff)
    check((1-2*Q('.1354')-Q('.489')-12*eps)/4 > Q('.06'))
    check(lo+(hi-lo)/6+(1-lo)/4 < Q('.49'))
    for j in range(3):
        def terminal(z):
            a = (1+z)/4
            A, B, C = hi+(1-hi)*z, lo+(hi-lo)*z, 1-2*z/3
            return B+(C-B)*a+(0*z, lo-B+A-B, A-C+A-B)[j]/6
        top = quad_max(terminal)
        check(top < Q('.617'))
        print("Terminal pair quadratic", j, "maximum", top)
    check(Q('.617')+4*eps < Q('.62'))
    check((1-Q('.62'))/4 >= Q('.095'))


def terminal_polytope():
    # Enumerate vertices of the box with the four triangle inequalities.
    # After fixing the coordinates at box bounds, a vertex needs as many
    # independent tight triangle equations as there are free coordinates.
    from itertools import combinations, product
    edges = list(combinations(range(4), 2))
    triangles = [[int(u in t and v in t) for u,v in edges]
                 for t in combinations(range(4), 3)]
    feasible = set()
    for size in range(5):
        for free in combinations(range(6), size):
            fixed = [j for j in range(6) if j not in free]
            for values in product((0,1), repeat=len(fixed)):
                x = dict(zip(fixed, values))
                for active in combinations(triangles, size):
                    rows = [[Q(r[j]) for j in free]+
                            [Q(2-sum(r[j]*x[j] for j in fixed))]
                            for r in active]
                    for i in range(size):
                        p = next((k for k in range(i,size) if rows[k][i]),None)
                        if p is None:
                            break
                        rows[p],rows[i] = rows[i],rows[p]
                        rows[i] = [v/rows[i][i] for v in rows[i]]
                        for k in range(size):
                            if k != i:
                                rows[k] = [a-rows[k][i]*b for a,b in zip(rows[k],rows[i])]
                    else:
                        x.update({j:rows[i][-1] for i,j in enumerate(free)})
                        if min(x.values())<0 or max(x.values())>1:
                            continue
                        if any(sum(r[j]*x[j] for j in x)>2 for r in triangles):
                            continue
                        check(set(x.values()) <= {0,1})
                        feasible.add(tuple(int(x[j]) for j in range(6)))
    check(len(feasible)==41)
    print("All", len(feasible), "vertices of the terminal allocation polytope are integral")


if __name__ == '__main__':
    signs()
    terminal_polytope()
    T, W, K, L, M = map(Q, ('.06','.095','.15','.61','.131'))
    check(L*Q('.216') > M and M-L*b/2 < Q('.09') and 4*K <= L)
    check(K*Q('.695') < b/2)
    payments(T, W, K, M, K, K*Q('.695'))
    maxima(L)
    cycles(T, W, K, L, fractional=True)
