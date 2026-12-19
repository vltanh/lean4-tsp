"""Exact local certificates for third-integral cycle cuts. Python standard library.
Run thirds.py to check. The optional find_thirds.py uses SciPy to search again.
All scores are in units of 1/12. The four test functions are min(score, knot).
"""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

KNOTS = (-6, 0, 6, 12)
GRID = (-12,) + KNOTS
LAW = (36, 32, 49, 30, 53)  # denominator 200
TARGET = tuple(sum(p*min(j,s) for p,s in zip(LAW,GRID)) for j in KNOTS)
SCALE = 10**8
FILE = Path(__file__).with_name('thirds_dual.json')


def require(condition):
    if not condition:
        raise ArithmeticError('thirds certificate failed')


def cases():
    for sizes in ((3,), (1,2), (2,1), (1,1,1)):
        for single in range(len(sizes)):
            yield sizes, single


def symbols(sizes):
    # State 0 means no retained label was selected. Otherwise the state
    # is the one-based index of a selected label within that source.
    for b in product(*(range(int(k==3),k+1) for k in sizes)):
        w = 1
        for k,c in zip(sizes,b):
            w *= (3-k if c==0 else 1)
        yield b,w


def vertices(sizes, odd):
    # Variables are the old scores, followed by the fresh score.
    # The even case includes the halfspace sum(k_i v_i) + 3 f <= 0.
    coeff = sizes+(3,)
    for point in product(GRID,repeat=len(coeff)):
        if odd or sum(c*x for c,x in zip(coeff,point)) <= 0:
            yield point
    if odd:
        return
    for i,a in enumerate(coeff):
        for other in product(GRID,repeat=len(sizes)):
            v = list(other)
            v.insert(i,0)
            num = -sum(c*x for c,x in zip(coeff,v))
            require(num%a==0)
            v[i] = num//a
            if -12 < v[i] < 12 and v[i] not in GRID:
                yield tuple(v)


def objectives(sizes,single,b,v):
    f = v[-1]
    left = v[single]
    right = sum(k*x for k,x in zip(sizes,v))-left
    a,bval = 2*f+left, f+right  # three times incoming averages
    x = int(b[single]==1)
    y = (sum(int(c!=0) for c in b)-x)%2
    # At a selected fresh label in A, its total parity is x xor 1.
    # At a selected fresh label in B, its total parity is y xor 1.
    cap_a = min(36, -a if x else 36, -bval if not y else 36)
    cap_b = min(36, -a if not x else 36, -bval if y else 36)
    return tuple(2*min(3*j,cap_a)+min(3*j,cap_b) for j in KNOTS)


def centered(sizes):
    # For a fixed prefix each symbol except the last gives a centered
    # indicator. Multiplying by the corresponding old score test gives
    # a function of mean zero.
    choices = list(symbols(sizes))
    out = []
    for i in range(len(sizes)):
        prefixes = sorted(set(b[:i] for b,w in choices))
        for p in prefixes:
            sub = [(b,w) for b,w in choices if b[:i]==p]
            total = sum(w for b,w in sub)
            for c,w in sub[:-1]:
                out.append((i,p,total,c,w))
    return out


def features(sizes,b,v,centers):
    basis = [tuple(min(x,j) for j in KNOTS) for x in v]
    result = [z for row in basis for z in row]
    for i,p,m,c,w in centers:
        coeff = m*int(b==c)-w*int(b[:i]==p)
        result.extend(coeff*z for z in basis[i])
    return result


def rows(sizes,single):
    centers = centered(sizes)
    for b,w in symbols(sizes):
        odd = sum(c!=0 for c in b)%2
        for v in vertices(sizes,odd):
            yield b,w,features(sizes,b,v,centers),objectives(sizes,single,b,v)


def key(sizes,single):
    return ''.join(map(str,sizes))+'-'+str(single)


def verify(sizes,single,certificate):
    choices = dict(symbols(sizes))
    n = len(sizes)+1
    require(len(certificate)==4)
    for beta in certificate:
        require(len(beta)==4*(n+len(centered(sizes))))
        require(all(type(z) is int for z in beta))
        require(all(z>=0 for i,z in enumerate(beta[:4*n]) if i%4!=3))
    minimum = [dict() for j in KNOTS]
    count = 0
    for b,w,phi,obj in rows(sizes,single):
        count += 1
        for j,beta in enumerate(certificate):
            gap = SCALE*obj[j]-sum(x*z for x,z in zip(phi,beta))
            minimum[j][b] = min(gap,minimum[j].get(b,gap))
    margins = []
    for j,beta in enumerate(certificate):
        offset = Q(sum(w*minimum[j][b] for b,w in choices.items()),sum(choices.values()))
        moments = Q(sum(y*z for y,z in zip(TARGET*n,beta)),200)
        slack = ((offset+moments)/(9*SCALE)-Q(TARGET[j],200))/12
        require(slack>Q(1,2000))
        margins.append(slack)
    print(key(sizes,single), count, 'vertices, slack in millionths rounded down',
          *(int(10**6*x) for x in margins))
    return count


if __name__=='__main__':
    require(sum(LAW)==200 and Q(TARGET[-1],200*12)==Q(2,25))
    require(Q(3,2)-Q(2,25)/8==Q('1.49'))
    dual = json.loads(FILE.read_text())
    count = sum(verify(k,i,dual[key(k,i)]) for k,i in cases())
    print(4*len(dual), 'bounds on', count, 'states. All slacks exceed 1/2000.')
