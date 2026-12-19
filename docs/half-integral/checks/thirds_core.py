"""Mixed-source local tests for a supplied Hamiltonian core.
Scores use the same scale of 12 as thirds.py, with exact fractions for 24/25.
"""
from fractions import Fraction as Q
from itertools import product
from thirds import GRID, KNOTS, TARGET, SCALE, require, FILE
import json

T = Q(24,25)
CORE_FILE = FILE.with_name('thirds_core_dual.json')


def cases():
    yield 'two-left'
    yield 'two-right'
    yield 'three'


def distributions(case):
    # First two entries are the bits of the two core labels. The third
    # entry is the outcome of the other old link, selected with chance 1/3.
    if case!='three':
        for p in (Q(0),Q(1,6)):
            yield {(i,j,z):([Q(1,3)+p,Q(1,3)-p,p][i+j])*Q(2-z,3)
                   for i,j,z in product((0,1),repeat=3)}
    else:
        # Bit of the distinguished label, count on the other two.
        for p,u in [(Q(0),Q(0)),(Q(1,4),Q(0)),(Q(1,4),Q(1,4))]:
            yield {(0,0):p,(1,0):Q(1,3)-u,(0,1):Q(2,3)-2*p+u,
                   (1,1):u,(0,2):p-u}


def points(three,even):
    # When h is on a grid knot, f may also lie on the oblique boundary.
    # Conversely a fixed f at a knot can determine a free h.
    for h in ((T,) if three else GRID):
        top = -(2*T+h)/3
        for f in GRID:
            if not even or f<=top:
                yield h,f
        if even and top not in GRID:
            yield h,top
    if even and not three:
        for f in GRID:
            h = -2*T-3*f
            if -12<h<12 and h not in GRID:
                yield h,f


def rows(case):
    three = case=='three'
    for b in next(distributions(case)):
        x = b[2] if case=='two-right' else b[0]
        y = (sum(b)-x)%2
        for h,f in points(three,(x+y)%2==0):
            left = h if case=='two-right' else T
            a = 2*f+left
            c = f+2*T+h-left
            ca = min(36,-a if x else 36,-c if not y else 36)
            cb = min(36,-a if not x else 36,-c if y else 36)
            obj = [2*min(ca,3*j)+min(cb,3*j) for j in KNOTS]
            features = [min(v,j) for v in ((f,) if three else (h,f)) for j in KNOTS]
            if not three:
                for pair in product((0,1),repeat=2):
                    features += [int(b[:2]==pair)*(3*b[2]-1)*min(h,j) for j in KNOTS]
            yield b,features,obj


def verify(case,beta):
    n = 1 if case=='three' else 2
    distributions_list = list(distributions(case))
    marg = []
    data = list(rows(case))
    require(len(beta)==4)
    for j,coeff in enumerate(beta):
        require(len(coeff)==len(data[0][1]))
        require(all(type(v) is int for v in coeff))
        require(all(v>=0 for i,v in enumerate(coeff[:4*n]) if i%4!=3))
        offsets = {}
        for b,phi,obj in data:
            gap = SCALE*obj[j]-sum(u*v for u,v in zip(coeff,phi))
            offsets[b] = min(offsets.get(b,gap),gap)
        least = min(sum(w*offsets[b] for b,w in d.items()) for d in distributions_list)
        credit = Q(sum(v*z for v,z in zip(TARGET*n,coeff)),200)
        gap = ((least+credit)/(9*SCALE)-Q(TARGET[j],200))/12
        require(gap>Q(1,2000))
        marg.append(int(gap*10**6))
    print(case,len(data),'vertices, slack in millionths rounded down',*marg)


if __name__=='__main__':
    dual = json.loads(CORE_FILE.read_text())
    for case in cases():
        verify(case,dual[case])
