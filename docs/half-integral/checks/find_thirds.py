"""Optional search for the coefficients checked by thirds.py. Requires NumPy and SciPy.
Write a candidate JSON to stdout. The verifier alone is authoritative.
"""
import json
import numpy as np
from scipy.optimize import linprog
from thirds import SCALE, TARGET, cases, key, rows, symbols


def search(sizes,single):
    records = list(rows(sizes,single))
    symbols_w = dict(symbols(sizes))
    phi = np.array([r[2] for r in records],dtype=float)
    obj = np.array([r[3] for r in records],dtype=float)
    indicators = np.array([[b==r[0] for b in symbols_w] for r in records],dtype=float)
    constraints = np.hstack([phi,indicators])
    target = np.array(list(TARGET)*(len(sizes)+1))/200
    probs = np.array(list(symbols_w.values()))/sum(symbols_w.values())
    rhs = np.r_[target,np.zeros(phi.shape[1]-len(target)),probs]
    bounds = [(0,None) if i<len(target) and i%4!=3 else (None,None)
              for i in range(len(rhs))]
    result = []
    for column in obj.T:
        res = linprog(-rhs,A_ub=constraints,b_ub=column,bounds=bounds,method='highs')
        if not res.success:
            raise ArithmeticError(res.message)
        result.append([round(SCALE*float(v)) for v in res.x[:phi.shape[1]]])
    return result


def search_core(case):
    import thirds_core as core
    laws = list(core.distributions(case))
    data = list(core.rows(case))
    phi = np.array([r[1] for r in data],dtype=float)
    obj = np.array([r[2] for r in data],dtype=float)
    indicators = np.array([[b==r[0] for b in laws[0]] for r in data],dtype=float)
    # One set of moment coefficients for every feasible symbol distribution.
    mat = np.hstack([phi,indicators,np.zeros((len(data),1))])
    constraints = np.vstack([mat]+[np.r_[np.zeros(phi.shape[1]),
                          [-float(d[b]) for b in laws[0]],1] for d in laws])
    target = np.array(list(TARGET)*(1 if case=='three' else 2))/200
    goal = np.r_[target,np.zeros(mat.shape[1]-len(target)-1),1]
    bounds = [(0,None) if i<len(target) and i%4!=3 else (None,None)
              for i in range(len(goal))]
    result = []
    for column in obj.T:
        res = linprog(-goal,A_ub=constraints,b_ub=np.r_[column,np.zeros(len(laws))],
                      bounds=bounds,method='highs')
        if not res.success:
            raise ArithmeticError(res.message)
        result.append([round(SCALE*float(v)) for v in res.x[:phi.shape[1]]])
    return result


if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--core']:
        import thirds_core as core
        cert = {k:search_core(k) for k in core.cases()}
    elif not sys.argv[1:]:
        cert = {key(k,i):search(k,i) for k,i in cases()}
    else:
        raise SystemExit('usage: python3 find_thirds.py [--core]')
    print(json.dumps(cert,separators=(',',':')))
