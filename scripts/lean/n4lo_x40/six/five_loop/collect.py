"""Contract the six-cut weights with the generic-d Kira rules."""
import json
from pathlib import Path
import re
import sys

from flint import fmpq_poly
import sympy as sp

from prepare import labels
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'n4lo_x31'))
from catalog.collect import fraction, add, sympy_poly

atom = r'six\[(?:-?\d+,){19}-?\d+\]'
term = re.compile(r'([+-])\s*('+atom+r')(?:\*([()0-9d+*/^-]+))?')


def parse(raw):
    raw = raw.strip()
    assert raw.startswith('{') and raw.endswith('}')
    rules = {}
    for entry in raw[1:-1].strip().split('\n,\n'):
        lhs,rhs = entry.split('->')
        lhs = lhs.strip()
        assert re.fullmatch(atom,lhs) and lhs not in rules
        vals = {}
        for line in rhs.strip().splitlines():
            sign,k,c = term.fullmatch(line.strip()).groups()
            a,b = fraction(c)
            add(vals,k,-a if sign=='-' else a,b)
        assert vals
        rules[lhs]=vals
    return rules


def contract(work):
    root = work/'results/six'
    master = [row.split()[0] for row in (root/'masters').read_text().splitlines()]
    dec = parse((root/'kira_target.m').read_text())
    rows = json.loads((work/'weights.json').read_text())
    assert dec.keys()<=rows.keys()
    weights = {}
    stopped = []
    for target,rec in rows.items():
        if target not in dec:
            assert target in master
            stopped.append(target)
            dec[target]={target:(fmpq_poly(1),fmpq_poly(1))}
        scale = fmpq_poly(rec['weight'])
        for k,(a,b) in dec[target].items():
            assert k in master
            add(weights,k,scale*a,b)
    assert set(weights)==set(master) and len(master)==13 and len(rows)==45
    result = {k:str(sp.factor(sympy_poly(weights[k][0])/sympy_poly(weights[k][1]))) for k in master}
    return dict(propagators=['k1^2','k2^2','k3^2','k4^2','k5^2','(q-k1-k2-k3-k4-k5)^2']+
                ['(q-k1)^2-1' if k=='x1' else k for k in labels],
                targets=len(rows),rules=len(rows)-len(stopped),unchanged=stopped,
                masters=len(master),weighted=result)


if __name__=='__main__':
    assert __debug__
    work = Path(sys.argv[1])
    full = contract(work)
    w = full['weighted']
    weights = [sp.sympify(v).subs({'d':4}) for v in w.values()]
    assert all(c.is_Rational for c in weights)
    (work/'d4.json').write_text(json.dumps(dict(masters=list(w),weights_d4=list(map(str,weights))),indent=2)+'\n')
    print(json.dumps(full,indent=2))
