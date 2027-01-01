"""Insert only complete timelike slopes in the spin-one DIS matching formula."""
import argparse
import json
from pathlib import Path

from check_charge import parse,missing,read,DATA
from even import COLORS,UNITS,b0,ep
import sympy as s


def normalize(expr):
    return expr.xreplace({s.zeta(i):s.Symbol(f"z{i}") for i in (3,5,7)}).expand().subs(s.pi**2,6*s.Symbol("z2")).expand()


def match(cuts, parity):
    done = cuts['assembled']
    ref = read(DATA/(parity+'.json'))
    rows = ref['detector']
    if parity=='even':
        assert ref['poles_cancelled'] and cuts['Fff_chain_checked']
        assert set(done) == set(cuts['poles_cancelled']) == set(cuts['X30_checked'])
        assert set(done) == set(COLORS[3])-set(cuts['pending'])
        chain = parse(read(DATA/'even_chain.json')['Fff']['X']['1'])
    else:
        assert set(ref['poles_cancelled'])==rows.keys()
        assert set(done) == set(cuts['all_poles_checked']) == set(cuts['X30_checked'])
        chain = parse(read(Path(__file__).with_name('odd_inputs.json'))['cut_slopes']['Fff']).coeff(ep)
    assert parse(done['Fff']['X31']) == chain
    values = {missing[c]:parse(d['X31']) for c,d in done.items() if c!='Fff'}
    assert not any(v.free_symbols for v in values.values())
    resolved = {}
    poly = 0
    x = {}
    for c in COLORS[4]:
        row = rows[c]
        expr = parse(row.get('X',row.get('X_formula')))
        poly += UNITS[c]*expr
        x[c] = expr.xreplace(values).expand()
        if parity=='even':
            aq = parse(row.get('aQ',row.get('aQ_formula'))).xreplace(values)
            assert (aq+3*x[c]/2).expand()==0
        if not x[c].free_symbols:
            result = dict(X=str(normalize(x[c])))
            if parity=='even':
                result['aQ'] = str(normalize(aq))
            result['decimal'] = str(x[c].evalf(45))
            resolved[c] = result
    for c,z in missing.items():
        assert (poly.diff(z)-b0*UNITS[c]).expand()==0
    for c,target in ref['physical_beta0_zero'].items():
        terms = [k for k in COLORS[4] if k.replace('f','A')==c]
        value = sum(x[k]*s.Rational(11,4)**k.count('f') for k in terms)
        assert (value-parse(target)).expand()==0
    return dict(slopes={c:d['X31'] for c,d in done.items()},physical=resolved,
                pending=[c for c in COLORS[4] if c not in resolved])


if __name__=='__main__':
    assert __debug__
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('cuts',type=Path)
    p.add_argument('--parity',choices=('even','odd'),default='even')
    a = p.parse_args()
    print(json.dumps(match(read(a.cuts),a.parity),indent=1))
