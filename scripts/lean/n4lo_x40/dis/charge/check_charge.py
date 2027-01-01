"""Compare the matched detector to timelike cuts and test the unresolved color span."""
import json
from pathlib import Path
import re
import sympy as s
from even import COLORS, UNITS, b0, ep
from graphs import DATA

HERE=Path(__file__).parent
zetas={f'z{i}':s.zeta(i) for i in range(2,8)}
missing={c:s.Symbol('x31'+c) for c in COLORS[3] if c!='Fff'}


def parse(t):
    t=re.sub(r'Zeta\[([2357])\]',r'z\1',t.replace(' ',''))
    if not re.fullmatch(r'(?:Pi|ep|e|z[2-7]|x31[FfA]{3}|[0-9*/^()+-])+',t):
        raise ValueError(t)
    return s.expand(s.sympify(t,locals=dict(zetas,e=ep,Pi=s.pi)))


def read(path):
    return json.loads(path.read_bytes())


def verify(parity):
    data=read(DATA/(parity+'.json'))
    rows=data['detector']
    assert rows.keys()==UNITS.keys() and data['poles_cancelled']
    assert {c for c in COLORS[4] if 'X' in rows[c]}=={'FFFF','QFA','QFF','Ffff'}
    x={c:parse(row.get('X',row.get('X_formula'))) for c,row in rows.items()}
    dep=sum(UNITS[c]*x[c] for c in COLORS[4])
    for c,z in missing.items():
        assert s.expand(dep.diff(z)-b0*UNITS[c])==0
    for c in ('FFFA','FFAA','FAAA'):
        terms=[k for k in COLORS[4] if k.replace('f','A')==c]
        combo=sum(x[k]*s.Rational(11,4)**k.count('f') for k in terms)
        assert s.expand(combo-parse(data['physical_beta0_zero'][c]))==0
    if parity=='even':
        for k,row in read(DATA/'even_chain.json').items():
            assert x[k]==parse(row['X']['0']) and parse(rows[k]['rho'])==parse(row['rho'])
        assert len(data['su3_B_alpha_s_over_pi'])==10
    else:
        assert set(data['poles_cancelled'])==rows.keys() and data['fourth_DIS_source']=='bare V'
        cuts=read(HERE/'odd_inputs.json')
        slopes={k:parse(v) for k,v in cuts['cut_slopes'].items()}
        for k in ('FF','FA'):
            slopes[k]+=ep**2*parse(cuts['additional_slopes'][k])
        for k,row in read(HERE/'odd_x22/x22.json').items():
            assert s.expand(sum(ep**int(i)*parse(v) for i,v in row['X'].items())-x[k]-slopes[k])==0
        for line in (DATA/'odd.txt').read_text().splitlines():
            if m:=re.fullmatch(r'X ([1-4]) (.+)',line):
                k='F'+'f'*(int(m[1])-1)
                assert s.expand(parse(m[2])-x[k]-slopes.get(k,0))==0
        critical,=[t for t in (DATA/'odd.txt').read_text().splitlines() if t.startswith('critical 4 ')]
        assert parse(rows['Ffff']['critical'])==parse(critical.split(' ',2)[2])
    for k in COLORS[4]:
        rho=parse(rows[k]['rho' if parity=='even' else 'critical'])
        print(parity,k,round(float(rho),6),round(float(x[k]),6) if not x[k].free_symbols else 'open')


if __name__=='__main__':
    assert __debug__
    for mode,controls in read(DATA/'nf2.json').items():
        source=read(DATA/(mode+'4.json')) if mode!='W' else dict(FFff='0',FAff='0')
        assert set(controls)=={'FFff','FAff'}
        for k,value in controls.items():
            assert parse(value)==parse(source[k])
    for name in ('even','odd'):
        verify(name)
