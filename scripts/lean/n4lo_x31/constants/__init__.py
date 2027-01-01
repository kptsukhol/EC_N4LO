"""Common exact SymPy Euler basis for physical longitudinal cuts."""
from functools import cache
from pathlib import Path
import json
import re
import mpmath as mp
import sympy as sp
from sympy.parsing.mathematica import parse_mathematica

RESULTS = Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31'


@cache
def _rules():
    data = json.loads((RESULTS/'constants/words.json').read_text())
    return {w:sp.sympify(x) for w,x in data.items()}


def normalize(expr):
    """Map the three-parton H and inclusive z5_3 to the tagged basis."""
    f = sp.sympify(expr)
    sub = {sp.Symbol('z5_3'):_rules()['ccccdccd']}
    sub.update({sp.Symbol(f'z{n}'):sp.zeta(n) for n in (4,6,8)})
    for t in f.atoms(sp.Function):
        if t.func.__name__ == 'H':
            w = ''.join(chr(99+int(i)) for i in t.args)
            if w not in _rules():
                raise ValueError(f'missing endpoint {t}')
            sub[t] = _rules()[w]
        elif t.func.__name__ == 'Zeta':
            sub[t] = sp.zeta(*t.args)
    f = f.xreplace(sub).xreplace({sp.zeta(n):sp.Symbol(f'z{n}') for n in (3,5,7,9,11)})
    f = f.expand().subs(sp.pi**2,6*sp.Symbol('z2')).expand()
    if f.has(sp.pi,sp.Float,sp.Function):
        raise ValueError(f'unmapped constant in {f}')
    return f


def vvstar(color='FFF',series=None):
    """Bare one-loop square, coefficients of eps^-4 through eps^1."""
    rows = parse_mathematica((series or RESULTS/'vvstar/series.wl').read_text())
    if len(rows)!=3 or any(len(row)!=6 for row in rows):
        raise ValueError('unexpected VV*R shape')
    row = rows[('FFF','FFA','FAA').index(color)]
    return {j:normalize(f) for j,f in enumerate(row,-4)}


def vvr(color='FFF',series=None):
    """Bare two-loop/tree interference, eps^-6 through eps^1."""
    parts=['PA','NA','NB','PE']
    if series is not None:
        text = series.read_text()
    elif color=='FFF':
        path=RESULTS/'vvr_integration'
        parts.append('vertex')
    else:
        if color not in ('FFA','FAA','FFf','FAf','S'):
            raise ValueError(color)
        path=RESULTS/'vvr_color_integration'/color
    if series is None:
        text = (path/'series.wl').read_text()
    entries = re.findall(r'"(\w+)"\s*->\s*(\{[^{}]*\})', text)
    if [k for k,x in entries]!=parts+['VVR']:
        raise ValueError('unexpected VVR components')
    rows = [parse_mathematica(x) for k,x in entries]
    if any(len(row)!=8 for row in rows):
        raise ValueError('unexpected VVR shape')
    result = {}
    for j,col in enumerate(zip(*rows),-6):
        result[j] = normalize(col[-1])
        if normalize(sum(col[:-1])) != result[j]:
            raise ValueError(f'VVR component mismatch at eps^{j}')
    return result


@cache
def _g(w,dps):
    if not w or w[0]==1 or w[-1]==0:
        raise ValueError(f'nonconvergent GPL {w}')
    # Split at 1/2. Store the Taylor coefficients already scaled by 2^-n.
    N = 4*dps+32
    def half(letters):
        c = [mp.mpf(1)]+[mp.mpf(0)]*N
        for a in reversed(letters):
            if not a:
                c = [mp.mpf(0)]+[c[n]/n for n in range(1,N+1)]
            else:
                q = mp.mpf(0)
                for n in range(1,N+1):
                    q = (q-c[n-1])/(2*a)
                    c[n-1] = q/n
                c = [mp.mpf(0)]+c[:-1]
        return mp.fsum(c)
    with mp.workdps(dps+10):
        return mp.fsum((-1)**i*half(tuple(1-a for a in w[:i][::-1]))*half(w[i:])
                       for i in range(len(w)+1))


@cache
def _constant(name,dps):
    with mp.workdps(dps+10):
        if name == 'ln2':
            return mp.log(2)
        if re.fullmatch('z[2-9]|z11',name):
            return mp.zeta(int(name[1:]))
        if re.fullmatch('h[1357]+',name):
            w = tuple(a for n in name[1:] for a in [0]*(int(n)-1)+[-1])
        elif re.fullmatch('g[a-e]+',name):
            w = tuple(ord(a)-99 for a in name[1:])
        else:
            raise ValueError(f'unknown constant {name}')
        return _g(w,dps)


def numeric(expr,dps=50):
    """Numerical value of an exact cut expression, in mpmath arithmetic."""
    f = normalize(expr)
    syms = list(f.free_symbols)
    with mp.workdps(dps+25):
        args = [_constant(str(u),dps+25) for u in syms]
        return mp.mpf(sp.lambdify(syms,f,'mpmath')(*args))
