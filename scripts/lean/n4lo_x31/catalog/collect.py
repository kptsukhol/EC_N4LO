"""Weight a single cut_kira.py project, keeping unresolved integrals literal."""
import ast
from functools import lru_cache
import operator
import json
from pathlib import Path
import re

from flint import fmpq, fmpq_poly
import sympy as s

from . import inclusive, match

d = s.Symbol('d')
X = (0,)*5
HEAD = r'ps\[(-?\d+(?:,-?\d+){13})\]'
TERM = re.compile(r'([+-])\s*'+HEAD+r'(?:\*([()0-9d+*/^-]+))?')


def indices(text):
    return tuple(map(int, text.split(',')))


def parse_head(text):
    m = re.fullmatch(HEAD, text)
    if not m:
        raise ValueError(text)
    return indices(m[1])


def poly(node):
    if isinstance(node, ast.Name) and node.id == 'd':
        return fmpq_poly([0,1])
    if isinstance(node, ast.Constant) and isinstance(node.value,int):
        return fmpq_poly(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -poly(node.operand)
    if isinstance(node, ast.BinOp):
        if isinstance(node.op, ast.Pow):
            return poly(node.left)**node.right.value
        op = {ast.Add:operator.add, ast.Sub:operator.sub, ast.Mult:operator.mul, ast.Div:operator.truediv}
        return op[type(node.op)](poly(node.left),poly(node.right))
    raise ValueError(ast.dump(node))


@lru_cache(8192)
def fraction(expr):
    # Read expanded Fermat and nested Horner FireFly syntax in Q[d].
    tree = ast.parse((expr or '1').replace('^','**'), mode='eval').body
    if isinstance(tree,ast.BinOp) and isinstance(tree.op,ast.Div):
        return poly(tree.left), poly(tree.right)
    return poly(tree), fmpq_poly(1)


def add(acc, key, num, den):
    if key in acc:
        a,b = acc[key]
        num,den = a*den + b*num,b*den
    if not den:
        raise ZeroDivisionError(key)
    if num:
        g = num.gcd(den)
        acc[key] = num/g, den/g
    else:
        acc.pop(key,None)


def sympy_poly(p):
    return sum(s.Rational(int(t.p),int(t.q))*d**j for j,t in enumerate(p.coeffs()) if t)


@lru_cache(16384)
def identify(n, props, nu):
    """Only a simple cut can set p1²=0 in the shifted detector denominator."""
    if any(i < 1 for i in nu[:n]):
        raise ValueError(f'Lost cut {nu}')
    nt = nu[n+props.index(X)] if X in props else 0
    # Kira's (q-p1)^2-1 is minus (x1-p1^2). Keep that extension for cut dots.
    sign = -1 if nt % 2 else 1
    if all(i == 1 for i in nu[:n]) and min(nu[n:]) >= 0 and nt <= 1:
        den = [v for v,k in zip(props,nu[n:]) if v != X for _ in range(k)]
        if not nt:
            ids = inclusive(n, den)
            if ids:
                return min(ids), sign
        rows = match(n, den, nt or None)
        if rows:
            return ('tag' if nt else 'dx') + f'[{rows[0]}]', sign
    return 'native'+json.dumps((n,props,nu),separators=(',',':')), sign


def rules(path, targets):
    ps = path/'results/ps'
    masters = {parse_head(line.split('#')[0].strip()) for line in (ps/'masters').read_text().splitlines()}
    table = (ps/'kira_targets.m').read_text().strip()
    if not (table.startswith('{') and table.endswith('}')):
        raise ValueError('incomplete Kira table')
    pending = set(targets)
    native = {}
    rules = table[1:-1].strip()
    for rule in rules.split('\n,\n') if rules else []:
        lhs, rhs = rule.split('->')
        target = parse_head(lhs.strip())
        pending.remove(target)
        dst = native[target] = {}
        if rhs.strip() == '0':
            continue
        if not rhs.strip():
            raise ValueError('empty RHS')
        for line in rhs.strip().splitlines():
            m = TERM.fullmatch(line.strip())
            if not m:
                raise ValueError(f'Unexpected Kira RHS {line[:100]}')
            nu = indices(m[2])
            num,den = fraction(m[3])
            add(dst,nu,-num if m[1]=='-' else num,den)
    for nu in pending:
        if nu not in masters:
            raise ValueError(f'Missing Kira target {nu}')
        native[nu] = {nu:(fmpq_poly(1),fmpq_poly(1))}
    return native


def collect(path, raw=False):
    path = Path(path)
    g = json.loads((path/'group.json').read_text())
    n, src = g['n'],g['source']
    props = tuple(map(tuple, src['den']+src['extra']))
    if n+len(props) != 14 or len(set(props)) != len(props):
        raise ValueError('inconsistent propagators')
    if g['input_sign'] != (-1 if X in props else 1):
        raise ValueError('incorrect input sign')
    targets = [parse_head(line) for line in (path/'targets').read_text().splitlines()]
    weights = {}
    for group in [src]+g.get('also',[]):
        if group['den'] != src['den'] or group['extra'] != src['extra'] or len(group['pow']) != len(src['den']):
            raise ValueError('incompatible source')
        base = (1,)*n + tuple(group['pow'])
        sign = g['input_sign'] if X in props and base[n+props.index(X)] % 2 else 1
        for p, coeff in group['terms']:
            nu = base + tuple(-a for a in p)
            if nu in weights:
                raise ValueError(f'duplicate source {nu}')
            weight = fmpq_poly([fmpq(coeff.get(str(j),'0')) for j in range(max(map(int,coeff))+1)])
            weights[nu] = sign*weight
    if list(weights) != targets or not targets:
        raise ValueError('targets and source terms disagree')
    native = {}
    for source, terms in rules(path,targets).items():
        for nu,(p,q) in terms.items():
            add(native,nu,weights[source]*p,q)
    acc = {}
    for nu,(a,b) in native.items():
        label,sign = identify(n,props,nu)
        add(acc,label,sign*a,b)
    if raw:
        return acc
    return {key:s.cancel(sympy_poly(a)/sympy_poly(b)) for key,(a,b) in acc.items()}


if __name__ == '__main__':
    # Exact five-body controls E[1/x1^j] with both Kira output formats.
    from tempfile import TemporaryDirectory
    from itertools import combinations
    from cut_kira import write
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        extra = [[int(i in pair) for i in range(5)] for pair in combinations(range(5),2)]
        extra.remove([1,1,0,0,0])
        extra.remove([0,0,0,1,1])
        src = dict(den=[list(X)], extra=extra, pow=[1], terms=[([0]*8,{'1':'1'})])
        write(root,5,src,[(1,1)],6,also=[dict(src,pow=[i],terms=[([0]*8,{'0':'1'})])
                                         for i in (2,-1)])
        a,b,c = (root/'targets').read_text().splitlines()
        ps = root/'results/ps'
        ps.mkdir(parents=True)
        m = 'ps[1,1,1,1,1,0,0,0,0,0,0,0,0,0]'
        (ps/'masters').write_text(m+' # 31\n')
        r1 = f'{a} ->\n + {m}*((-5*d+12)/(2*d-6))'
        r2 = f'{b} ->\n + {m}*((((25/4)*d+(-65/2))*d+42)/((d+(-7))*d+12))'
        r3 = f'{c} ->\n + {m}*(-2/5)'
        (ps/'kira_targets.m').write_text('{\n'+'\n,\n'.join((r1,r2,r3))+'\n}')
        h = d/2-1
        expected = (5*h-1)/(2*h-1)*(d+(5*h-2)/(2*h-2)) + s.Rational(2,5)
        assert s.cancel(collect(root)['RRRR[1]']-expected) == 0
        (ps/'kira_targets.m').write_text('{\n'+r1+'\n}')
        try:
            collect(root)
        except ValueError as exc:
            assert 'Missing Kira target' in str(exc)
        else:
            raise AssertionError('accepted incomplete table')
        print('PASS mixed detector powers, Horner and expanded coefficients, missing target rejection')
