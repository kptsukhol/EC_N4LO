"""Literal maps to the stripped four-loop cut tables at q^2=1.

The five columns of an input momentum are coefficients of (p1,...,pn,
k1,...,k_{5-n}). Repeat entries for dots. Output map rows give each of the
four table momenta and q in those same coordinates. No numerator, cut dot or
detector power other than 0 or -1 is implicit.
"""
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from operator import index
from pathlib import Path
import re

from sympy import Matrix

TAGGED = Path('/tmp/x31-tagged/denominators-4l.m')
ANC = Path('/tmp/x31-catalog/anc')
UNIT = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))


def checked(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Unexpected source {path}')
    return raw.decode('ascii')


def momentum(s):
    terms = s.replace(' ', '').replace('-', '+-').split('+')
    return tuple(sum((t == x) - (t == '-'+x) for t in terms)
                 for x in ('l1', 'l2', 'l3', 'l4', 'q'))


def times(v, a):
    return tuple(a*x for x in v)


def orient(cuts):
    # The squared cut arguments are unsigned. Fix their unique outgoing sum q.
    candidates = (tuple(map(times, cuts, signs)) for signs in product((1, -1), repeat=len(cuts)))
    out, = (c for c in candidates if tuple(map(sum, zip(*c))) == UNIT[4])
    return out


def square(v):
    return max(v, times(v, -1))


def tagged_rows():
    data = checked(TAGGED, '86b1ae5e042c6592cbac4a48dab1de4313d5cd0833933d5d75ee835d7c99a85b')
    for i, line in enumerate(data.splitlines(), 1):
        if i <= 22:  # two-body numerator vanishes
            continue
        props = defaultdict(list)
        for term in line.strip(' {},').split('*'):
            kind, arg, power = re.fullmatch(r'(den|cut|xcut)\[([^]]+)\](?:\^(\d+))?', term).groups()
            props[kind].extend([momentum(arg)] * int(power or 1))
        cuts = orient(props['cut'])
        xcut, = props['xcut']
        tag, = (j for j, p in enumerate(cuts, 1)
                if square(tuple(a-b for a,b in zip(UNIT[4], p))) == square(xcut))
        yield i, cuts, tuple(props['den']), tag


def inclusive_rows():
    data = checked(ANC/'topologies', '4bdcb35a93f33b6c956232f04b67bb52a4115274b73b5adc4b65a7707be1d622')
    top = {name: tuple(map(momentum, args.replace('p','l').split(',')))
           for name, args in re.findall(r'(\w) -> \{([^}]+)\}', data)}
    data = checked(ANC/'masters', '697b5707460bb5e5f4d590d62688160cb6385045125b88b1a04b50ff3013029a')
    for name, key, args in re.findall(r'((?:RRRR|VRRR|VVRR|VRRV)\[\d+\]) -> (\w)\[([^]]+)\]', data):
        props = defaultdict(list)
        for v, a in zip(top[key], args.split(', '), strict=True):
            props[a].append(v)
        assert set(props) <= {'x', '1', '0'}
        yield name, orient(props['x']), tuple(props['1']), None


def apply(v, matrix):
    return tuple(sum(a*b for a,b in zip(v,col)) for col in zip(*matrix))


def signature(den, transform):
    return tuple(sorted(square(apply(v, transform)) for v in den))


@cache
def inverse(rows):
    mat = Matrix(rows).to_DM()
    if abs(mat.det()) != 1:
        return None
    num, scalar = mat.inv_den()
    assert abs(scalar) == 1
    return tuple(times(map(int,row), int(scalar)) for row in num.to_list())


def frames(cuts, den):
    # Complement the cuts by independent propagators as virtual loop coordinates.
    for pivots in combinations(dict.fromkeys(den), 5 - len(cuts)):
        inv = inverse(cuts + pivots)
        if inv is not None:
            yield pivots, inv


@cache
def lookup(is_inclusive):
    result = defaultdict(dict)
    for name, cuts, den, tag in (inclusive_rows() if is_inclusive else tagged_rows()):
        n = len(cuts)
        for pivots, inv in frames(cuts, den):
            for order in permutations(UNIT[n:]):
                for signs in product((1, -1), repeat=5-n):
                    basis = UNIT[:n] + tuple(map(times, order, signs))
                    transform = tuple(apply(v, basis) for v in inv)
                    sig = signature(den, transform)
                    result[n, sig, tag][name] = transform
                    if tag is not None:
                        result[n, sig, None][name] = transform
    return dict(result)


def _maps(n, den, tag, is_inclusive):
    den = tuple(tuple(map(index, v)) for v in den)
    if n not in (3, 4, 5) or (tag is not None and not 1 <= index(tag) <= n):
        raise ValueError((n,tag))
    if any(len(v) != 5 or not any(v) for v in den):
        raise ValueError(den)
    frame = next(frames(UNIT[:n], den), None)
    if frame is None:
        return {}
    pivots, inv = frame
    sig = signature(den, inv)
    table = lookup(is_inclusive)
    out = {}
    for perm in permutations(range(n)):
        # perm[i] gives the native leg for table cut i.
        labels = perm + tuple(range(n, 5))
        key = tuple(sorted(square(tuple(v[i] for i in labels)) for v in sig))
        t = None if tag is None else perm.index(tag - 1) + 1
        for row, mat in table.get((n, key, t), {}).items():
            if row not in out:
                basis = tuple(UNIT[i] for i in perm) + pivots
                out[row] = tuple(apply(v, basis) for v in mat)
    return out


def maps(n, den, tag=None):
    """Zenodo 15079434 row -> matrix. tag=None integrates with dx, else dx/x."""
    return _maps(n, den, tag, False)


def match(n, den, tag=None):
    return sorted(maps(n, den, tag))


def inclusive(n, den, channel=None):
    """arXiv:1910.07522 master -> matrix, with optional RRRR/VRRR/VVRR/VRRV filter."""
    out = _maps(n, den, None, True)
    return {row: mat for row, mat in out.items() if channel is None or row.split('[')[0] == channel}


D4 = {
    'RRRR': '3852a84a63e7538b58e54a7f82500a832b3b393017775d1d40154bdac65c0802',
    'VRRR': '685ad5a4b406a210f85bc8690e96d73d69bb8ed8651573fdb636e58b89f53fc8',
    'VRRV': '9d00d4f75b488763ddb45bc63ef6d7478a8ffa2e1dd1b7ee86a7ee6ecf14b907',
    'VVRR': '06644582ef97d96282b8591e4a98cc7ef850bbe89766d80089bf2d1dab9cd1ac',
}


@cache
def _series(channel):
    data = ''.join(checked(ANC/(channel+'.d4'), D4[channel]).split())
    data = re.sub(r'Mzv\[([\d,]+)\]', lambda m: 'z'+m[1].replace(',', '_'), data)
    entries = {}
    for i, s in enumerate(re.split(r',(?=SeriesData|1,SeriesData)', data[1:-1]), 1):
        key = f'{channel}[{i}]'
        if s == '1':
            entries[key] = (0, None, ['1'])
            continue
        arr, lo, hi = re.fullmatch(r'SeriesData\[ep,0,\{([^{}]+)\},(-?\d+),(\d+),1\]', s).groups()
        coeffs = arr.replace('^','**').split(',')
        if len(coeffs) != int(hi)-int(lo):
            raise ValueError(key)
        entries[key] = (int(lo), int(hi), coeffs)
    return entries


def values(name, through):
    """Inclusive normalized epsilon coefficients through and including through."""
    from sympy import sympify
    lo, hi, coeffs = _series(name.split('[')[0])[name]
    if hi is not None and through >= hi:
        raise ValueError(f'{name} supplied only through epsilon^{hi-1}')
    return {j: sympify(c).expand() for j, c in enumerate(coeffs, lo) if j <= through}


# (final particles, left loops minus right loops)
CUTS = {'RRR': (5, 0), 'VRR': (4, 1), 'VVR': (3, 2), 'VV*R': (3, 0)}


def prefactor(cut, through):
    """g0^6/a^3 * PSn/PS2 * real part of normalized timelike bubbles.

    Neither 1/(d-2) nor a tree-loop interference multiplicity is included.
    Loop measures in the input amplitudes are d^d k/(i pi^(d/2)) on the
    left and its conjugate on the right.
    """
    from sympy import Rational, Symbol, factorial, pi, zeta
    n, delta = CUTS[cut]
    m = 5-n
    # Truncated exponential: logarithmic derivative of eps^m prefactor.
    dlog = {}
    terms = {0: 1/(factorial(n-2)*factorial(n-1))}
    for j in range(1, through+m+1):
        dlog[j] = sum(Rational(k,i)**j for k in (n-1,n) for i in range(1,k)) - (1-m)*2**j
        if j > 1:
            gamma = n-1+2*m + (1-m)*2**j + m*(-1)**j - (n-1)**j - n**j
            if j % 2:
                dlog[j] += gamma*Symbol(f'z{j}')
            else:
                phase = -2*(2**j-1)*delta**j
                dlog[j] += (gamma+phase)*(zeta(j)/pi**j)*(6*Symbol('z2'))**(j//2)
        terms[j] = (sum(dlog[k]*terms[j-k] for k in range(1,j+1))/j).expand()
    return {j-m:c for j,c in terms.items() if j-m <= through}
