"""Combine the 28 weighted reductions, propagators and five-loop G-scheme masters."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
import gzip
import json
import re
import sys
import sympy as sp
from solve import HERE,WORK,TEMP,SRC,plan,sha,PRIMES,evaluate

sys.path.insert(0,str(HERE.parents[1]/'soft_stress_nlo'))
import integrate as bubbles

F,e = bubbles.F,bubbles.e
OUTPUT = WORK/'dressed2'
PROP = WORK/'propagator/dressing.json'
SHAPES = WORK/'dressed/skeleton.json'
VALIDATION = WORK/'dressed/validation.json'
LIB = WORK/'families'
SCALE = 48*1024
MASTERS = json.loads(gzip.decompress((LIB/'series.json.gz').read_bytes()))
DEPTH = json.loads((LIB/'depths.json').read_text())


def product(args):
    ns,ds = [],[]
    for a,b in args:
        num,den = bubbles.bubbleargs(a,b)
        ns += num
        ds += den
    return bubbles.gammas(ns,ds)


@lru_cache(None)
def restored(nested,indices):
    a,b,c,h = indices
    # The innermost bubble contributes (Q²)^(-(c+h-2+eps)).
    return product([(a+nested*(c+h-2+e),b),(c,h)])


def powers_diff(a,b):
    d = defaultdict(int,a)
    for k,v in b:
        d[k] -= v
    assert sum(k*v for k,v in d.items())==0
    return tuple(sorted((k,v) for k,v in d.items() if v))


@lru_cache(None)
def dressing(single):
    """Raw quark correction divided by two raw bubbles. G0 factors cancel."""
    exact = json.loads(PROP.read_text())['exact']
    B,H = sp.symbols('B H')
    def read(n):
        return sp.sympify(exact[str(n)],locals={
            'rat':lambda a,b:a/b, 'GschemeConstants':lambda i,j:{(0,0):B,(1,0):2*H}[i,j]})
    terms = sp.Poly(read(2) if single else read(1)**2,B,H).terms()
    result = []
    for (b,h),coefficient in terms:
        assert b+h==2 and 0<=h<=1
        rat,powers = restored(h,(1,1,1,1))
        result.append((F.from_expr(sp.cancel(coefficient))*rat,powers))
    return result


@lru_cache(None)
def gamma_series(powers,n):
    # Log Gamma(1+k eps), with the Euler term already cancelled.
    a = [sp.Integer(1)]
    for j in range(1,n+1):
        a.append(sp.expand(sum(a[j-i]*(-1)**i*sp.zeta(i)*sum(k**i*v for k,v in powers)
                               for i in range(2,j+1))/sp.Integer(j)))
    return a


@lru_cache(None)
def coeff(s):
    s = re.sub(r'Int\[(\d+)\]\[(\d+)\]',r'U_\1_\2',s)
    s = re.sub(r'MZV\[([0-9, ]+)\]',lambda m:'M_'+m[1].replace(' ','').replace(',','_'),s)
    s = re.sub(r'Zeta\[(\d+)\]',r'zeta(\1)',s)
    assert '[' not in s
    return sp.sympify(s,locals={'Pi':sp.pi})


def valuation(r):
    return min(k[0] for k in r.numer)-min(k[0] for k in r.denom)


def expand(r,powers,n):
    """Exact Laurent series of rational times normalized gamma monomial."""
    u,v = [min(k[0] for k in p) for p in (r.numer,r.denom)]
    val = u-v
    g = gamma_series(powers,n-val)
    poly = []
    for j in range(n-val+1):
        a = sum(g[j-i]*r.numer.get((i+u,),0) for i in range(j+1))
        b = sum(poly[j-i]*r.denom.get((i+v,),0) for i in range(1,j+1))
        poly.append(sp.expand((a-b)/sp.Rational(r.denom[(v,)])))
    return {val+i:c for i,c in enumerate(poly)}


def check_dressing():
    """Compare the exact gamma convention with the direct FORCER expansion."""
    series = json.loads(PROP.read_text())['series']
    base,k = restored(0,(1,1,1,1))
    for single in (False,True):
        value = defaultdict(lambda:sp.S.Zero)
        for r,powers in dressing(single):
            for i,v in expand(r/(base*e**2),powers_diff(powers,k),7).items():
                value[i] += v
        for i in range(-2,8):
            if single:
                expected = sp.sympify(re.sub(r'z(\d+)',r'zeta(\1)',series['2'][str(i)]))
            else:
                expected = sum(sp.sympify(series['1'][str(j)])*sp.sympify(series['1'][str(i-j)])
                               for j in range(-1,i+2))
            assert sp.expand(value[i]-expected)==0,(single,i)


def convolve(terms):
    result = defaultdict(lambda:sp.S.Zero)
    depths = {}
    for (m,powers),r in terms.items():
        if not r: continue
        md = DEPTH[str(m)]
        need = -valuation(r)
        assert need<=md['last'],(m,need,md)
        if need<md['leading']:continue
        depths[m] = max(need,depths.get(m,-100))
        for i,x in expand(r,powers,-md['leading']).items():
            for k in range(md['leading'],-i+1):
                result[i+k] += x*coeff(MASTERS[str(m)][k+5])
    return {k:sp.expand(v) for k,v in result.items()},depths


def polynomial(seq):
    # Stored coefficients refer to x=d-4, in increasing order.
    return sum((F.from_expr(sp.Rational(v))*(-2*e)**i for i,v in enumerate(seq)),F.zero)


def read(key,record):
    item = record['item']
    fam,pref = plan(item)
    assert record['key']==key and set(map(tuple,record['labels']))==set(pref)
    p,d,control = record['check']
    assert p==PRIMES[-1] and len(record['primes'])>=3 and p not in record['primes']
    result,other = defaultdict(lambda:F.zero),defaultdict(lambda:F.zero)
    images = []
    for nu,pair,value in zip(record['labels'],record['coefficients_x_d_minus_4'],control,strict=True):
        image = [[v.numerator*pow(v.denominator,-1,p)%p for v in map(Fraction,a)] for a in pair]
        assert evaluate(image,d-4,p)==value
        r = polynomial(pair[0])/polynomial(pair[1])/SCALE
        placements = pref[tuple(nu)]
        assert not fam.is_zero(nu)
        images.append(placements)
        # Alternate bubble and dotted placements give a second assembly.
        for acc,(m,nested,indices) in zip([result,other],[placements[0],placements[-1]]):
            denom,powers = restored(nested,indices)
            for num,other_powers in dressing(2 in item['powers']):
                acc[m,powers_diff(other_powers,powers)] += r*num/denom
    return result,other,images


def fmt(values,start):
    return {k:{'exact':str(values.get(k,0))} for k in range(start,1)}


def evaluate_keys(keys,records):
    sums = defaultdict(lambda:F.zero)
    total = defaultdict(lambda:sp.S.Zero)
    by_shape = {}
    for key in keys:
        record = records[key]
        terms,other,images = read(key,record)
        subtotal,depths = convolve(terms)
        if terms!=other:
            alt,_ = convolve(other)
            assert all(sp.expand(subtotal.get(k,0)-alt.get(k,0))==0 for k in subtotal.keys()|alt.keys()),key
        for idx,r in terms.items():
            sums[idx] += r
        for i,v in subtotal.items():
            total[i] += v
        by_shape[key] = dict(J_G=fmt(subtotal,min(subtotal)),depths=depths)
        record['images'] = images
        print(key,min(subtotal),max(depths.values()),flush=True)
    values,depths = convolve(sums)
    assert all(sp.expand(values.get(k,0)-total.get(k,0))==0 for k in values.keys()|total.keys())
    assert all(not v.free_symbols and not v.has(sp.Float) for v in values.values())
    return dict(J_G=fmt(values,min(total)),min_product_valuation=min(total),depths=depths,by_shape=by_shape)


def main(replay):
    check_dressing()
    output = OUTPUT/'reductions.json.gz'
    if replay:
        records = json.loads(gzip.decompress(output.read_bytes()))
        index = {key:rec['item'] for key,rec in records.items()}
    else:
        index = json.loads((SRC/'index.json').read_text())
        done = json.loads((SRC/'done.json').read_text())
        assert index.keys()==done.keys()
        records = {}
    skel = json.loads(SHAPES.read_text())
    groups = skel['groups']['2']
    weights,ids = {},[]
    assert len(groups)==266 and len(index)==28
    for key,item in index.items():
        if not replay:
            rec = json.loads((TEMP/(key+'.sol')).read_text())
            assert rec['item']==item and rec['stamp']==done[key]
            assert sha(SRC/(key+'.in'))==done[key]['input'] and sha(SRC/(key+'.txt'))==done[key]['output']
            records[key] = rec
        for i in item['groups']:
            row = groups[i]
            assert all(row[n]==item[n] for n in ('j','chords','powers'))
            assert weights.keys().isdisjoint(row['weights'])
            weights.update(row['weights'])
            ids.append(i)
    assert sorted(ids)==list(range(len(groups)))
    checks = json.loads(VALIDATION.read_text())['checks']
    for key in ('10','15','27'):
        source,shift = checks['2'+key]
        assert source['sha256']==records[key]['stamp']['output']
        assert source['groups']==shift['groups']==index[key]['groups']
        assert max(source['relative_error'],shift['relative_error'])<2e-8
    result = evaluate_keys(index,records)
    packed = json.dumps(records,separators=(',',':')).encode()
    if replay:
        assert gzip.decompress(output.read_bytes())==packed
    else:
        output.write_bytes(gzip.compress(packed,mtime=0))
    inputs = [PROP,SHAPES,VALIDATION,output,LIB/'series.json.gz',LIB/'depths.json',LIB/'masters.json',
              LIB/'registry.json',LIB/'sectors.json.gz']
    result.update(status='COMPLETE',checks_pass=True,unknown_scalar_inputs=[],
                  normalization='J_G_BEFORE_F5',gauge='Feynman',weights=weights,
                  registry_sha256=skel['registry_sha256'],
                  inputs={str(p.relative_to(WORK)):sha(p) for p in inputs})
    text = json.dumps(result,indent=1)+'\n'
    if replay:
        assert (OUTPUT/'two.json').read_text()==text
    else:
        (OUTPUT/'two.json').write_text(text)
    print(result['J_G'])


if __name__=='__main__':
    assert __debug__
    assert sys.argv[1:] in ([],['--replay'])
    main(bool(sys.argv[1:]))
