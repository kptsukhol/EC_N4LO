"""Reduce the signed six-particle pilot, preserving every lower-sector term."""
from collections import Counter
from pathlib import Path
from time import monotonic
import gzip
import hashlib
import json
import sys

from flint import fmpq_mpoly_ctx, fmpq_mpoly
import gram

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]/'n4lo_x31'))
from tangent.algebra import Solver, Poly, basis, e, expo, gen, module

src = here.parents[3]/'results/lean/n4lo_x40/six'
legs = '123456'


def project():
    inputs = {}
    for name in ('gluon', 'exchange'):
        raw = (src/name/'pilot.json').read_bytes()
        inputs[name] = hashlib.sha256(raw).hexdigest()
        (entry,) = json.loads(raw).items()
        if name == 'gluon':
            keys = tuple(entry[0].split(','))
            pairs, labels, A = basis(keys, legs)
            assert len(keys) == len(set(keys)) == 9 and abs(A.det()) == 1
            ctx = fmpq_mpoly_ctx.get(['s'+i for i in pairs]+['d'])
            v = ctx.gens()
            original = ctx.constant(0)
        assert entry[0] == ','.join(keys)
        original += fmpq_mpoly(entry[1], ctx)
    # Q² stays homogeneous until the inverse substitution has passed.
    def change(mat):
        return tuple(sum(int(a)*x for a,x in zip(line,v) if a) for line in mat.tolist()) + (v[-1],)
    terms = original.compose(*change(A.inv()))
    assert terms.compose(*change(A)) == original
    terms = terms.subs({len(keys):1})
    row = {}
    for powers, c in terms.terms():
        assert c.denominator == 1 and sum(powers[:-1]) <= 6
        k = sum(int(b) * e(i) for i,b in enumerate(powers[:-1]))
        row.setdefault(k, Poly([]))[powers[-1]] = c.numerator
    return dict(inputs=inputs, basis=labels, signed_terms=len(original)), keys, row


def partition(s, row):
    return Counter('lower' if s.weight(k) is None else 'top' for k in row)


def main(dest):
    assert __debug__
    start = monotonic()
    report, keys, row = project()
    s = Solver(keys, legs)
    report['before'] = partition(s,row)
    top = {k:p for k,p in row.items() if s.weight(k) is not None}
    rank = max(s.weight(k)[1] for k in top)
    report['rank'] = rank
    print(report,monotonic()-start,flush=True)
    mod = list(module(s))
    gram.check(*basis(keys,legs),len(keys),mod)
    report['gram_checked_fields'] = len(mod)
    print('logarithmic vector fields',len(mod),monotonic()-start,flush=True)
    count = 0
    for rel in gen(s, mod, (0,)*s.m, max(2,rank)):
        s.pivot(rel,False)
        count += 1
    print('identities',count,'pivots',len(s.bas),monotonic()-start,flush=True)
    out,div = s.pivot(top,True)
    for k,v in row.items():
        if k not in top:
            out[k] = out.get(k,0) + div*v
            if not out[k]:
                del out[k]
    report.update(after=partition(s,out),relations=count, pivots=len(s.bas))
    print(report,monotonic()-start,flush=True)
    def encode(p):
        return list(map(int,p.coeffs()))
    packed = {'basis':report['basis'],'denominator':encode(div),'terms':[]}
    for k,p in sorted(out.items()):
        powers = [int((i<s.m)-expo(k,i)) for i in range(s.size)]
        assert powers[s.m]==0 and all(i<=0 for i in powers[s.m:])
        packed['terms'].append([powers,encode(p)])
    report['supports'] = len({tuple(i for i,t in enumerate(p) if t>0) for p,_ in packed['terms']})
    assert report['after']['top'] == 0 and len(packed['terms']) == 13810
    payload = json.dumps(packed,separators=(',',':')).encode()
    report['transfer_sha256'] = hashlib.sha256(payload).hexdigest()
    dest.mkdir()
    (dest/'transfer.json.gz').write_bytes(gzip.compress(payload,mtime=0))
    (dest/'summary.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main(Path(sys.argv[1]))
