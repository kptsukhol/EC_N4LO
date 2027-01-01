"""Emit a six-cut Kira family for the nine supports without pair denominators."""
from pathlib import Path
import gzip
from hashlib import sha256
import json
import sys
from itertools import combinations
from flint import fmpz_poly, fmpz_mat

source = Path(__file__).resolve().parents[5]/'results/lean/n4lo_x40/six/top.json'
labels = 's123 s124 s356 s456 x1 s23 s24 s35 s45 s12 s15 s25 s26 s34'.split()


def argument(p):
    if '6' in p:
        return 'q'+''.join('-k'+i for i in '12345' if i not in p)
    return '+'.join('k'+i for i in p)


def sectors(n,cuts):
    return ''.join(f'{i} {i.bit_count()}\n' for i in sorted(
        range((1<<cuts)-1,1<<n,1<<cuts), key=int.bit_count))


def prepare(path, work):
    data = gzip.decompress(path.read_bytes())
    meta = json.loads(source.read_text())
    assert sha256(data).hexdigest()==meta['transfer_sha256']
    tr = json.loads(data)
    assert tr['basis']==meta['basis'] and set(tr['basis'])==set(labels+['s123456'])
    # On the six mass shells, the pair variables plus the total mass span the
    # 15-dimensional invariant space. Use (q-k1)^2-1 for -x1.
    A = fmpz_mat([[int(i in s and j in s) for i,j in combinations('123456',2)]
                  for s in labels[:4]+['s23456']+labels[5:]+['s123456']])
    assert abs(A.det())==1
    den = fmpz_poly(tr['denominator'])
    rows = {}
    for j,(v,n) in enumerate(tr['terms']):
        p = dict(zip(tr['basis'],v,strict=True))
        if any(p[x]>0 for x in labels[5:]):
            continue
        assert p['s123456']==0
        idx = [1]*6+[p[k] for k in labels]
        weight,rem = divmod(fmpz_poly(n),den)
        assert not rem
        if p['x1']%2:
            weight = -weight
        k = 'six['+','.join(map(str,idx))+']'
        assert k not in rows
        rows[k] = dict(row=j,weight=list(map(int,weight.coeffs())))
    assert len(rows)==45
    work.mkdir()
    (work/'weights.json').write_text(json.dumps(rows,indent=1)+'\n')
    (work/'target').write_text('\n'.join(rows)+'\n')
    cfg = work/'config'
    cfg.mkdir()
    props = ['('+argument(i)+')^2' for i in '123456']
    props.extend('(q-k1)^2-1' if s=='x1' else '('+argument(s[1:])+')^2' for s in labels)
    (cfg/'integralfamilies.yaml').write_text("""integralfamilies:
  - name: "six"
    loop_momenta: [k1, k2, k3, k4, k5]
    top_level_sectors: [2047]
    propagators:
"""+''.join(f'      - ["{p}", 0]\n' for p in props)+
        '    cut_propagators: [1, 2, 3, 4, 5, 6]\n')
    (cfg/'kinematics.yaml').write_text("""kinematics:
  incoming_momenta: [q,sixAuxLeg]
  outgoing_momenta: []
  momentum_conservation: [sixAuxLeg,-q]
  kinematic_invariants:
  scalarproduct_rules:
    - [[q,q], 1]
""")
    cache = work/'sectormappings/six'
    cache.mkdir(parents=True)
    (cache/'nonTrivialSector').write_text(sectors(20,6))
    (cache/'trivialsector').write_text(','.join(str(i) for i in range(1<<20) if i&63 != 63))


if __name__=='__main__':
    assert __debug__
    prepare(Path(sys.argv[1]),Path(sys.argv[2]))
