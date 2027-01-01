"""Write a Kira target and coefficient list for one complete family."""
import gzip,json,sys
from pathlib import Path
from itertools import combinations
from source import basis,X
from families import Families,fmpq_mpoly
from cut_kira import KIN
from flint import fmpq


def momentum(a):
    v=[a[3]]+[b-a[3] for b in a[:3]]+a[4:]
    return ''.join(('+' if c>0 else '-')+k for c,k in zip(v,['q','k1','k2','k3','k4','k5'])
                   for _ in range(abs(c))).lstrip('+')


def scaleless(den,nu):
    for i in (4,5):
        active=[v for v,k in zip(den,nu) if v[i] and k>0]
        if not any(sum(a!=b for a,b in zip(v,w))>1 for v,w in combinations(active,2)):
            return True
    return False


def write(a,out):
    den=a['den']
    assert len(den)+len(a['extra'])==16
    props=[list(v) for v in basis[:4]]+den+a['extra']
    top=(1<<(4+len(den)))-1
    cfg=out/'config'
    cfg.mkdir(parents=True)
    (cfg/'kinematics.yaml').write_text(KIN)
    (cfg/'integralfamilies.yaml').write_text(f"""integralfamilies:
  - name: ps
    loop_momenta: [k1,k2,k3,k4,k5]
    top_level_sectors: [{top}]
    cut_propagators: [1,2,3,4]
    propagators:
"""+''.join('      - [q-k1,qs]\n' if v==list(X) else f'      - [{momentum(v)},0]\n' for v in props))
    ic=Families().ictx
    num=fmpq_mpoly(a['num'],ic)
    assert len(num)==a['terms']
    terms={}
    powers=a['pow']+[0]*len(a['extra'])
    idx=den.index(list(X)) if list(X) in den else None
    for ex,c in num.terms():
        assert ex[16]==0
        nu=tuple(m-int(n) for m,n in zip(powers,ex[:16],strict=True))
        # (q-p1)^2 - 1 = -x1 modulo the cut p1^2.
        if idx is not None and nu[idx]%2:c=-c
        terms.setdefault(nu,{})[int(ex[17])]=str(c)
    restored={}
    targets=[]
    coefficients={}
    zero=0
    for nu,coeff in sorted(terms.items()):
        for k,c in coeff.items():
            ex=tuple(m-n for m,n in zip(powers,nu))+(0,k)
            restored[ex]=fmpq(c)*(-1 if idx is not None and nu[idx]%2 else 1)
        if scaleless(den,nu):
            zero+=1
            continue
        target='ps['+','.join(map(str,[1]*4+list(nu)))+']'
        targets.append(target)
        coefficients[target]=coeff
    assert ic.from_dict(restored)==num
    assert len(targets)==len(coefficients)==len(terms)-zero
    (out/'targets').write_text(''.join(k+'\n' for k in targets))
    (out/'weights.json').write_text(json.dumps(coefficients,separators=(',',':'))+'\n')
    print('targets',len(targets),'scaleless',zero)


if __name__=='__main__':
    assert __debug__
    with gzip.open(sys.argv[1],'rt') as f:
        row=next(json.loads(line) for j,line in enumerate(f) if j==int(sys.argv[2]))
    write(row,Path(sys.argv[3]))
