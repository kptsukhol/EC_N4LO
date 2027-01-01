"""Sum exact direct-moment reductions before expanding in epsilon."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import sys

from flint import fmpq, fmpq_poly
import sympy as s

import catalog
from catalog.collect import add, collect
import tagged
from assemble import ROOT


def read(path):
    return json.loads(path.read_text())


def pair(a,b):
    return [list(map(str,(p/b.leading_coefficient()).coeffs())) for p in (a,b)]


def unpack(weights):
    return {label:tuple(fmpq_poly(list(map(fmpq,poly))) for poly in coeff)
            for label,coeff in weights.items()}


def val(p):
    return next(i for i,t in enumerate(p.coeffs()) if t)


def rational_series(a,b,hi):
    j,k=val(a),val(b)
    a,b=a.right_shift(j),b.right_shift(k)
    out={}
    for i in range(hi-j+k+1):
        c=(a[i]-sum(b[l]*out[i-l] for l in range(1,min(i+1,len(b)))))/b[0]
        out[i]=c
    return {i+j-k:s.Rational(int(c.p),int(c.q)) for i,c in out.items() if c}


def evaluate(weights,cut,tagged_values=None):
    loops=5-catalog.CUTS[cut][0]
    # The 2/x factor is included in the source convention. The residual
    # Born denominator is d-2.
    d=fmpq_poly([4,-2])
    depths,missing={},{}
    summed=defaultdict(int)
    for label,(p,q) in sorted(weights.items()):
        a,b=p(d),q(d)*(d-2)
        hi=1+loops+val(b)-val(a)
        depths[label]=hi
        try:
            if label.startswith('tag['):
                master=(tagged_values or tagged.values)(int(label[4:-1]),hi)
            elif label.startswith('dx['):
                master=tagged.dx(int(label[3:-1]),hi)
            elif label.startswith(('VRRR[','RRRR[')):
                master=catalog.values(label,hi)
            else:
                missing[label]='basis'
                continue
        except ValueError as err:
            missing[label]=str(err)
            continue
        if not master: continue
        series=rational_series(a,b,1+loops-min(master))
        for i,c in series.items():
            for j,m in master.items():
                if i+j<=1+loops: summed[i+j]+=c*m
    pref=catalog.prefactor(cut,1-min(summed,default=0))
    result=defaultdict(int)
    for i,v in summed.items():
        for j,c in pref.items():
            if i+j<=1: result[i+j]+=v.expand()*c
    return dict(needed=depths,unresolved=missing,
                evaluated_part={j:str(s.expand(result[j])) for j in sorted(result)})


def projects(work):
    tasks=[]
    for ids in read(work/'vrun/plan.json'):
        path=work/'vrun'/str(ids[0])
        retry=work/'repair/vrun'/path.name
        if retry.exists():
            failed=read(path/'status.json')
            assert not failed['exported'] and failed['ids']==ids
            path=retry
        tasks.append((path,ids))
    # The first run completed six pilot groups before submitting the others.
    if (work/'excluded.json').exists():
        tasks.extend([(work/'checkmix/479',[479,668]),(work/'validation/820',[820])])
        tasks.extend((work/f'vrr_{i}',[i]) for i in (18,81,651))
    return tasks


def vrr(work,complete=False):
    if sha256((work/'vrr.json').read_bytes()).hexdigest()!='f27a9bcbed4a9bf3a556925be6e2ddd70816303973e60e38d0dc3cbff978a3ae':
        raise ValueError('unexpected VRR source groups')
    data=read(work/'vrr.json')
    tasks=projects(work)
    analytic=read(ROOT/'vrr/covered.json')
    assert sorted(analytic+[i for path,ids in tasks for i in ids])==list(range(len(data)))
    acc={}
    covered=[]
    waiting=[]
    for path,ids in tasks:
        if path.parent.name=='vrun':
            status=path/'status.json'
            try:
                ready=read(status)['exported']
            except (FileNotFoundError,json.JSONDecodeError):
                ready=False
            if not ready:
                waiting+=ids
                continue
        table=path/'results/ps/kira_targets.m'
        if not table.is_file() or 'unreduced integrals: 0.' not in (path/'run.log').read_text():
            waiting+=ids
            continue
        g=read(path/'group.json')
        if g['n']!=4 or [g['source']]+g.get('also',[])!=[data[i] for i in ids]:
            raise ValueError(f'group mismatch at {path}')
        for key,(a,b) in collect(path,raw=True).items():
            add(acc,key,a,b)
            if key in acc:
                a,b=acc[key]
                acc[key]=a/b.leading_coefficient(),b/b.leading_coefficient()
        covered+=ids
    if complete and waiting:
        raise ValueError(f'{len(waiting)} groups without a complete export')
    return acc, dict(analytic_separate=analytic,exported=sorted(covered),waiting=sorted(waiting))


if __name__=='__main__':
    work=Path(sys.argv[1])
    weights,groups=vrr(work)
    native=[k for k in weights if k.startswith(('native','dx['))]
    (work/'native.json').write_text(json.dumps(native)+'\n')
    print({k:len(v) for k,v in groups.items()},len(weights),'masters,',len(native),'native/dx',flush=True)
    if len(sys.argv)>2:
        from catalog.native import substitute
        weights=substitute(weights,Path(sys.argv[2]))
    if len(sys.argv)>3:
        from catalog import dots
        weights=dots.substitute(weights,Path(sys.argv[3]))
    report=evaluate(weights,'VRR')
    print('unresolved',len(report['unresolved']))
    print({k:v for k,v in report['unresolved'].items() if not k.startswith('native')})
    (work/'weighted.json').write_text(json.dumps({**groups,**report,
        'weights':{k:pair(*v) for k,v in sorted(weights.items())}},indent=2)+'\n')
    if len(sys.argv)>3 and (groups['waiting'] or report['unresolved']):
        sys.exit('Incomplete four-parton reduction')
