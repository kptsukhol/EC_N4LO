"""Combine direct 4-loop master images with the tensor-bubble reduction."""
from collections import defaultdict
from pathlib import Path
import json
import struct
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'lower3'))
from collect import factor, sha
from solve import evaluate, join
from series import clean, shift, subtract
sys.path.insert(0,str(HERE.parent/'reduce'))
from run import inspect


def direct(root,key,raw,p,d,n):
    data=json.loads((root/'index.json').read_bytes())[key]
    delta=data['powers'].index(1)
    pref={tuple(v):choices for v,choices in json.loads((root/(key+'.cuts')).read_text())['preferred']}
    fmt=struct.Struct(f'<i20b{n}i')
    assert len(raw)%fmt.size==0
    seen=set()
    for row in fmt.iter_unpack(raw):
        sector=row[0]
        if sector>=0:continue
        nu=row[1:15]
        assert not any(row[15:21]) and -sector==((1<<delta)|sum(1<<i for i,x in enumerate(nu) if x>0))
        assert nu not in seen
        seen.add(nu)
        m,nested,ab=pref[nu][0]
        assert not nested and len(ab)==2
        # (ep-1) B(1,1)/B(a,b) = c1 G0/B(a,b). Cancel a spectator B(1,1)
        # between numerator and denominator in the shared two-bubble formula.
        mult,k=factor(((0,0),),0,(*ab,1,1),p,d,n)
        assert k==()
        w=row[21:]
        assert all(0<=x<p for x in w)
        yield m,k,[sum(mult[i-j]*w[j] for j in range(i+1))%p for i in range(n)]


def combine(root,lower,files):
    rec=json.loads(lower.read_text())
    p,d,n=(rec[k] for k in ('p','d','N'))
    assert sha(root/'registry.json')==rec['registry']
    manifest=lower.with_name('inputs.json')
    assert sha(manifest)==rec['input_sha256']
    evidence=json.loads(manifest.read_text())
    sources={}
    total=defaultdict(lambda:[0]*n)
    for m,k,w in rec['normalized']:
        label=m,tuple(map(tuple,k))
        assert label not in total and len(w)==n
        total[label]=w.copy()
    for path in files:
        stats=inspect(path,p,d,n)
        assert evidence['parents'][stats['path']]==stats
        key=Path(stats['path']).name
        assert key not in sources
        for name in stats['lower']:
            # Reused first-field charts may be symlinks into separate caches.
            recorded=evidence['results'][Path(name).stem]['sources']
            assert sum(Path(f).resolve()==(path/name).resolve() for f in recorded)==1
        master=path/'master'
        sources[key]=dict(master=sha(master),placements=sha(root/(key+'.cuts')))
        rows=list(direct(root,key,master.read_bytes(),p,d,n))
        assert len(rows)==stats['master']
        for m,k,w in rows:
            v=total[m,k]
            for i,c in enumerate(w):v[i]=(v[i]+c)%p
    assert len(files)==len(evidence['parents'])
    return dict(p=p,d=d,N=n,sources=sources,lower=sha(lower),
                normalized=[[m,k,v] for (m,k),v in sorted(total.items()) if any(v)])


def pade(coeff,p,center,reserve=8):
    # Find the smallest total degree without assuming equal numerator and
    # denominator degrees. Check the reserved orders by convolution.
    n=len(coeff)-reserve
    assert n>0 and reserve>=2
    a,b=[0]*n+[1],clean(coeff[:n])
    x,y=[],[1]
    choices=[]
    while b:
        degree=len(b)+len(y)-2
        if y[0] and degree<n:
            choices.append((degree,b,y))
        while len(a)>=len(b):
            k=len(a)-len(b)
            c=a[-1]*pow(b[-1],-1,p)%p
            a=subtract(a,b,k,c,p)
            x=subtract(x,y,k,c,p)
        a,b,x,y=b,a,y,x
    if not choices:raise ValueError('insufficient series depth')
    _,num,den=min(choices,key=lambda x:x[0])
    for i,c in enumerate(coeff):
        if sum(v*coeff[i-j] for j,v in enumerate(den[:i+1]))%p!=(num[i] if i<len(num) else 0):
            raise ValueError('insufficient series depth')
    inv=pow(den[-1],-1,p)
    return [[v*inv%p for v in shift(poly,-center,p)] for poly in (num,den)]


def fit(image):
    data=[]
    n=image['N']
    for m,k,w in image['normalized']:
        assert len(w)==n
        try:
            pair=pade(w,image['p'],image['d']-4)
        except (AssertionError,ValueError):
            pair=None
        data.append([m,k,pair])
    return data

if __name__=='__main__':
    root,lower,out,*dirs=sys.argv[1:]
    image=combine(Path(root),Path(lower),list(map(Path,dirs)))
    if image['N']>8:
        image['pade']=fit(image)
        print('master, degrees',[(m,[len(c)-1 for c in pair] if pair else None) for m,k,pair in image['pade']])
    Path(out).write_text(json.dumps(image,separators=(',',':'))+'\n')
    print(len(image['normalized']),'master/gamma pairs')
