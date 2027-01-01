"""Parity-odd connected VA one-loop x tree adjoint two-gluon and ghost VRR."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from hashlib import sha256
from time import monotonic
import argparse,json,lzma,os,sys,traceback,tempfile
repo=Path(os.environ.get('EC_N4LO',Path.home()/'EC_N4LO'))
src=repo/'scripts/lean/n4lo_x31'
sys.path[:0]=[str(src/'vrr_gluon'),str(src),str(src.parent/'n4lo_x40/dis')]
import spin as s
import adjoint
from sectors import Sectors,X,orient
from flint import fmpq_mpoly,fmpq
import charge_guard as guard
COLORS=('FFF','FFA','FAA')

def setup(out):
    out.mkdir(parents=True,exist_ok=True)
    (out/'form.set').write_text('ScratchSize 80M\nLargeSize 150M\nSmallSize 16M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 12M\n')

def positions(ident,word):
    left,right,t=ident.split('.')
    lseq=left.split(':')[-1]
    rseq=right[1:] if right[0] in 'HV' else right
    i=1+2*lseq.index('J')
    j=len(word)-1-2*rseq.index('J')
    assert i<j and word[i]==word[j]==s.basis[int(t)-1]
    return i,j

def physical(out):
    setup(out)
    items=list(adjoint.blocks())
    assert len(items)==1082
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        setup(Path(tmp))
        cols=adjoint.colors(Path(tmp),items)
    ref=repo/'results/lean/n4lo_x31/vrr_gluon/adjoint_routing.json.xz'
    reference={r['id']:r for r in json.loads(lzma.decompress(ref.read_bytes())) if r['id'][-1] in '12'}
    raw=[]
    for left,right,t,f,w in items:
        weights={k:v*w for k,v in cols[t,f].items()}
        if not weights:continue
        for tag in (1,2):
            row=s.make(left,right,tag,(),weights)
            ident,word,_,_,vertices,_=row
            positions(ident,word)
            order,sgn,shift=s.route(row)[-1]
            r=reference.pop(ident)
            assert r['order']==[j+1 for j in order] and r['loop']==[*shift[:4],sgn]
            assert r['weight']=={c:str(x) for c,x in weights.items()}
            raw.append(row)
    assert not reference and len(raw)==2024
    assert Counter(k for row in raw for k in row[-1])==dict(FFF=576,FFA=1108,FAA=1440)
    return raw

def expand(raw):
    ident,word,closed,den,verts,coeff=raw
    i,j=positions(ident,word)
    charge=1 if ident[-1]=='1' else -1
    tag=word[i]
    # Index e already appears in adjoint gluon vertices. Reserve w for the VA trace.
    assert 'w' not in word and all('w' not in v for v in verts)
    for left,side in [(True,1),(False,-1)]:
        for reverse,sgn in [(False,1),(True,-1)]:
            g=(s.q,'w',tag)
            if reverse:g=g[::-1]
            V=('w',)
            new=word[:i]+(g if left else V)+word[i+1:j]+(V if left else g)+word[j+1:]
            weight={c:F(a)*charge*side*sgn/8 for c,a in coeff.items()}
            code=('L' if left else 'R')+('m' if reverse else 'p')
            yield s.route((code+'.'+ident,new,closed,den,verts,weight))

def packet(task):
    out,itype,chunk,raw=task
    try:
        folder=out/f'{itype}{chunk:03d}'
        setup(folder)
        payload=folder/'packet.json.xz'
        rows=[r for row in raw for r in expand(row)]
        key=sha256(repr(rows).encode()).hexdigest()
        if payload.exists():
            assert json.loads(lzma.decompress(payload.read_bytes()))['key']==key
            return True
        for p in ('spin0.txt','sum0.txt'):
            if (folder/p).exists(): (folder/p).unlink()
        t=monotonic()
        data,routing=s.contract(rows,folder)
        seconds=monotonic()-t
        report=dict(key=key,seconds=seconds,n=len(raw),sums=data,routing=routing)
        temp=payload.with_suffix('.tmp')
        temp.write_bytes(lzma.compress(json.dumps(report,separators=(',',':')).encode(),preset=2))
        temp.replace(payload)
        print(itype,chunk,len(raw),len(rows),'seconds',round(seconds,3),'raw MiB',round(sum(p.stat().st_size for p in folder.glob('*.txt'))/2**20,2),flush=True)
        return True
    except Exception:
        traceback.print_exc()
        return False

def batches(out,raw,pilot):
    # Balanced stratification including ghost cuts and quartic terms.
    if pilot:
        by=defaultdict(list)
        for j,row in enumerate(raw[::2]):
            label=row[0]
            by[label[0]+label[2]].append(j)
        print('inventory',dict((k,len(v)) for k,v in by.items()),flush=True)
        selected=[]
        for k,js in by.items():
            n=max(1,round(len(js)/60))
            selected.extend(js[(2*i+1)*len(js)//(2*n)] for i in range(n))
        return [(out,'pilot',i,[row for j in selected[i::2] for row in raw[2*j:2*j+2]]) for i in range(2)]
    return [(out,'batch',i,[row for j in range(i,len(raw)//2,40) for row in raw[2*j:2*j+2]]) for i in range(40)]

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--pilot',action='store_true')
    p.add_argument('--workers',type=int,choices=range(1,8),default=2)
    args=p.parse_args()
    assert __debug__ and guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    guard.WORKER=720<<20
    if guard.headroom()<guard.START:raise MemoryError('under 20 GiB')
    out=args.out.resolve()
    raw=physical(out)
    tasks=batches(out,raw,args.pilot)
    raise SystemExit(0 if guard.run(packet,tasks,args.workers) else 1)
