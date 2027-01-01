"""Charge VA gluon and ghost VRR source in the connected FAf channel."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import os,sys,json,lzma,traceback,tempfile
from hashlib import sha256
repo=Path(os.environ.get("EC_N4LO",Path.home()/"EC_N4LO"))
src=repo/'scripts/lean/n4lo_x31'
sys.path[:0]=[str(src/'vrr_gluon'),str(src),str(src.parent/'n4lo_x40/dis')]
import spin as s
from flavor import flavor
from sectors import Sectors,X,orient
from flint import fmpq_mpoly,fmpq
import memory_guard as guard

def positions(ident,word):
    left,right,t=ident.split('.')
    lseq=left[1:]
    rseq=right[1:] if right[0] in 'HV' else right
    i=1+2*lseq.index('J')
    j=len(word)-1-2*rseq.index('J')
    assert i<j and word[i]==word[j]==s.basis[int(t)-1]
    return i,j

def physical():
    source=[r for r in flavor() if 'FAf' in r[-1] and r[0][-1] in '12']
    assert len(source)==72
    assert Counter(r[0][0] for r in source)==dict(B=32,T=32,H=8)
    return source

def expand(raw):
    ident,word,closed,den,verts,coeff=raw
    i,j=positions(ident,word)
    charge=1 if ident[-1]=='1' else -1
    tag=word[i]
    # [q,mu,t] = (q mu t - t mu q)/2. Dirac conjugation on the right
    # reverses the three-form. c includes 2 Re and gluon Bose or ghost factors.
    for left,side in [(True,1),(False,-1)]:
        for reverse,sgn in [(False,1),(True,-1)]:
            g=(s.q,'e',tag)
            if reverse:g=g[::-1]
            V=('e',)
            new=word[:i]+(g if left else V)+word[i+1:j]+(V if left else g)+word[j+1:]
            weight=F(coeff['FAf'])*charge*side*sgn/8
            code=('L' if left else 'R')+('m' if reverse else 'p')
            yield (code+'.'+ident,new,closed,den,verts,dict(FAf=weight))

def calculated(raw):
    return [s.route(row) for row0 in raw for row in expand(row0)]

def setup(out):
    out.mkdir(parents=True,exist_ok=True)
    if any(out.glob('*.txt')):raise ValueError('Please use a fresh output directory')
    (out/'form.set').write_text('ScratchSize 80M\nLargeSize 150M\nSmallSize 16M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 12M\n')

def born(out):
    # The two-particle trace in each current orientation has 1/(q.p)=2/s12.
    lines=['Off Statistics;','S d,s12;','Dimension d;','I e;','V q,p1,p2;']
    for side in 'LR':
        terms=[]
        for t,w in [('p1',1),('p2',-1)]:
            for a,b,k in [('q',t,1),(t,'q',-1)]:
                l,r=a+',e,'+b,'e'
                if side=='R':l,r,k=r,l,-k
                terms.append(f'{w*k:+d}*g_(1,p1,{l},p2,{r})')
        lines+=['L '+side+'='+' '.join(terms)+';']
    lines+=['tracen,1;','id q=p1+p2;','id p1.p1=0;','id p2.p2=0;','id p1.p2=s12/2;','.sort',
            '#write <born.txt> "@%E", L','#write <born.txt> "@%E", R','.end']
    (out/'born.frm').write_text('\n'.join(lines)+'\n')
    s.subprocess.run([s.form,'-q','born.frm'],cwd=out,check=True)
    vals=s.read(out/'born.txt')
    assert len(vals)==2 and all(fmpq_mpoly(v,Sectors(4).ctx)==fmpq_mpoly('(4*d-8)*s12^2',Sectors(4).ctx) for v in vals),vals

def produce(out):
    setup(out)
    born(out)
    raw=physical()
    rows=calculated(raw)
    assert len(rows)==288
    refpath=repo/'results/lean/n4lo_x31/vrr_gluon/flavor_routing.json.xz'
    reference={r['id']:r for r in json.loads(lzma.decompress(refpath.read_bytes()))}
    for orig in raw:
        ident=orig[0]
        r=reference[ident]
        assert r['weight']=={'FAf':str(orig[-1]['FAf'])}
        order,sign,shift=s.route(orig)[-1]
        assert r['order']==[i+1 for i in order] and r['loop']==[*shift[:4],sign]
    data,routing=s.contract(rows,out)
    for folder,value in [('groups',data['FAf']),('routing',routing)]:
        (out/(folder+'.json.xz')).write_bytes(lzma.compress(json.dumps(value,separators=(',',':')).encode()))
    sectors=Sectors(4)
    for group in data['FAf']:
        assert group['tag']==1
        ds=[orient(tuple(v)) for v in group['den']]
        sectors.put(ds+[X],fmpq_mpoly(group['num'],sectors.ctx))
    table=list(sectors.collect())
    assert all(len(g['den'])+len(g['extra'])==10 for g in table)
    path=out/'OGFAf.json'
    path.write_text(json.dumps(table,separators=(',',':'))+'\n')
    print('groups',len(data['FAf']),'sectors',len(table),'terms',sum(len(g['terms']) for g in table),'sha256',sha256(path.read_bytes()).hexdigest(),flush=True)

def guarded(task):
    try:
        produce(task[0])
        return True
    except Exception:
        traceback.print_exc()
        return False

if __name__=='__main__':
    assert __debug__ and guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    guard.WORKER=1600<<20
    raise SystemExit(0 if guard.run(guarded,[(Path(sys.argv[1]).resolve(),)],1) else 1)
