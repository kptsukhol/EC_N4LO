"""Compare complete trace partitions to direct FORM expansions and spin matrices."""
import gzip, hashlib, json, re, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from generate import FORM, PAIRS, PILOT, get, here
from gluon.source import MOMENTA, run

root=here.parents[4]
data=root/'results/lean/n4lo_x40/six'
sys.path.insert(0,str(root/'scripts/lean/nnlo_detector_moments'))
from numeric_source import gammas, slash, dot
fraction='x1,s12,s123,s123,s1234,s12345,s13,s45,s456'

def read(f):
    return json.loads(f.read_bytes())

def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def compare(work,ref,values):
    src=work/'check.frm'
    with src.open('w') as f:
        print('Off Statistics;\nSymbols d,'+','.join('s'+p for p in PAIRS)+';',file=f)
        for i,k in enumerate(ref):
            print(f'L F{i}=('+ref[k]+')-('+values[k]+');',file=f)
        print('.sort',file=f)
        for i in range(len(ref)):
            print(f'#write <diff> "%E;",F{i}',file=f)
        print('.end',file=f)
    subprocess.run([FORM,'-q',src.name],cwd=work,check=True)
    assert (work/'diff').read_text().split()==['0;']*len(ref)

def point_checks(rows):
    # Integer null vectors keep the massless Gram relation and avoid roundoff.
    # Homogeneity of each degree-six numerator permits arbitrary q^2 here.
    p=np.array([[1,1,0,0],[2,-2,0,0],[1,0,1,0],[1,0,0,1],[1,0,-1,0],[3,1,2,-2]])
    assert all(dot(v,v)==0 for v in p)
    gs=gammas(4)
    gamma={'p'+w:slash(p[[int(v)-1 for v in w]].sum(0),gs) for w in MOMENTA}
    metric=1
    for j,c in enumerate('abch'):
        shape=[1]*4
        shape[j]=4
        gamma[c]=np.asarray(gs).reshape(*shape,4,4)
        metric=metric*np.array([1,-1,-1,-1]).reshape(shape)
    def direct(word):
        a=gamma[word[0]]
        for t in word[1:]:a=a@gamma[t]
        return (np.trace(a,axis1=-1,axis2=-2)*metric).sum()
    vals={'s'+i+j:int(2*dot(p[int(i)-1],p[int(j)-1])) for i,j in PAIRS}
    vals['d']=4
    nonzero=0
    for k,(words,poly) in rows.items():
        lhs=sum(n*direct(word) for word,n in words.items())
        rhs=0
        for term in re.findall('[+-]?[^+-]+',poly):
            c,*factors=term.split('*')
            a,_,b=c.partition('/')
            x=int(a)*16
            assert x%int(b or 1)==0
            x//=int(b or 1)
            for f in factors:
                label,_,n=f.partition('^')
                x*=vals[label]**int(n or 1)
            rhs+=x
        assert 16*lhs==rhs,(k,lhs,rhs)
        nonzero+=rhs!=0
    return dict(checked=len(rows),nonzero=nonzero)

def verify(w):
    g,hashes=get()
    report=read(w/'report.json')
    assert hashes==report['map_hashes']
    inv=read(data/'exchange/inventory.json')
    assert hashes==[read(data/'gluon/checks.json')['maps_sha256'],
                    inv['2']['maps_sha256'],inv['3']['maps_sha256']]
    ref={}
    keys=[k for k in g if len(set(k.split(',')))<=6]
    assert len(keys)==65
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(0,len(keys),3):
            ref.update(run(Path(tmp)/str(i),{k:g[k] for k in keys[i:i+3]}))
    ref[PILOT]='+'.join('('+read(data/name/'pilot.json')[PILOT]+')' for name in ('gluon','exchange'))
    assert len(ref)==66
    if report['mode']=='full':
        with tempfile.TemporaryDirectory() as tmp:
            ref.update(run(Path(tmp)/'frac',{fraction:g[fraction]}))
        assert '/' in ref[fraction]
    else:
        assert report['mode']=='pilot'
        g={k:v for k,v in g.items() if k in ref}
    selected,control={},{}
    parts=report['parts']
    assert len(parts)==(4 if report['mode']=='full' else 1)
    count=0
    for i,rec in enumerate(parts):
        f=w/f'part{i}.json.gz'
        assert sha(f)==rec['sha256'] and f.stat().st_size==rec['bytes']
        with gzip.open(f,'rt') as stream: rows=json.load(stream)
        assert list(rows)==list(g)[i::len(parts)] and len(rows)==rec['groups']
        assert sum(poly!='0' for poly in rows.values())==rec['nonzero']
        assert sum(len(g[k]) for k in rows)==rec['words']
        for j,(k,v) in enumerate(rows.items()):
            if k in ref:selected[k]=v
            if not g[k]:assert v=='0'
            if '/' in v:count+=1
            if j%61==0 and g[k]:control[k]=g[k],v
        del rows
    assert selected.keys()==ref.keys()
    with tempfile.TemporaryDirectory() as tmp:
        compare(Path(tmp),ref,selected)
    print(json.dumps(dict(groups=len(g),words=sum(map(len,g.values())),
                     nonzero=sum(r['nonzero'] for r in parts),fractional_groups=count,
                     FORM_direct=len(ref),spin=point_checks(control),
                     map_hashes=hashes,parts=[{'file':f'part{i}.json.gz','sha256':r['sha256'],
                     'bytes':r['bytes']}for i,r in enumerate(parts)]),indent=2))

if __name__=='__main__':
    assert __debug__
    verify(Path(sys.argv[1]))
