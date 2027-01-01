"""Seven-mass roots with one repeated three-particle mass."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

here=Path(__file__).resolve().parent
six=here.parents[1]
sys.path.insert(0,str(six))
from m7.source import result
from near.nested import ctx,fmpq_mpoly,driver,pinch,v,masses,KERNEL


def partition(k):
    factors=Counter(w[1:] for w in k.split(',')[1:])
    common,=[s for s,c in factors.items() if c==2]
    assert len(common)==3
    inner=sorted(s for s in factors if set(s)<set(common))
    crossed=sorted(s for s in factors if not set(s)<=set(common))
    assert len(inner)==2 and len(crossed)==4
    assert all(set(s).isdisjoint(common) or set(s)>set(common) for s in crossed)
    children=sorted([common,*sorted(set('123456')-set(common))])
    return children,inner,crossed


def extract(root,work):
    meta=json.loads((result/'trace/summary.json').read_text())
    allkeys={}
    selected={}
    for part in meta['parts']:
        path=root/part['file']
        assert sha256(path.read_bytes()).hexdigest()==part['sha256']
        with gzip.open(path,'rt') as f:
            data=json.load(f)
        for key,num in data.items():
            den=Counter(key.split(',')[1:])
            if len(den)!=7:
                continue
            assert key not in allkeys
            allkeys[key]=num!='0'
            cluster,=[k for k,n in den.items() if n==2]
            if len(cluster)==4:
                selected[key]=num
        del data
    assert len(allkeys)==928 and sum(allkeys.values())==736
    indices={k:i for i,k in enumerate(sorted(allkeys)) if k in selected}
    sources={k:selected[k] for k in indices}
    print(Counter((next(s for s in partition(k)[0] if len(s)==3),allkeys[k]) for k in indices),flush=True)
    (work/'source.json').write_text(json.dumps(sources)+'\n')
    (work/'indices.json').write_text(json.dumps(indices,indent=2)+'\n')


def prepare(work):
    sources=json.loads((work/'source.json').read_text())
    indices=json.loads((work/'indices.json').read_text())
    tasks={}
    for k,num in sources.items():
        if num=='0':
            continue
        children,(a,b),cross=partition(k)
        f=fmpq_mpoly(num,ctx)
        p,r=pinch(f,a,b)
        q,r=pinch(r,b,a)
        assert p*sum(v[j] for j in masses(a))+q*sum(v[j] for j in masses(b))+r==f
        if r:
            print('residual',indices[k],k,len(r),flush=True)
        tasks[k]=[indices[k],a,b,str(p),str(q),str(r)]
    (work/'input.json').write_text(json.dumps(tasks))
    text=driver()
    rules=text.split('Factor[ToExpression[num]]/.{')[1].split('}')[0]
    prefix=text.split('integrate[')[0]+'rules={'+rules+'};\n'
    helper=(six/'near/central.wls').read_text()
    helper=helper[helper.index('tagmerge['):helper.index('Export[')]
    for src,tgt in [('one[key_]','one[key_,pole_,num_]'),
                    ('raw[key]','num'),('Keys[Select[masks,#==2&]]','Join[Keys[Select[masks,#==2&]],{pole}]'),
                    ('m[node[[1]]]^2','m[node[[1]]]^If[node[[1]]==pole,1,2]'),('ToString[out,InputForm]','out')]:
        assert helper.count(src)==1
        helper=helper.replace(src,tgt)
    (work/'prefix.wls').write_text(prefix+'arity=4;'+helper)


if __name__=='__main__':
    assert __debug__
    root,work=map(Path,sys.argv[1:])
    extract(root,work)
    prepare(work)
