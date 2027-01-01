"""Integer-point Clifford matrices on the original words, independent of Wick ordering."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json,lzma,re,sys
import numpy as np
from project import sources,here,indices

sys.path.insert(0,str(here.parents[1]/'nnlo_detector_moments'))
from numeric_source import gammas,dot,slash

def point(d,expected=-2):
    # Homogeneous traces of degree 12. Keep q² unscaled to work with integers.
    p=np.eye(d,dtype=int)[[1,2,3,4,5]] if d==6 else np.eye(d,dtype=int)[[1,2,3,1,2]]
    if d==4:p[3:]*=-1
    p[:,0]=1
    ext=np.vstack([p,[1,-1,0,1]+[0]*(d-4)])
    assert all(dot(v,v)==0 for v in p) and dot(ext[-1],ext[-1])==-1
    vals={f's{i+1}{j+1}':int(2*dot(p[i],p[j])) for i,j in combinations(range(5),2)}
    vals.update({f't{i+1}':int(2*dot(p[i],ext[-1])) for i in range(5)})
    vals.update(d=d,u=-1)
    gs=np.asarray(gammas(d))
    vertex={}
    weights=1
    for i,c in enumerate(indices):
        shape=[1]*4
        shape[i]=d
        vertex[c]=gs.reshape(*shape,*gs[0].shape)
        weights=weights*np.array([1]+[-1]*(d-1)).reshape(shape)
    def direct(row,record,group):
        ident,word,den,factor=row
        assert ident==record['id'] and factor==record['factor']==expected
        old=np.vstack([p[np.argsort(record['order'])],record['loop']@ext])
        assert np.array_equal(old[int(ident[-1])-1],p[0])
        assert sorted(dot(v@old,v@old)for v in den)==sorted(dot(v@ext,v@ext) for v in group['den'])
        a=np.eye(len(gs[0]))
        for v in word:a=a@(vertex[v] if type(v)==str else slash(v@old,gs))
        value=factor*4/len(gs[0])*(weights*np.trace(a,axis1=-1,axis2=-2)).sum()
        assert value==int(value.real) and abs(value)<2**52
        return int(value.real)
    return vals,direct

def polynomial(s,vals):
    acc=0
    for term in re.findall('[+-]?[^+-]+',s):
        c,*factors=term.split('*')
        n,_,b=c.partition('/')
        x,r=divmod(int(n)*16,int(b or 1))
        assert not r
        for factor in factors:
            k,_,a=factor.partition('^')
            x*=vals[k]**int(a or 1)
        acc+=x
    return acc

def check(data,rows,d,channel='qqggg',expected=-2):
    vals,direct=point(d,expected)
    take=[i for i in range(len(data)) if d==4 or i%11==0]
    count=0
    for i in take:
        g=data[i]
        assert g['tag']==1 and g['channel']==channel
        value=sum(direct(row,r,g)for row,r in rows[i])
        assert polynomial(g['num'],vals)==16*value,(d,i,value)
        count+=value!=0
    return dict(d=d,groups=len(take),nonzero=count,records=sum(len(rows[i])for i in take))

def main(work):
    def read(stem):
        return json.loads(lzma.open(work/f'{stem}.json.xz','rb').read())
    maps=read('routing')
    data=read('projected')
    rows=[[] for _ in data]
    words=set()
    for row,r in zip(sources(),maps,strict=True):
        rows[r['group']].append((row,r))
        _,a,b,_=row[0].split('.')
        w=(a+b[::-1]).replace('J','').lower()
        words.add(w.translate(str.maketrans(''.join(dict.fromkeys(w)),'abcd')))
    assert all(rows) and len(maps)==5*52*24 and len(data)==2635
    table=json.loads((here.parents[3]/'results/lean/n4lo_cf4/reuse/all_chords.json').read_text())
    assert table['basis'][0]=='CF^4' and table['algebra']['universal_rank']==105
    assert all(table['algebra']['words'][w][0]=='1' for w in words)
    total=Counter(sum(v[-1] for v in g['den'])for g in data)
    nonzero=Counter(sum(v[-1] for v in g['den'])for g in data if g['num']!='0')
    assert sum(nonzero.values())==2187
    hashes={k:sha256((work/f'{k}.json.xz').read_bytes()).hexdigest()for k in ('projected','routing')}
    print(json.dumps(dict(records=len(maps),color_words=len(words),groups=total,nonzero=nonzero,
                          sha256=hashes,Clifford=[check(data,rows,d)for d in (4,6)]),indent=2))

if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
