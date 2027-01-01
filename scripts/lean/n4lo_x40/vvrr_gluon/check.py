"""Exact-integer checks of the routed scalar source, with explicit Clifford matrices."""
from collections import defaultdict
from itertools import product,combinations
from pathlib import Path
import hashlib,json,lzma,re,sys
import numpy as np
from source import graph_words, route, tag_trace, k, l
root=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(root/'scripts/lean/nnlo_detector_moments'))
from numeric_source import gammas,dot,slash


def point(d):
    v=np.array([[1,1,0,0],[1,0,1,0],[1,0,0,1],[2,-2,0,0],[0,1,1,-1],[1,-1,1,1]])
    if d==6:
        v=np.column_stack([v,[[0,0]]*4+[[2,0],[1,-1]]])
    assert all(dot(p,p)==0 for p in v[:4])
    vals={'s'+str(i+1)+str(j+1):2*int(dot(v[i],v[j])) for i,j in combinations(range(4),2)}
    vals.update({t+str(i+1):2*int(dot(v[i],v[j])) for i in range(4) for t,j in [('t',4),('w',5)]})
    vals.update(d=d,u=int(dot(v[4],v[4])),v=int(dot(v[5],v[5])),z=2*int(dot(v[4],v[5])))
    return v,vals


def matrix(d):
    gs=gammas(d)
    indices=np.array(list(product(range(d),repeat=4)))
    metric=np.prod(np.where(indices==0,1,-1),axis=1)
    symbols={a:np.array(gs)[i] for a,i in zip('abch',indices.T)}
    def evaluate(word,vec):
        m=np.eye(len(gs[0]))
        for letter in word:
            m=m@(symbols[letter] if isinstance(letter,str) else slash(letter@vec,gs))
        return 4/len(gs[0])*(metric@np.trace(m,axis1=-1,axis2=-2))
    return evaluate


def scalar(poly,values):
    total=0
    if poly=='0':
        return 0
    for term in re.findall('[+-]?[^+-]+',poly):
        coeff,*factors=term.split('*')
        a,_,b=coeff.partition('/')
        assert (16*int(a))%int(b or 1)==0
        val=16*int(a)//int(b or 1)
        for fac in factors:
            x,_,n=fac.partition('^')
            val*=values[x]**int(n or 1)
        total+=val
    return total


def diagonal(left,right):
    for a,b in [('cchh',''),('chch',''),('chhc',''),('','cchh'),('','chch'),('','chhc'),('cc','hh')]:
        if left==right[0]+a+right[1]+b+right[2]:
            return 'cc_hh' if a and b else a or b


def verify(work):
    with lzma.open(work/'routing.json.xz','rt') as f:
        source=json.load(f)
    table=json.loads((root/'results/lean/n4lo_cf4/reuse/all_chords.json').read_text())
    assert table['basis'][0]=='CF^4'
    mapped=defaultdict(list)
    classes=defaultdict(list)
    chords=set()
    diagonal_ids=defaultdict(set)
    for row in source['records']:
        a,b=row['left'],row['right']
        word=(a+b[::-1]).replace('J','')
        norm=dict(zip(dict.fromkeys(word),'abcd'))
        key=''.join(map(norm.get,word))
        assert table['algebra']['words'][key][0]=='1'
        chords.add(key)
        mapped[row['group']].append(row)
        diag=diagonal(a,b)
        if diag:
            classes[diag].append(row)
            diagonal_ids[diag].add(row['group'])
    assert [len(classes[x]) for x in ('cchh','chhc','chch','cc_hh')]==[48,48,48,24]
    assert len(source['excluded'])+len(source['records'])//24==len(graph_words())==630
    for ids in diagonal_ids.values():
        for idx in ids:
            assert all(diagonal(m['left'],m['right']) for m in mapped[idx])
    checks=[]
    with lzma.open(work/'projected.json.xz','rt') as f:
        data=json.load(f)
    seen={g['id'] for g in data}
    assert seen=={key for key,v in mapped.items() if not all(row['zero'] for row in v)}
    for d in (4,6):
        p,values=point(d)
        trace=matrix(d)
        count=nonzero=0
        for i,g in enumerate(data):
            if d==6 and i%47 and g['id'] not in set.union(*diagonal_ids.values()):
                continue
            expected=0
            for row in mapped[g['id']]:
                order=row['order']
                orig=p[np.argsort(order)].copy()
                if row['reverse']:
                    orig[4:]*=-1
                a,b,t=row['left'],row['right'],row['tag']
                assert np.array_equal(orig[t-1],p[0])
                for new,old in ((g['den'][:8],route(a)+(k,l)),(g['den'][8:],route(b))):
                    assert sorted(dot(v@p,v@p) for v in new)==sorted(dot(v@orig,v@orig) for v in old)
                expected+=trace(tag_trace(a,b,t),orig)
            actual=scalar(g['num'],values)
            assert abs(16*expected-actual)==0,(i,g['id'],expected,actual)
            count+=1
            nonzero+=actual!=0
        checks.append(dict(d=d,groups=count,nonzero=nonzero))
        print(checks[-1],flush=True)
    return dict(chords=len(chords),groups=len(data),nonzero=sum(g['num']!='0' for g in data),
                diagonal={name:dict(products=len(rows),groups=sorted(diagonal_ids[name],key=int)) for name,rows in classes.items()},
                projected_sha256=hashlib.sha256((work/'projected.json.xz').read_bytes()).hexdigest(),checks=checks)


if __name__=='__main__':
    work=Path(sys.argv[1])
    (work/'checks.json').write_text(json.dumps(verify(work),indent=2)+'\n')
