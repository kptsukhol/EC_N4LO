"""Check each signed original product with d-dimensional Clifford matrices."""
from itertools import combinations,product
from pathlib import Path
import hashlib,json,lzma,sys,math,re
import numpy as np
from source import ROOT,products
sys.path.insert(0,str(ROOT/'scripts/lean/nnlo_detector_moments'))
from numeric_source import gammas,dot,momenta,slash


def evaluate(poly,variables):
    terms=[]
    for m in re.findall(r'[+-]?[^+-]+',poly):
        v=-1 if m.startswith('-') else 1
        for f in m.lstrip('+-').split('*'):
            symbol,_,power=f.partition('^')
            if symbol in variables:v*=variables[symbol]**int(power or 1)
            else:
                a,_,b=symbol.partition('/')
                v*=int(a)/int(b or 1)
        terms.append(v)
    return math.fsum(terms)


def check(routes,groups,d):
    ps=momenta(d,511)
    ext=np.vstack([ps,np.random.default_rng(5).normal(size=(2,d))*0.16])
    gs=gammas(d)
    mu=np.array(list(product(range(d),repeat=4)))
    sign=np.prod(np.where(mu==0,1,-1),axis=1)
    matrices={k:np.array(gs)[m] for k,m in zip('abch',mu.T)}
    variables={f's{i+1}{j+1}':2*dot(ps[i],ps[j]) for i,j in combinations(range(4),2)}
    for name,k in zip('tw',ext[-2:]):
        variables.update({f'{name}{i+1}':2*dot(ps[i],k)for i in range(4)})
    k,l=ext[-2:]
    variables.update(u=dot(k,k),v=dot(l,l),z=2*dot(k,l),d=d)
    sums=[[]for _ in groups]
    err=0.
    for (ident,word,den,tag,bridges),route in zip(products(),routes,strict=True):
        assert (route['id'],route['bridges'],route['factor'])==(ident,bridges,-4)
        old=ext
        if 'group' in route:
            m=np.array(route['map'])
            assert abs(round(np.linalg.det(m)))==1
            old=m@ext
            assert np.allclose(old[tag-1],ps[0])
            g=groups[route['group']]
            assert g['tag']==1 and g['id']==route['group']
            assert np.allclose(sorted(dot(a@old,a@old)for a in den),
                               sorted(dot(a@ext,a@ext)for a in g['den']))
        mat=np.eye(len(gs[0]))
        for v in word:
            mat=mat@(matrices[v] if isinstance(v,str)else slash(v@old,gs))
        val=-4*4/len(gs[0])*(sign@np.trace(mat,axis1=1,axis2=2)).real
        if 'group'in route:sums[route['group']].append(val)
        else:err=max(err,abs(val))
    for g,values in zip(groups,sums,strict=True):
        assert values
        result=evaluate(g['num'],variables)
        err=max(err,abs(result-math.fsum(values))/max(1,abs(result)))
        assert err<2e-11,(g['id'],err)
    print('d',d,'traces',len(routes),'groups',len(groups),'max scaled difference',err,flush=True)
    return float(err)


if __name__=='__main__':
    base=Path(sys.argv[1])
    target=Path(sys.argv[2])
    data={}
    for name in ('routing','projected'):
        raw=lzma.decompress((base/f'{name}.json.xz').read_bytes())
        data[name]=dict(sha256_uncompressed=hashlib.sha256(raw).hexdigest())
        if name=='routing':routes=json.loads(raw)
        else:groups=json.loads(raw)
    data.update(products=len(routes),adjacent_zero=sum('zero'in r for r in routes),groups=len(groups))
    data['max_scaled_error']={d:check(routes,groups,d)for d in (4,6)}
    target.write_text(json.dumps(data,indent=2)+'\n')
