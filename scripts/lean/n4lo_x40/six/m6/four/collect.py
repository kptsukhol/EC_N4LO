"""Validate the finite integrals and transfer only proven identical root shapes."""
from pathlib import Path
import json
import sys
import numpy as np
import sympy as sp
from gaussian import keys,data

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'outer'))
from integrate import parse,read,d


def collect(work):
    def load(name):
        return json.loads((work/(name+'.json')).read_text())
    raw=read('m6/four/central.json')
    samples=read('m6/four/sample.json')['groups']
    grids={i:load('seven'+str(i)) for i in (88,116,136)}
    d12=load('seven-4')
    direct=read('m6/four/direct.json')['results']
    gaussian={eps:load('seven'+eps) for eps in direct}
    groups=read('m6/four/single.json')
    assert len(groups)==3
    for i,key in keys().items():
        j=str(i)
        ref=np.array(grids[136][j])
        delta=np.max([np.abs(ref-g[j]) for g in grids.values()],axis=0)
        assert np.all(delta<[1.e-9,1.e-7,2.e-6,5.e-5]),(i,delta)
        leading=(1 if i in [98,99] else 4 if i==127 else 0 if i==107 else 2)/3
        assert abs(ref[0]-leading)<1.e-10
        residual={}
        for eps,test in direct.items():
            row=test[j]
            assert key==row['key']
            residual[eps]=(gaussian[eps][j]-row['phase_mean'])/row['phase_se']
            assert abs(residual[eps])<5,(i,eps,residual)
        assert abs(d12[j]-samples[key]['projected'])<max(.03*abs(d12[j]),5*samples[key]['difference_se'])
        groups[key]=dict(index=i,B4=ref.tolist(),average12=d12[j],grid_spread=delta.tolist(),pull=residual)
    assert len(groups)==10
    table=read('m7/four/conditional.json')
    target=read('m7/four/indices.json')
    transfer={}
    for key,expr in table.items():
        factors=key.split(',')[1:]
        mass,=[k for k in set(factors) if factors.count(k)==2]
        if '1' in mass:
            continue
        x,y=sorted(v for v in factors if set(v)<set(mass))
        source='x1,'+','.join(sorted(x if v==y else v for v in factors))
        assert sp.cancel((d-2)*parse(expr)+4*parse(raw[source]))==0
        row=dict(source=source,index=target[key])
        if source in groups:
            # -4/(d-2)=-2/(1-epsilon).
            row['B4']=(-2*np.cumsum(groups[source]['B4'])).tolist()
        transfer[key]=row
    assert len(transfer)==19
    def total(rows,n):
        values=[r['B4'] for r in rows.values() if 'B4' in r]
        assert len(values)==n
        return np.sum(values,axis=0).tolist()
    return dict(groups=groups,transfer=transfer,six=total(groups,10),seven=total(transfer,7))


if __name__=='__main__':
    assert __debug__
    result=collect(Path(sys.argv[1]))
    print(result['six'],result['seven'])
    (Path(sys.argv[1])/'integrated.json').write_text(json.dumps(result,indent=2)+'\n')
