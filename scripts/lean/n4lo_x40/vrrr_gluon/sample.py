"""Independent Monte Carlo test of the phase moments after one-loop integration."""
from itertools import combinations
from pathlib import Path
import json,math,re,sys
import numpy as np

def sample(work):
    d=12
    rng=np.random.default_rng(15722)
    e=2-d//2
    rows=json.loads((work/'moments.json').read_text())
    nums=json.loads((work/'sample_input.json').read_text())
    calc=json.loads((work/'averages.json').read_text())
    assert rows.keys()==nums.keys()==calc.keys()
    def expr(p):
        assert re.fullmatch(r'(?:s[1-5][1-5]|[0-9*/^() +\-])+',p)
        return compile(p.replace('^','**'),'<Wolfram>','eval')
    def value(p):
        assert re.fullmatch(r'(?:gm\[-[0-9]+\]|[0-9e*/^() +\-])+',p)
        gm={-i:math.factorial(-e*i)for i in range(1,10)}
        return eval(p.replace('^','**'),{'__builtins__':{}},dict(e=e,gm=gm))
    denom={}
    for i,g in rows.items():
        v=list(g['den'])
        for node in g['tree']:
            if node[-1]:v.append([1+node[2],node[-1]])
        mass=sum(1<<(int(c)-1)for c in g['loops'][-1])
        denom[i]=v+[[mass,e]]
    masks={k for den in denom.values()for k,n in den}|{30}
    polys={i:expr(p)for i,p in nums.items()}
    batches,size=128,4096
    means=[]
    for _ in range(batches):
        # Tilt by exp(-q^0), then remove q^2 by homogeneity.
        vec=rng.normal(size=(size,5,d-1))
        vec/=np.linalg.norm(vec,axis=2,keepdims=True)
        p=rng.gamma(d-2,size=(size,5,1))*np.concatenate((np.ones((size,5,1)),vec),axis=2)
        def mass(k):
            t=p[:,[i for i in range(5)if k>>i&1]].sum(1)
            return t[:,0]**2-(t[:,1:]**2).sum(1)
        scale=mass(31)
        s={i:mass(i)/scale for i in masks}
        x=1-s[30]
        env={f's{i+1}{j+1}':mass((1<<i)+(1<<j))/scale for i,j in combinations(range(5),2)}
        vals=[eval(polys[i],{'__builtins__':{}},env)/(x*math.prod(s[k]**n for k,n in denom[i])) for i in rows]
        means.append([float(v.mean())for v in vals]+[float(sum(vals).mean())])
    expected={i:value(calc[i])for i in rows}
    expected['sum']=sum(expected.values())
    report={}
    for (i,v),seq in zip(expected.items(),np.transpose(means),strict=True):
        err=float(np.std(seq,ddof=1)/np.sqrt(len(seq)))
        val=float(np.mean(seq))
        report[i]=dict(exact=v,sampled=val,error=err,pull=(val-v)/err)
    worst=max(abs(r['pull'])for r in report.values())
    print('max |pull|',worst,'total',report['sum'])
    assert worst<5
    (work/'sample.json').write_text(json.dumps(dict(d=d,events=size*batches,max_abs_pull=worst,tests=report),indent=2)+'\n')

if __name__=='__main__':
    assert __debug__
    sample(Path(sys.argv[1]))
