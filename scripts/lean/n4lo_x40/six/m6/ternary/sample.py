"""Paired comparison of each projected root to its original signed 6-body integrand."""
import json
import re
import sys
from pathlib import Path
import numpy as np

from prepare import partition, six
sys.path.insert(0,str(six/'near'))
from check import sample,catalog


def r7_at_12(order):
    # Split off leg 5, then use u,v for the masses of 12 and 34 and t for the 34 decay.
    x,w=np.polynomial.legendre.leggauss(order)
    x=(1+x)/2
    u,y,t=x[:,None,None],x[None,:,None],x
    v=u*y
    weight=w[:,None,None]*w[None,:,None]*w*u*(u*v*(1-u)*(1-v)*t*(1-t))**4*(u-v)**10
    a=v+(u-v)*t
    return (weight/(a*(u+v-a))).sum()/weight.sum()*(24*23)/(14*13)


def test(work):
    src=json.loads((work.parent/'source.json').read_text())
    data=json.loads((work/'conditional.json').read_text())
    assert set(data)=={k for k,v in src.items() if v!='0' and len(partition(k)[-1][1])==3}
    rng=np.random.default_rng(664927)
    d,batches,size=12,64,2048
    sys.setrecursionlimit(30000)
    programs={}
    for key,f in data.items():
        assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',src[key])
        assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|R7|[ d0-9*/^+()\-])+',f)
        programs[key]=[compile(t.replace('^','**'),'<input>','eval') for t in (src[key],f)]
    assert 'RRRR[7]' in catalog.inclusive(5,((1,1,1,0,0),(1,1,0,1,0)))
    rows={k:[] for k in programs}
    env={'__builtins__':{}}
    r7=[]
    for _ in range(batches):
        ss,five=sample(6,rng,d,size),sample(5,rng,d,size)
        r7.append(np.mean(1/(five['s123']*five['s124'])))
        for k,(raw,project) in programs.items():
            _,children,poles=partition(k)[-1]
            def mask(w):
                return sum(1<<(int(i)-1) for i in w)
            def dot(u,v):
                return sum(ss['s'+''.join(sorted((i,j)))] for i in u for j in v if i!=j)
            m={mask(g):dot(g,g)/2 for g in children}
            s={(mask(g),mask(h)):dot(g,h) for g in children for h in children if mask(g)<mask(h)}
            tag=next(g for g in children if '1' in g)
            X=1
            if tag!='1':
                X=dot('1',tag)/m[mask(tag)]
                for g in children:
                    if g!=tag:
                        s[1,mask(g)]=dot('1',g)/X
            left=eval(raw,env,ss)/np.prod([ss[v] for v in k.split(',')],axis=0)
            right=eval(project,env,dict(d=d,m=m,s=s,R7=r7[-1]))/(ss['x1']/X*ss['s'+poles[0]]*ss['s'+poles[1]])
            rows[k].append([left.mean(),right.mean()])
    def se(a):
        return float(np.std(a,ddof=1)/np.sqrt(batches))
    report={}
    for key,arr in rows.items():
        a,b=np.transpose(arr)
        sigma=abs(np.mean(a-b))/se(a-b)
        print(list(src).index(key),a.mean(),b.mean(),sigma,flush=True)
        assert sigma<5
        report[key]=dict(raw=float(a.mean()),raw_se=se(a),projected=float(b.mean()),projected_se=se(b),difference_se=se(a-b))
    result=dict(d=d,events=size*batches,R7=dict(value=float(np.mean(r7)),se=se(r7)),groups=report)
    check=r7_at_12(48)
    assert d==12 and abs(check-r7_at_12(32))<1e-10 and abs(np.mean(r7)-check)<5*se(r7)
    print('R7',check,np.mean(r7),se(r7))
    (work/'sample.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    test(Path(sys.argv[1]))
