"""Compare all projected roots to the original six-particle integrands at d=12."""
import sys
import json
from pathlib import Path
import re
import numpy as np

from check import sample


def test(work):
    src=json.loads((work/'source.json').read_text())
    projected=json.loads((work/'central.json').read_text())
    assert len(projected)==6
    rng=np.random.default_rng(8535)
    sys.setrecursionlimit(30000)
    programs={}
    for k,v in projected.items():
        assert re.fullmatch(r'(?:s[1-6][1-6]|[d0-9*/^+\-])+',src[k])
        assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|[ d0-9*/^+()\-])+',v)
        programs[k]=[compile(t.replace('^','**'),'<input>','eval') for t in (src[k],v)]
    rows={k:[] for k in programs}
    d,batches,size=12,48,2048
    env={'__builtins__':{}}
    for _ in range(batches):
        ss=sample(6,rng,d,size)
        for k,(raw,project) in programs.items():
            den=k.split(',')[1:]
            ab,bc=[v for v in den if den.count(v)==1]
            assert '1' in ab and '1' not in bc
            A,B,C=set(ab[1:])-set(bc),set(ab[1:])&set(bc[1:]),set(bc[1:])-set(ab)
            def mask(w):
                return sum(1<<(int(i)-1) for i in w)
            def dot(u,v):
                return sum(ss['s'+''.join(sorted((i,j)))] for i in sorted(u) for j in sorted(v) if i!=j)
            m={mask(g):dot(g,g)/2 for g in [A,B,C]}
            X=dot('1',A)/m[mask(A)]
            s={(mask(g),mask(h)):dot(g,h) for g,h in [(A,B),(A,C),(B,C)]}
            for g in [B,C]:
                s[1,mask(g)]=dot('1',g)/X
            left=eval(raw,env,ss)/np.prod([ss[v] for v in k.split(',')],axis=0)
            right=eval(project,env,dict(d=d,m=m,s=s))/(ss['x1']/X*ss[ab]*ss[bc])
            rows[k].append([left.mean(),right.mean()])
    report={}
    for key,arr in rows.items():
        a,b=np.transpose(arr)
        err=float(np.std(a-b,ddof=1)/np.sqrt(batches))
        print(key,a.mean(),b.mean(),err,abs((a-b).mean())/err)
        assert abs((a-b).mean())<5*err
        report[key]=dict(raw=float(a.mean()),projected=float(b.mean()),difference_se=err)
    (work/'central_sample.json').write_text(json.dumps(dict(d=d,events=size*batches,groups=report),indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    test(Path(sys.argv[1]))
