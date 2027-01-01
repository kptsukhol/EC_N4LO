"""Compare the projected groups to the original six-body traces on unweighted events."""
from pathlib import Path
import json
import re
import sys

import numpy as np

from prepare import partition,ctx,fmpq_mpoly
from m6.four.check import projected_vars, sample


def combine(work):
    def read(name):
        return json.loads((work/(name+'.json')).read_text())
    source=read('source')
    raw={k:p for k,p in source.items() if p!='0'}
    assert len(source)==52 and len(raw)==41
    first,second=read('nested'),read('axis')
    assert len(first)==31 and len(second)==10 and not (first.keys()&second.keys())
    merged=first|second
    assert merged.keys()==raw.keys()
    data={k:merged[k] for k in raw}
    (work/'conditional.json').write_text(json.dumps(data,indent=2)+'\n')
    return raw,data


def check(work,repeat=None):
    raw,projected=combine(work)
    d,batches,size,seed=12,48,2048,173920
    if repeat:
        raw={k:p for k,p in raw.items() if k in repeat}
        batches,seed=192,230841
    rng=np.random.default_rng(seed)
    sys.setrecursionlimit(30000)
    programs={}
    for key,num in raw.items():
        children,_,cross=partition(key)
        assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|[ d0-9*/^+()\-])+',projected[key])
        p=str(fmpq_mpoly(num,ctx).subs({'d':d}))
        programs[key]=(tuple(children),cross,compile(p.replace('^','**'),'<raw>','eval'),
                       compile(projected[key].replace('^','**'),'<projected>','eval'))
    rows={k:[] for k in raw}
    env={'__builtins__':{}}
    for _ in range(batches):
        ss=sample(6,rng,d,size)
        inputs={cs:projected_vars(cs,ss) for cs in {cs for cs,*_ in programs.values()}}
        for key,(cs,cross,source,projection) in programs.items():
            m,s,X=inputs[cs]
            left=eval(source,env,ss)/np.prod([ss[k] for k in key.split(',')],axis=0)
            right=eval(projection,env,dict(d=d,m=m,s=s))/(ss['x1']/X*np.prod([ss['s'+k] for k in cross],axis=0))
            rows[key].append((left.mean(),right.mean()))
    report={}
    for key,row in rows.items():
        a,b=np.transpose(row)
        err=float(np.std(a-b,ddof=1)/np.sqrt(batches))
        print(key,a.mean(),b.mean(),err,abs((a-b).mean())/(err or 1))
        assert abs((a-b).mean())<=5*err,key
        report[key]=dict(raw=float(a.mean()),projected=float(b.mean()),difference_se=err)
    return dict(d=d,seed=seed,events=size*batches,groups=report)


if __name__=='__main__':
    assert __debug__
    work=Path(sys.argv[1])
    report=check(work)
    selected=[k for k,v in report["groups"].items() if abs(v["raw"]-v["projected"])>2.5*v["difference_se"]]
    if selected:
        report["repeat"]=check(work,selected)
    (work/'sample.json').write_text(json.dumps(report,indent=2)+'\n')
