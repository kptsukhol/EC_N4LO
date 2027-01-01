"""Compare all ten individual bubble placements to direct unweighted five-body averages."""
from pathlib import Path
from math import prod
import json,re,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31'/'rrr'))
from sample import sample


def check(work):
    data=json.loads((work/'self.json').read_text())
    values=np.array(json.loads((work/'sample.json').read_text()))
    order=[0,2,1,3,4,5,6,8,7,9]
    programs=[]
    for row in data:
        p=row['num']
        assert re.fullmatch(r'(?:s[1-5][1-5]|[0-9d+*/^()-])+',p)
        programs.append(compile(p.replace('^','**'),'<FORM>','eval'))
    rng=np.random.default_rng(774)
    d=16
    trials=[]
    for _ in range(32):
        ss=sample(rng,d,8192)
        results=[]
        for i in order:
            terms=0
            for j in range(i,50,10):
                row=data[j]
                num=eval(programs[j],{'__builtins__':{}},ss)
                tag=int(row['id'][-1])
                den=prod(ss['s'+k] for k in row['den'])
                x=1-ss['s'+'12345'.replace(str(tag),'')]
                terms+=num*ss['s'+row['insertion']]**(d//2-2)/(den*x)
            results.append(np.mean(terms))
        trials.append(results)
    error=np.std(trials,axis=0,ddof=1)/np.sqrt(len(trials))
    means=np.mean(trials,axis=0)
    residual=abs(values-means)/error
    print(json.dumps(dict(order=order,d=d,events=32*8192,analytic=list(values),sampled=list(means),
                          standardErrors=list(error),maxZ=float(max(residual))),indent=2))
    assert np.all(residual<5),residual

if __name__=='__main__':
    check(Path(sys.argv[1]))
