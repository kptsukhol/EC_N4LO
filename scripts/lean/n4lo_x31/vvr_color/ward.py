"""Identify physically equal dotted scalar integrals after a permutation sum."""
from graphs import *
import fixed as F
import numpy as np
from basis import basis

def orbit(f,powers,perm):
    physical=[u for u,e in zip(F.families[f],powers) for _ in range(int(e))]
    for a,h in itertools.permutations(physical,2):
        if abs(a[3]*h[4]-a[4]*h[3])!=1:continue
        tran=np.array([p,b,r,a,h])
        inv=np.rint(np.linalg.inv(tran)).astype(int)
        assert np.array_equal(tran@inv,np.eye(5,dtype=int))
        rows=np.array(physical)@inv
        for u,v in itertools.product([1,-1],repeat=2):
            mapping=np.array([*perm,k if u==1 else neg(k),l if v==1 else neg(l)])
            yield tuple(sorted(F.canonical(tuple(t)) for t in rows@mapping))

def labels():
    seen={}
    for perm in itertools.permutations([p,b,r]):
        row=[]
        for f,powers in {**basis,'pe':'1001110 1111110'}.items():
            for ns in powers.split():
                key=min(orbit(f,ns,perm))
                row.append(seen.setdefault(key,len(seen)+1))
        yield row

if __name__=='__main__':
    ids=list(labels())
    print('classes',max(map(max,ids)))
    Path(sys.argv[1]).write_text(json.dumps(ids)+'\n')
