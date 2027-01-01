"""Represent the auxiliary box sectors by external permutations of the published masters."""
from itertools import permutations
from pathlib import Path
import sys,json
import numpy as np
from fixed import canonical,p,b,r,neg,families
from basis import basis

def candidates(f):
    props=families[f]
    slots={canonical(u):i for i,u in enumerate(props)}
    for g,nums in basis.items():
        for n,nu in enumerate(nums.split(),1):
            physical=[u for u,power in zip(families[g],nu) for _ in range(int(power))]
            # Anchor two independent lines of the master to two propagators of f.
            u,v=next((i,j) for i,j in permutations(physical,2) if abs(i[3]*j[4]-i[4]*j[3])==1)
            mat=np.array([p,b,r,u,v])
            inv=np.rint(np.linalg.inv(mat)).astype(int)
            assert np.array_equal(mat@inv,np.eye(5))
            rows=np.array(physical)@inv
            for perm in permutations([p,b,r]):
                for U,V in permutations(props+list(map(neg,props)),2):
                    if abs(U[3]*V[4]-U[4]*V[3])!=1:
                        continue
                    indices=[slots.get(canonical(tuple(row)),-1) for row in rows@np.array([*perm,U,V])]
                    if -1 not in indices:
                        key=f+'['+','.join(str(indices.count(i)) for i in range(9))+']'
                        relabel=tuple(perm.index(i) for i in (p,b,r))
                        yield key,(g,n,relabel)

if __name__=='__main__':
    out=Path(sys.argv[1])
    mappings={}
    for f in ['pc','pd','pe']:
        for key,value in candidates(f):
            mappings.setdefault(key,value)
    out.write_text(json.dumps(mappings,sort_keys=True)+'\n')
