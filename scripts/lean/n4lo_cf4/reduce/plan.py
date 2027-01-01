"""Sparse linear IBPs with one shifted line in four loops."""
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np

def generators(basis,mask):
    # Differentiate each scalar coordinate under delta l_a = c_a v.
    # Physical projections are integer in this chart (the supplied ISPs are 2*l_i.l_j).
    C=basis['coordinates']
    H=np.array([*basis['matrix'],[0]*14+[1]],dtype=np.int64)
    J=np.rint(np.linalg.inv(H)).astype(np.int64)
    assert (H@J==np.eye(15)).all()
    unit=np.eye(5,dtype=np.int64)
    V=np.unique(np.vstack([basis['physical'],unit]),axis=0)
    B=np.array([c for c in product([0,1,-1],repeat=4) if next((x for x in c if x),0)==1])
    dots=np.zeros((5,5,15),np.int64)
    for k,(i,j) in enumerate(C):
        dots[i,j,k]=dots[j,i,k]=1+(i==j)
    dots[4,4,14]=2
    dots=dots@J
    choices=[]
    for v in V:
        Z=(dots.transpose(2,0,1)@v).T
        for c in B:
            raw=np.array([c[i]*Z[j]+(c[j]*Z[i] if j<4 and j!=i else 0) for i,j in C])
            deriv=-H[:-1,:-1]@raw
            where=np.transpose(deriv.nonzero())
            moves=[(int(i),int(j),int(deriv[i,j])) for i,j in where]
            cost=sum(1+3*(mask>>i&1)+5*(mask>>i&1 and j<14 and not mask>>j&1) for i,j,_ in moves)
            choices.append((cost,len(choices),np.outer(c,v).reshape(-1),int(c@v[:4]),moves))
    piv={}
    for cost,_,a,div,moves in sorted(choices):
        p=1000003
        for i in range(len(a)):
            if a[i]%p:
                if i in piv:
                    a=(a-a[i]*piv[i])%p
                else:
                    piv[i]=a*pow(int(a[i]),-1,p)%p
                    yield (div,moves)
                    break
        if len(piv)==20:break
    assert len(piv)==20

def write(root,key,mask,out):
    data=json.loads((root/'index.json').read_bytes())[key]
    cuts=json.loads((root/(key+'.cuts')).read_bytes())
    delta=data['powers'].index(1)
    assert mask>>delta&1 and str(mask) in cuts['classes']
    preferred=[a for a,b in cuts['preferred'] if sum(1<<j for j,n in enumerate(a) if n>0)|(1<<delta)==mask]
    print(delta,mask,len(preferred),file=out)
    for row in preferred:print(*row,file=out)
    for div,moves in generators(data['basis'],mask):
        print(div,len(moves),*sum((list(t) for t in moves),[]),file=out)

if __name__=='__main__':
    write(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.stdout)
