"""Explicit Lorentz tensors and independent d=4,6 Clifford check for FAA."""
from gluons import *
import numpy as np

def element(v,mom):
    n=mom.shape[1]
    g=np.eye(n)
    if v[0]=='dot':return v[1],v[2]@mom
    if v[0]=='quartic':
        _,s,(x,y,z)=v
        abcd=np.einsum('ab,cd->abcd',g,g)
        acbd=np.einsum('ac,bd->abcd',g,g)
        adbc=np.einsum('ad,bc->abcd',g,g)
        return s,x*(acbd-adbc)+y*(abcd-adbc)+z*(abcd-acbd)
    a,b,c,u,v,w=v
    pu,pv,pw=np.array([u,v,w])@mom
    t=(np.einsum('ij,k->ijk',g,pu-pv)+np.einsum('jk,i->ijk',g,pv-pw)+np.einsum('ik,j->ijk',g,pw-pu))
    return a+b+c,t
def contracted(vert,mom,idx):
    keep=sorted(set(idx)-{'J'})
    result=0
    for weight,factors in vert[1]:
        labels,arrays=zip(*(element(v,mom) for v in factors))
        result=result+weight*np.einsum(','.join(labels)+'->'+''.join(keep),*arrays)
    return result[tuple(idx[c] for c in keep)]
def run_checks():
    import clifford
    graphs=list(newgraphs())
    assert len(graphs)==17
    clifford.verify('gluons.json',graphs)
if __name__=='__main__':run_checks()
