"""Check the packed integer coefficient maps against explicit gamma matrices."""
from run import *
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31/vvr'))
from importlib.util import spec_from_file_location,module_from_spec
spec=spec_from_file_location('vvr_check',Path(sys.path[0])/'check.py')
vvr_check=module_from_spec(spec)
spec.loader.exec_module(vvr_check)


def matrices(word,dim,vec):
    g=vvr_check.matrices(dim)
    slash=lambda v:np.tensordot(v,g,axes=1)
    p,b,r,k,l,m=vec
    arrays={'G':g[:,None,None,None],'A':g[None,:,None,None],'B':g[None,None,:,None],'C':g[None,None,None,:]}
    for tag in range(1,4):
        arrays['G']=g[:,None,None,None]
        flux={'G':r,'A':k,'B':l,'C':m,'J':-p-b-r}
        arrays['J']=slash(vec[tag-1])
        seq=slash(p)
        v=p
        for j,s in enumerate(word):
            v=v+flux[s]
            flux[s]=-flux[s]
            seq=seq@arrays[s]
            if j!=7:
                assert np.array_equal(v,route(word)[j]@vec)
                seq=seq@slash(v)
        assert np.array_equal(v,-b)
        # Sum the three repeated virtual polarizations before the tree.
        seq=seq.sum(axis=(1,2,3))@slash(b)
        arrays['G']=g
        for tree in ('GJ','JG'):
            q=p+r if tree=='GJ' else -b-r
            assert np.array_equal(q,route(tree)[0]@vec)
            amp=seq@arrays[tree[1]]@slash(q)@arrays[tree[0]]
            # G is summed once, including its contraction on the other side.
            yield tree,tag,-np.trace(amp,axis1=-1,axis2=-2).sum()*4/len(g[0])


def check(word,wd,dim):
    vec=np.array([[1,1j,0,0,0,0],[2,0,2j,0,0,0],[1,0,0,1j,0,0],
                  [1,-2,1,-2,1,0],[2,1,-1,1,0,2],[-1,2,1,1,1,-1]],complex)[:,:dim]
    var=np.array([(1 if i==j else 2)*(vec[i]@vec[j])
                  for j in range(6) for i in range(j+1) if i!=j or i>=3])
    data=gzip.decompress((wd/f'{word}.bin.gz').read_bytes())
    vals={}
    for t,j,v in rows(word,data):
        a=np.frombuffer(v,dtype='<i4').reshape(-1,2)
        key=a[:,0]
        y=a[:,1].astype(complex)
        assert np.all(key[:-1]<key[1:]) and np.all(a[:,1]!=0)
        for _ in range(6):
            y*=var[key%18]
            key=key//18
        assert np.max(key)<=4
        vals[t,j]=np.sum(y*dim**key)/64
    for tree,tag,v in matrices(word,dim,vec):
        x=vals.get((tree,tag),0)
        assert x==v,(word,tree,tag,dim,x,v)


if __name__=='__main__':
    wd=Path(sys.argv[1])
    for i,w in enumerate(sys.argv[2:] or json.loads((wd/'hashes.json').read_text())):
        for dim in (4,6):
            check(w,wd,dim)
        if i%25==0:print(i,w,flush=True)
