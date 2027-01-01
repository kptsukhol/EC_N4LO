"""Independent CDR trace spot at integer d using explicit Euclidean Clifford matrices."""
from pathlib import Path
import sys,re,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31'/'vvr'))
from check import matrices

def test(rows,dim):
    g=matrices(dim)
    momenta=np.array([[1,1j,0,0,0,0],[2,0,2j,0,0,0],[3,0,0,3j,0,0],
                      [1,-2,1,-2,3,1],[2,1,-1,1,0,2]],complex)[:,:dim]
    p,b,r,k,l=momenta
    def slash(v):
        return np.tensordot(v,g,axes=1)
    variables=dict(d=dim,x=2*p@b,y=2*p@r,z=2*b@r,h1=k@k,h2=l@l,h12=2*k@l,
                   a1=2*p@k,b1=2*b@k,c1=2*r@k,a2=2*p@l,b2=2*b@l,c2=2*r@l)
    e1=variables['y']*g-2*p[:,None,None]*slash(r)
    e2=-variables['z']*g+2*b[:,None,None]*slash(r)
    assert np.array_equal(np.tensordot(r,e1,axes=1),np.zeros_like(g[0]))
    assert np.array_equal(np.tensordot(r,e2,axes=1),np.zeros_like(g[0]))
    mat={'G':g[:,None,None],'A':g[None,:,None],'B':g[None,None,:],'J':slash(p)}
    for row in rows:
        w,tree,tag=row['id'].split(':')
        current=p
        flux={'G':r,'J':-p-b-r,'A':k,'B':l}
        seq=slash(p)
        for i,c in enumerate(w):
            seq=seq@mat[c]
            current=current+flux[c]
            flux[c]=-flux[c]
            if i<5:
                assert np.array_equal(current,row['den'][i]@momenta)
                seq=seq@slash(current)
        assert np.array_equal(current,-b)
        q=p+r if tree=='GJ' else -b-r
        assert np.array_equal(q,row['den'][5]@momenta)
        assert np.array_equal(np.asarray(row['den'][6:])@momenta,momenta[3:])
        seq=seq@slash(b)@(e1 if tree=='GJ' else e2)[:,None,None]
        actual=-np.trace(seq,axis1=-1,axis2=-2).sum()*4/len(g[0])
        assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',row['num'])
        expected=eval(row['num'].replace('^','**'),{'__builtins__':{}},variables)
        assert actual==expected,(dim,row['id'],actual,expected)
    print('d =',dim,'passed',len(rows),'Clifford traces')
if __name__=='__main__':
    rows=json.loads(Path(sys.argv[1]).read_text())
    assert len(rows)==100
    for n in (4,6):test(rows,n)
