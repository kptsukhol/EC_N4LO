"""Pointwise matrix traces and an independent numerical contour integral for the slope."""
import sys,json,re
from pathlib import Path
import numpy as np
from mpmath import mp

def matrices(dim):
    axes=[np.array(m,dtype=complex) for m in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    g=axes[:2]
    for _ in range(dim//2-1):
        g=[np.kron(m,axes[2]) for m in g]+[np.kron(np.eye(len(g[0])),m) for m in axes[:2]]
    return np.array(g)

def test(rows,dim):
    g=matrices(dim)
    vec=np.array([[1,1j,0,0,0,0],[2,0,2j,0,0,0],[3,0,0,3j,0,0],
                  [1,-2,1,-2,3,1],[2,1,-1,1,0,2]],complex)[:,:dim]
    p,b,r,k,l=vec
    slash=lambda v:np.tensordot(v,g,axes=1)
    var=dict(d=dim,x=2*p@b,y=2*p@r,z=2*b@r,h1=k@k,h2=l@l,h12=2*k@l,
             a1=2*p@k,b1=2*b@k,c1=2*r@k,a2=2*p@l,b2=2*b@l,c2=2*r@l)
    for row in rows:
        w,t,tag=row['id'].split(':')
        assert int(tag)==row['tag']
        flux={'G':r,'J':-p-b-r,'A':k,'B':l}
        current=p
        seq=slash(p)
        mat={'G':g[:,None,None],'A':g[None,:,None],'B':g[None,None,:],'J':slash(vec[int(tag)-1])}
        for i,c in enumerate(w):
            seq=seq@mat[c]
            current=current+flux[c]
            flux[c]=-flux[c]
            if i<5:
                assert np.array_equal(current,row['den'][i]@vec)
                seq=seq@slash(current)
        assert np.array_equal(current,-b)
        q=p+r if t=='GJ' else -b-r
        assert np.array_equal(q,row['den'][5]@vec)
        assert np.array_equal(np.asarray(row['den'][6:])@vec,vec[3:])
        seq=seq@slash(b)@mat[t[1]]@slash(q)@mat[t[0]]
        value=-np.trace(seq,axis1=-1,axis2=-2).sum()*4/len(g[0])
        assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',row['num'])
        scalar=eval(row['num'].replace('^','**'),{'__builtins__':{}},var)
        assert scalar==value,(row['id'],scalar,value)
    print('d =',dim,':',len(rows),'exact matrix comparisons passed')

def contour():
    # A22 part. Generate both bubbles as Feynman-parameter integrals at complex epsilon.
    mp.dps=55
    points=32
    def one(e):
        d=4-2*e
        co=(d-8)*(d*d-12*d+24)/(4*(d-2))
        bubble=mp.gamma(e)*mp.quad(lambda t:(t*(1-t))**(-e),[0,1])
        radial=mp.quad(lambda t:t**(1-4*e)*(1-t)**(-e),[0,1])
        angular=mp.quad(lambda t:t**(1-e)*(1-t)**(-3*e),[0,1])
        return (8*mp.exp(3*mp.euler*e)*mp.cospi(2*e)*co*radial*angular*bubble**2
                /mp.gamma(1-e)/e)
    value=sum(one(mp.expjpi(2*mp.mpf(i)/points)/100) for i in range(points))/points
    expected=mp.mpf(16482)/3-mp.mpf(1066)/3*mp.pi**2-296*mp.zeta(3)
    print('A22 contour',mp.nstr(value.real,35),'absolute residual',mp.nstr(abs(value-expected),5))
    assert abs(value-expected)<mp.mpf('1e-32')

if __name__=='__main__':
    raw=json.loads(Path(sys.argv[1]).read_text())
    assert len(raw)==200
    for dim in [4,6]:
        test(raw,dim)
    contour()
