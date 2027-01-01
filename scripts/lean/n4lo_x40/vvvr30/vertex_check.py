"""Reconstruct the two projected numerators from every signed index map."""
from vertex import *
from check import vvr_check,np

def direct(word,dim,vec):
    g=vvr_check.matrices(dim)
    slash=lambda v:np.tensordot(v,g,axes=1)
    p1,_,p3,*loop=vec
    # Polarization sum for T, vector contraction for the second term and W.
    matrices={'G':np.concatenate([g,[slash(p1),slash(p3)]])[:,None,None,None],
              'A':g[None,:,None,None],'B':g[None,None,:,None],'C':g[None,None,None,:]}
    out=slash(p1)
    v=p1.copy()
    sign=dict.fromkeys('ABC',1)
    for w in word[:-1]:
        if w=='G':
            v+=p3
        else:
            v+=sign[w]*loop['ABC'.index(w)]
            sign[w]*=-1
        out=out@matrices[w]@slash(v)
    assert np.array_equal(v,p1+p3)
    out=out.sum(axis=(1,2,3))
    tr=lambda a,b: np.trace(a@b,axis1=-1,axis2=-2).sum()*4/len(g[0])
    return tr(out[:-2],g)-2*tr(out[-2],slash(p3)),tr(out[-1],slash(p3))


def test(w,data,dim):
    vec=np.array([[1,1j,0,0,0,0],[0,0,0,0,0,0],[.5,0,.5j,0,0,0],
                  [1,-2,1,-2,1,0],[2,1,-1,1,0,2],[-1,2,1,1,1,-1]],complex)[:,:dim]
    den=[(v@vec)@(v@vec) for v in data['den']]
    for key,x in zip(('T','W'),direct(w,dim,vec)):
        y=0
        for idx,c in data[key].items():
            assert re.fullmatch(r'[+d0-9^*/\-]+',c)
            v=eval(c.replace('^','**'),{'__builtins__':{}},{'d':dim})
            for base,j,m in zip(data['base'],map(int,idx.split(',')),den,strict=True):
                assert base>=j
                v*=m**(base-j)
            y+=v
        assert x==y,(w,key,dim,x,y)


if __name__=='__main__':
    data={}
    for w in words():
        if w.endswith('J') and not set(route(w)).intersection(EXTERNAL):
            row=compute(w,Path(sys.argv[1]))
            for dim in (4,6):test(w,row,dim)
            data[w]=row
    assert len(data)==74
    print('Passed',len(data),'T,W coefficient maps')
    Path(sys.argv[2]).write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
