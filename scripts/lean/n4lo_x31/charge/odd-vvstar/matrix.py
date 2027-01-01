"""Independent checks against explicit antisymmetrized gamma products."""
from spin import *
import numpy as np
sys.path.insert(0,str(Path(os.environ["EC_HOME"])/"scripts/lean/nnlo_detector_moments"))
from numeric_source import gammas,slash,dot

def check(rows,d):
    rng=np.random.default_rng(1200+d)
    v=rng.normal(size=(3,d-1));v=np.column_stack((np.linalg.norm(v,axis=1),v))
    ps=np.vstack((v,rng.normal(size=d)))
    ps/=np.sqrt(dot(v.sum(0),v.sum(0)))
    g=np.asarray(gammas(d))
    n=len(g[0]);m=np.array([1]+[-1]*(d-1))
    def sl(v):return slash(np.array(v)@ps,g)
    Q=sl(q);P=sl(p1);B=sl(p2)
    A=(Q@g@P+g@P@Q+P@Q@g-Q@P@g-P@g@Q-g@Q@P)/6
    def openword(word,j,pol):
        res=np.eye(n)
        for a in word:
            if a=='g':t=pol
            elif a in ('K','J'):t=j
            elif a=='a':t=g
            else:t=sl(a)
            res=res@t
        return np.tensordot(m,res,axes=1) if res.ndim==3 else res
    def dagger(X):return g[0]@X.conj().T@g[0]
    sp=dict(x=2*dot(ps[0],ps[1]),y=2*dot(ps[0],ps[2]),z=2*dot(ps[1],ps[2]),
            u=dot(ps[3],ps[3]),d=d,**{f'h{i+1}':dot(ps[i],ps[3]) for i in range(3)})
    def ev(t):return eval(t.replace('^','**'),{'__builtins__':{}},sp)
    vals=np.zeros((len(rows),7),dtype=complex)
    for mu in range(d):
        for j in range(d):
            def amp(vec):
                c,w,current,gl=vec
                return ev(c)*openword(w,g[mu],g[j])*(1 if gl is None else (np.array(gl)@ps)[j])*(1 if current is None else (np.array(current)@ps)[mu])
            left=np.array([sum(amp(t) for t in tensor) for tensor in basis()])
            for i,(key,_,_,terms) in enumerate(loops()):
                assert rows[i]['id']==key
                X=sum(s*openword(w,A[mu],g[j])*(1 if gl is None else (np.array(gl)@ps)[j]) for s,w,gl in terms)
                vals[i]+=-m[mu]*m[j]*np.trace(P@left@B@dagger(X),axis1=-1,axis2=-2)*4/n
    form=np.array([[ev(t) for t in row['odd']] for row in rows])
    diff=np.abs(vals-form)/np.maximum(1,np.abs(vals))
    print(d,diff.max(),np.unravel_index(np.argmax(diff),diff.shape))
    assert diff.max()<1e-10
    return dict(d=d,entries=vals.size,maxerr=diff.max())
if __name__=='__main__':
    out=Path(sys.argv[1])
    rows=json.loads((out/'spin.json').read_text())
    (out/'matrix.json').write_text(json.dumps([check(rows,d) for d in (4,6)],indent=1)+'\n')
