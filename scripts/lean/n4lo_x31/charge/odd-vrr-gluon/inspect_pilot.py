"""Independent six-term gamma checks in original momentum coordinates."""
from odd_vrr import *
from itertools import combinations
from importlib.util import spec_from_file_location,module_from_spec
import numpy as np,math
spec=spec_from_file_location('gg_checks',src/'vrr_gluon/check.py')
cc=module_from_spec(spec)
spec.loader.exec_module(cc)

def matrix(word,closed,verts,old,gam,i,j,tag,side):
    d=len(gam)
    eta=np.array([1]+[-1]*(d-1))
    terms=[]
    Q=cc.slash(old[:4].sum(0),gam)
    P=cc.slash(old[tag],gam)
    A=(Q@gam@P+gam@P@Q+P@Q@gam-P@gam@Q-gam@Q@P-Q@P@gam)/6
    # The right current is geometrically reversed but the minus sign
    # for the conjugate three-form is included only by the outer subtraction.
    def trace(w,insertions):
        indices=['w' if k in insertions else v for k,v in enumerate(w)]
        labels=''.join(dict.fromkeys(x for x in indices if isinstance(x,str)))
        res=np.eye(len(gam[0]))
        for k,v in enumerate(indices):
            if isinstance(v,str):
                shape=[1]*len(labels)
                shape[labels.index(v)]=d
                g=insertions.get(k,gam)
                res=res@g.reshape(tuple(shape)+g.shape[1:])
            else:res=res@cc.slash(v@old,gam)
        terms.append((labels,np.trace(res,axis1=-2,axis2=-1)*4/len(gam[0])))
    trace(word,{i:A if side==0 else gam,j:gam if side==0 else A})
    if closed:trace(closed,{})
    g=np.diag(eta)
    for v in verts:
        if len(v)==2:
            if type(v[1])==str:terms.append((''.join(v),g))
            else:terms.append((v[0],v[1]@old))
        else:
            a,b,c=v[:3]
            x,y,z=[t@old for t in v[3:]]
            V=(g[:,:,None]*(x-y)[None,None,:]+g[None,:,:]*(y-z)[:,None,None]+g[:,None,:]*(z-x)[None,:,None])
            terms.append((a+b+c,V))
    for t in set(''.join(k for k,_ in terms)):terms.append((t,eta))
    return np.einsum(','.join(k for k,_ in terms)+'->',*(a for k,a in terms),optimize='greedy').real

def check(task,d):
    out,itype,chunk,raw=task
    folder=out/f'{itype}{chunk:03d}'
    spin=s.read(folder/'spin.txt')
    ps=cc.momenta(d,1182)
    ext=np.vstack([ps,np.random.default_rng(513).normal(size=d)*.35])
    gam=np.array(cc.gammas(d))
    variables={f's{i+1}{j+1}':2*cc.dot(ps[i],ps[j]) for i,j in combinations(range(4),2)}
    variables.update({f't{i+1}':2*cc.dot(ps[i],ext[-1]) for i in range(4)})
    variables.update(u=cc.dot(ext[-1],ext[-1]),d=d)
    errors=[]
    for n,row in enumerate(raw):
        ident,word,closed,den,verts,weights=row
        i,j=positions(ident,word)
        tag=int(ident[-1])-1
        order,sgn,shift=s.route(row)[-1]
        old=np.vstack([ps[np.argsort(order)],np.array([*shift[:4],sgn])@ext])
        for side in (0,1):
            k=4*n+2*side
            x=(cc.evaluate(spin[k],variables)-cc.evaluate(spin[k+1],variables))/2
            y=matrix(word,closed,verts,old,gam,i,j,tag,side)
            errors.append(abs(x-y)/max(abs(y),1))
    print('d',d,'rows',len(raw),'chunk',chunk,'max scaled discrepancy',max(errors),flush=True)
    assert max(errors)<2.e-9
    return float(max(errors))

def tests(t):
    try:
        out,=t
        tasks=batches(out,physical(out),True)
        checks={d:[check(task,d) for task in tasks] for d in (4,6)}
        (out/'pilot_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
        return True
    except Exception:
        traceback.print_exc()
        return False

if __name__=='__main__':
    guard.WORKER=900<<20
    assert __debug__ and guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    raise SystemExit(0 if guard.run(tests,[(Path(sys.argv[1]).resolve(),)],1) else 1)
