"""Independent six-term gamma checks in original momentum coordinates."""
from oddgluon import *
from itertools import combinations
from importlib.util import spec_from_file_location,module_from_spec
import numpy as np,math
spec=spec_from_file_location('gg_checks',src/'vrr_gluon/check.py')
cc=module_from_spec(spec)
spec.loader.exec_module(cc)

def color_test():
    for n in [2,3,4]:
        T,b,abc=cc.algebra(n)
        F=(n*n-1)/(2*n)
        triangle=abc-abc.swapaxes(0,1)
        for sign,tree in [(1,abc.conj()),(-1,abc),(-2,-b.conj()/2)]:
            calc=np.sum(triangle*tree)/n
            assert abs(calc-sign*F*n/4)<1e-10,(n,calc,sign)
        assert abs(np.sum((abc+abc.swapaxes(0,1))*b))<1e-10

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
        indices=['e' if k in insertions else v for k,v in enumerate(w)]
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
    trace(closed,{})
    g=np.diag(eta)
    for v in verts:
        if len(v)==2:terms.append((v[0],v[1]@old))
        else:
            a,b,c=v[:3]
            x,y,z=[t@old for t in v[3:]]
            V=(g[:,:,None]*(x-y)[None,None,:]+g[None,:,:]*(y-z)[:,None,None]+g[:,None,:]*(z-x)[None,:,None])
            terms.append((a+b+c,V))
    for t in set(''.join(k for k,_ in terms)):terms.append((t,eta))
    return np.einsum(','.join(k for k,_ in terms)+'->',*(a for k,a in terms),optimize='greedy').real

def check(out,d):
    ps=cc.momenta(d,1182)
    ext=np.vstack([ps,np.random.default_rng(513).normal(size=d)*.35])
    gam=np.array(cc.gammas(d))
    variables={f's{i+1}{j+1}':2*cc.dot(ps[i],ps[j]) for i,j in combinations(range(4),2)}
    variables.update({f't{i+1}':2*cc.dot(ps[i],ext[-1]) for i in range(4)})
    variables.update(u=cc.dot(ext[-1],ext[-1]),d=d)
    routing=json.loads(lzma.decompress((out/'routing.json.xz').read_bytes()))
    groups=json.loads(lzma.decompress((out/'groups.json.xz').read_bytes()))
    spin=s.read(out/'spin.txt')
    sums=defaultdict(list)
    err=0
    distinct=0
    for index,(ident,word,closed,den,verts,weights) in enumerate(physical()):
        m=routing[4*index]
        old=np.vstack([ps[np.argsort(m['order'])],m['loop']@ext])
        tag=int(ident[-1])-1
        assert np.allclose(old[tag],ps[0])
        # Retrieve J markers independently from unprojected fermion words.
        left,right,t=ident.split('.')
        l,_=s.line(s.p1,s.p2,left[1:],dict(J=s.neg(s.q),r=s.pair),'J')
        rightrow,=[r for r in s.tree(right[0]=='H') if r[0]==right]
        r,_=s.line(s.p1,s.p2,rightrow[1],rightrow[2],'J')
        bare=(s.p1,)+l+(s.p2,)+r[::-1]
        i,j=[k for k,v in enumerate(bare) if v=='J']
        assert tuple(s.basis[tag] if v=='J' else v for v in bare)==word
        lr=[]
        for side in [0,1]:
            y=matrix(word,closed,verts,old,gam,i,j,tag,side)
            lr.append(y)
            k=4*index+2*side
            f=(cc.evaluate(spin[k],variables)-cc.evaluate(spin[k+1],variables))/2
            err=max(err,abs(f-y)/max(1,abs(y)))
        distinct+=abs(sum(lr))>1e-11
        targets=set()
        for k in range(4):
            r=routing[4*index+k]
            assert r['id'][3:]==ident and r['order']==m['order'] and r['loop']==m['loop']
            targets.update(r['group'].values())
        if not targets:
            assert max(map(abs,lr))<1e-11
            continue
        g,=targets
        assert np.allclose(sorted(cc.dot(v@old,v@old)for v in den),
                           sorted(cc.dot(v@ext,v@ext)for v in groups[g]['den']))
        sums[g].append((1 if tag==0 else -1)*float(weights['FAf'])*(lr[0]-lr[1])/4)
    for index,g in enumerate(groups):
        y=math.fsum(sums[index])
        calc=cc.evaluate(g['num'],variables)
        err=max(err,abs(y-calc)/max(1,abs(y)))
    assert err<1e-10
    return dict(d=d,max_scaled_deviation=float(err),different_orientation_terms=int(distinct))

def exact(out):
    sectors=Sectors(4)
    grouped=defaultdict(lambda:[0]*4)
    for row,p in zip(calculated(physical()),s.read(out/'spin.txt'),strict=True):
        ident,_,_,ds,_,coeff,_=row
        k=(0 if ident[0]=='L' else 1)+2*(int(ident[-1])-1)
        grouped[ds][k]+=fmpq(str(coeff['FAf']))*fmpq_mpoly(p,sectors.ctx)
    assert len(grouped)==18
    assert all(a==c and b==d for a,b,c,d in grouped.values())
    four=(*sectors.ctx.gens()[:-1],sectors.ctx.constant(4))
    diff=[a-b for a,b,c,d in grouped.values() if a!=b]
    assert len(diff)==14 and all(not p.compose(*four) for p in diff)
    for ds,(a,b,c,d) in grouped.items():
        sectors.put([orient(v) for v in ds]+[X],a+b+c+d)
    assert json.loads(json.dumps(list(sectors.collect())))==json.loads((out/'OGFAf.json').read_text())
    return dict(reflection_equal_per_orientation=18,left_right_difference_generic_d=14,
                left_right_difference_d4=0,scalar_rows_match=True)

def run(out):
    color_test()
    result=dict(colors=[2,3,4],exact=exact(out),checks=[check(out,d) for d in (4,6)])
    result['hash']=sha256((out/'OGFAf.json').read_bytes()).hexdigest()
    (out/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)
def guarded_check(task):
    try:run(task[0]);return True
    except Exception:traceback.print_exc();return False
if __name__=='__main__':
    guard.WORKER=1400<<20
    assert guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    raise SystemExit(0 if guard.run(guarded_check,[(Path(sys.argv[1]).resolve(),)],1) else 1)
