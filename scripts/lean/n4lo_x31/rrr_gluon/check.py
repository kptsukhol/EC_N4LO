"""Physical transverse states and open-line Ward identities, independently of FORM."""
from itertools import permutations, product
from pathlib import Path
import json
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rrr.check import point,spinors,scalar,gammas,transverse

def dot(a,b):
    return 2*a[...,0]*b[...,0]-np.sum(a*b,axis=-1)

def norm(p):
    return dot(p,p)

def W(p,u,q,v):
    return dot(2*p+q,v)[...,None]*u-dot(p+2*q,u)[...,None]*v-dot(u,v)[...,None]*(p-q)

def ordered(ps,order,pol,ward=None):
    d=ps.shape[1]
    gs=np.array(gammas(d))
    bra=spinors(ps[0],gs).conj().T@gs[0]
    ket=spinors(ps[1],gs)
    gs[1:]*=-1
    def slash(u):
        return np.einsum('...i,ijk->...jk',u,gs)
    def line(*vertices):
        out=0
        q=ps.sum(axis=0)
        current=(-q,np.array([*ps,q])[:,None,:])
        for i in range(len(vertices)+1):
            chain=vertices[:i]+(current,)+vertices[i:]
            amp=bra
            mom=ps[0]
            for k,e in chain[:-1]:
                mom=mom+k
                amp=amp@slash(e)@(slash(mom)/norm(mom))
            out=out+amp@slash(chain[-1][1])@ket
        return out
    a,b,c=order
    p,q,r=ps[list(order)]
    A,B,C=(pol[i] for i in order)
    P=p+q+r
    if ward is None:
        D=W(p,A,q,B)/norm(p+q)
        E=W(q,B,r,C)/norm(q+r)
        G=(W(p+q,D,r,C)+W(p,A,q+r,E)+2*dot(A,C)[...,None]*B
           -dot(A,B)[...,None]*C-dot(B,C)[...,None]*A)/norm(P)
        return (line((p,A),(q,B),(r,C))+line((p+q,D),(r,C))
                +line((p,A),(q+r,E))+line((P,G)))
    i,j=ward
    rev=i==c or (i==b and j==c)
    if rev:
        p,r=r,p
        A,C=C,A
        a,c=c,a
    if j==b or i==b:
        t=ps[i]
        v=1 if i==a else -1
        block=(p+q,t/norm(p+q))
        oneline=line((r,C),block) if rev else line(block,(r,C))
        other=t*dot(q,C)[...,None] if i==a else (q+r)*dot(t,C)[...,None]
        vec=W(p+q,t,r,C)/norm(p+q)+other/norm(q+r)
        return v*((-1 if rev else 1)*oneline+line((P,vec/norm(P))))
    vec=(p+q)*dot(p,B)[...,None]/norm(p+q)-p*dot(r,B)[...,None]/norm(q+r)
    return line((P,vec/norm(P)))

def longitudinal(ps):
    rng=np.random.default_rng(371)
    pol={i:rng.normal(size=(5,len(ps[0]))) for i in (2,3,4)}
    residuals=[]
    for order in permutations((2,3,4)):
        for i in order:
            full=ordered(ps,order,pol|{i:ps[i]})
            rhs=sum(ordered(ps,order,pol,(i,j))*dot(ps[j],pol[j])[None,:,None,None]
                    for j in order if j!=i)
            residuals.append(np.linalg.norm(full-rhs)/np.linalg.norm(full))
    return max(residuals)

def matrix():
    from source import COLORS
    orders=list(permutations((2,3,4)))
    g=np.array([[COLORS[''.join(str(left.index(j)+3) for j in right)]
                 for right in orders] for left in orders])/4
    residual=[]
    for n in (2,3,4):
        generators=[]
        for i in range(1,n):
            for j in range(i):
                t=np.zeros((n,n))
                t[i,j]=.5
                generators.extend([t+t.T,1j*(t-t.T)])
            generators.append(np.diag([1]*i+[-i]+[0]*(n-i-1))/np.sqrt(2*i*(i+1)))
        T=np.array(generators)
        assert np.allclose(np.einsum('aij,bji->ab',T,T),np.eye(len(T))*.5)
        C=np.einsum('aij,bjk,ckl->abcil',T,T,T,optimize=True)
        amplitudes=np.array([C.transpose(tuple(i-2 for i in s)+(3,4)).reshape(-1)
                              for s in orders])
        # transpose permutes the axes inversely, undo that ordering.
        amplitudes=amplitudes[[orders.index(tuple(2+s.index(i) for i in (2,3,4))) for s in orders]]
        exact=amplitudes@amplitudes.conj().T/n
        f=(n*n-1)/(2*n)
        residual.append(float(np.max(np.abs(exact-g@[f**3,f*f*n,f*n*n]))))
    assert max(residual)<1e-11
    return g,max(residual)

def physical(ps,g):
    d=ps.shape[1]
    q=ps.sum(0)
    x=2*dot(ps,q)
    ward=0.
    values=[]
    for i,j,a,b,c in permutations(range(5)):
        if i>j or not a<b<c:continue
        vectors=list(product(*(transverse(ps[i]) for i in (a,b,c))))
        pol={i+2:np.array(axis) for i,axis in enumerate(zip(*vectors))}
        p=ps[[i,j,a,b,c]]
        amplitudes=np.array([ordered(p,s,pol)
                             for s in permutations((2,3,4))]).reshape(6,6,-1)
        ward=max(ward,float(np.linalg.norm(amplitudes[:,5])/np.linalg.norm(amplitudes[:,:5])))
        amp=(amplitudes[:,:5]/np.sqrt(x[[i,j,a,b,c]])[None,:,None]).reshape(6,-1)
        values.append(np.einsum('ij,ijk->k',(amp@amp.conj().T).real,g)/6)
    return np.mean(values,axis=0)*4/(2**(d//2)),ward

def read(file):
    import gzip
    with gzip.open(file,'rt') as f:
        return json.load(f)

def stabilizers(path,data,control):
    """Compare FFF after summing permutations preserving the tag and each key."""
    import re,subprocess
    from source import FORM,PAIRS
    keys=sorted(set(data)|set(control))
    with (path/'compare.frm').open('w') as stream:
        print('Off Statistics; S d,'+','.join('s'+p for p in PAIRS)+';',file=stream)
        for i,key in enumerate(keys):
            print(f'L K{i} = 0',file=stream)
            ds=key.split(',')[1:]
            for tail in permutations('2345'):
                perm=dict(zip('12345',['1',*tail]))
                def rename(m):
                    return 's'+''.join(sorted(perm[j] for j in m[1:]))
                if sorted(map(rename,ds))!=ds:continue
                term=f"+({data.get(key,'0')})-({control.get(key,'0')})"
                print(re.sub('s[1-5][1-5]',lambda x:rename(x[0]),term),file=stream)
            print(';',file=stream)
        print('Print;\n.end',file=stream)
    res=subprocess.run([FORM,'-q','compare.frm'],cwd=path,text=True,capture_output=True,check=True)
    assert re.sub(r'\s+','',res.stdout)==''.join(f'K{i}=0;' for i in range(len(keys)))
    return len(keys)

if __name__=='__main__':
    path=Path(sys.argv[1])
    g,err=matrix()
    print('Color trace agreement',err)
    data={c:read(path/f'{c}.json.gz') for c in ('FFF','FFA','FAA')}
    abelian=read(Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/rrr/ggg.json.gz')
    output={'color_trace_error':err}
    for d in (4,6):
        ps=point(d)
        rhs=longitudinal(ps)
        val,ward=physical(ps,g)
        form=np.array([scalar(a,ps) for a in data.values()])
        base=scalar(abelian,ps)
        rel=float(np.max(abs(form-val)/abs(val)))
        print(d,'longitudinal Ward',rhs,'current',ward,'transverse',val,'FORM',form,'FFF',base,'err',rel,flush=True)
        assert max(rel,rhs,ward,abs(form[0]/base-1))<1e-9
        output[d]=dict(longitudinal=float(rhs),current=ward,transverse=val.tolist(),
                       form=form.tolist(),abelian=base,relative_error=rel)
    output['abelian_groups_checked']=stabilizers(path,data['FFF'],abelian)
    (path/'checks.json').write_text(json.dumps(output,indent=2)+'\n')
