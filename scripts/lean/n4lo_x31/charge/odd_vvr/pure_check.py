"""Independent direct gamma matrices, with explicit Lorentz sums at d=4 and 6."""
from pure import *
import fixed as f
import numpy as np
import functools,math
sys.path.insert(0,str(home/'scripts/lean/nnlo_detector_moments'))
from numeric_source import gammas,slash,dot


def compare(rows,d):
    rng=np.random.default_rng(3019+d)
    vec=rng.normal(size=(3,d-1))
    ps=np.vstack([np.column_stack((np.linalg.norm(vec,axis=1),vec)),rng.normal(size=(2,d))])
    gs=np.array(gammas(d))
    m=np.array([1]+[-1]*(d-1))
    eta=np.diag(m)
    def sl(v):return slash(v,gs)
    Q=sl(ps[:3].sum(axis=0))
    P,B=map(sl,ps[:2])
    sp={a:dot(ps[i],ps[j])*(1 if i==j else 2) for a,(i,j) in zip(f.sp,f.pairs)}
    sp['d']=d
    # Evaluate each distinct signed monomial once, without compiling the
    # full polynomial as Python.  FORM writes rationals as n/m.
    @functools.lru_cache(maxsize=100000)
    def term(s):
        sign=-1 if s[0]=='-' else 1
        value=float(sign)
        for item in s.lstrip('+-').split('*'):
            if item.isdigit():
                value*=int(item)
            elif '/' in item:
                num,den=item.split('/')
                value*=int(num)/int(den)
            else:
                var,_,power=item.partition('^')
                value*=sp[var]**int(power or '1')
        return value
    def evaluate(s):
        return math.fsum(map(term,re.findall('[+-]?[^+-]+',s)))
    def axial(T):
        return (Q@gs@T+gs@T@Q+T@Q@gs-Q@T@gs-T@gs@Q-gs@Q@T)/6
    def vertex(v):
        if v[0]=='metric':return ''.join(v[1:]),eta
        if v[0]=='dot':return v[1],np.array(v[2])@ps
        if v[0]=='quartic':
            # Color tensors pair ij|kl, ik|jl, il|jk. In particular the
            # last tensor multiplies eta_ij eta_kl - eta_ik eta_jl.
            _,indices,(a,b,c)=v
            return indices,((b+c)*np.einsum('ij,kl->ijkl',eta,eta)
                            +(a-c)*np.einsum('ik,jl->ijkl',eta,eta)
                            -(a+b)*np.einsum('il,jk->ijkl',eta,eta))
        i,j,t,a,b,c=v
        def mul(ix,u,w):return np.einsum(ix,eta,(np.array(u)-w)@ps)
        return i+j+t,mul('ij,k->ijk',a,b)+mul('jk,i->ijk',b,c)+mul('ki,j->ijk',c,a)
    refs={}
    for key,colors,word,momenta,den,_,*vertices in raw():
        lines=g.prop(word,momenta)
        if set(lines).intersection(g.source.EXTERNAL):continue
        factors=[vertex(v) for v in vertices]
        for t,tag,side in itertools.product(['GJ','JG'],[1,2],['VA','AV']):
            A=axial(P if tag==1 else B)
            seq=[p,*chain(word,lines),b,*reversed(chain(t,g.source.route(t)))]
            letters='abcdefghijklmnopqrstuvwxyz'[:len(seq)]+'a'
            adj=side=='AV'
            pieces=factors.copy()
            for i,v in enumerate(seq):
                indices=letters[i:i+2]
                if not isinstance(v,str):
                    pieces.append((indices,sl(np.array(v)@ps)))
                elif v=='J':
                    pieces.append(('J'+indices,A if adj else gs))
                    adj=not adj
                else:
                    pieces.append((v+indices,gs))
            # Lower one end of each Minkowski contraction before planning the
            # trace.  This keeps every index pairwise for the einsum optimizer.
            joint=''.join(a for a,_ in pieces)
            lorentz={h for h in joint if h.isupper()}
            assert all(joint.count(h)==2 for h in lorentz)
            for i,(indices,tensor) in enumerate(pieces):
                for axis,h in enumerate(indices):
                    if h in lorentz:
                        tensor=tensor*m.reshape((1,)*axis+(d,)+(1,)*(tensor.ndim-axis-1))
                        lorentz.remove(h)
                pieces[i]=indices,tensor
            assert not lorentz
            val=np.einsum(','.join(a for a,_ in pieces)+'->',*(v for _,v in pieces),optimize=('greedy',2**20))
            sign=(1 if tag==1 else -1)*(1 if side=='VA' else -1)
            refs[f'{key}:{t}:{tag}:{side}']=val*sign/len(gs[0])
    assert len(refs)==len(rows)==1240 and set(refs)=={row['id'] for row in rows}
    err=max((float(abs(refs[row['id']]-evaluate(row['num']))/max(1,abs(refs[row['id']]))),row['id']) for row in rows)
    gap=max(abs(v-refs[key[:-2]+'AV'])/max(1,abs(v)) for key,v in refs.items() if key.endswith('VA'))
    print(d,err,gap,flush=True)
    assert err[0]<3e-8 and ((d==4 and gap<1e-8) or (d==6 and gap>.01))
    return dict(dimension=d,rows=len(refs),max_scaled_error=err[0],max_VA_AV_gap=float(gap))

if __name__=='__main__':
    wd=Path(sys.argv[1])
    rows=json.loads((wd/'odd.json').read_bytes())
    (wd/'matrix.json').write_text(json.dumps([compare(rows,d) for d in (4,6)],indent=1)+'\n')
