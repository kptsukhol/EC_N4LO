"""Numerical spin-sum and fundamental-matrix controls in independent routings."""
from itertools import combinations
import math
import numpy as np

from flavor import flavor
from adjoint import blocks,colors
from spin import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'nnlo_detector_moments'))
from numeric_source import gammas,dot,momenta,slash

def algebra(n):
    basis=[]
    for i in range(1,n):
        for j in range(i):
            a=np.zeros((n,n),complex)
            a[i,j]=a[j,i]=.5
            basis.append(a)
            b=a.copy()
            b[i,j]=.5j
            b[j,i]=-.5j
            basis.append(b)
        basis.append(np.diag([1]*i+[-i]+[0]*(n-1-i))/math.sqrt(2*i*(i+1)))
    T=np.asarray(basis)
    abc=np.einsum('aij,bjk,cki->abc',T,T,T,optimize='greedy')
    assert np.allclose(2*np.einsum('aij,bji->ab',T,T),np.eye(len(T)))
    return T,2*(abc-abc.swapaxes(0,1)),abc

def color_test(folder):
    values=colors(folder,list(blocks()))
    for n in (2,3,4):
        T,B,abc=algebra(n)
        cf=(n*n-1)/(2*n)
        # Pair reversed quark loops and contract their open color with each tree order.
        triangle=abc-abc.swapaxes(0,1)
        box=abc+abc.swapaxes(0,1)
        assert abs(np.sum(box*B))<1e-12
        for sign,charged in [(1,abc.conj()),(-1,abc)]:
            assert abs(np.sum(triangle*charged)/n-sign*cf*n/4)<1e-12
            assert abs(np.sum(box*charged)-np.sum((2*box)**2)/8)<1e-12
        for (trace,ff),row in values.items():
            legs='ABCDEFG'[:len(trace)]
            chain=[a+i+j for a,i,j in zip(trace,legs,legs[1:]+legs[0])]
            calc=np.einsum(','.join(chain+list(ff))+'->',*([T]*len(chain)+[B]*len(ff)),optimize=('greedy',500000))/n
            pred=float(row.get('FFF',0)*cf**3+row.get('FFA',0)*cf**2*n+row.get('FAA',0)*cf*n**2)
            assert abs(pred-calc)<1e-12,(trace,ff,pred,calc)
    print('passed SU(2), SU(3), SU(4) for',len(values),'color traces',flush=True)

def evaluate(poly,variables):
    import re
    terms=[]
    for m in re.findall(r'[+-]?[^+-]+',poly):
        v=-1 if m.startswith('-') else 1
        for f in m.lstrip('+-').split('*'):
            k,_,power=f.partition('^')
            v*=(variables[k] if k in variables else float(F(k)))**int(power or 1)
        terms.append(v)
    return math.fsum(terms)

def contraction(word,closed,vertices,old,gam):
    d=len(gam)
    eta=np.array([1]+[-1]*(d-1))
    terms=[]
    def trace(word):
        inds=''.join(dict.fromkeys(x for x in word if isinstance(x,str)))
        res=np.eye(len(gam[0]))
        for v in word:
            if type(v)==str:
                shape=[1]*len(inds)
                shape[inds.index(v)]=d
                res=res@gam.reshape(tuple(shape)+gam.shape[1:])
            else:
                res=res@slash(v@old,gam)
        terms.append((inds,np.trace(res,axis1=-2,axis2=-1)*4/len(gam[0])))
    trace(word)
    if closed:trace(closed)
    g=np.diag(eta)
    for v in vertices:
        if len(v)==2:
            if type(v[1])==str:terms.append((''.join(v),g))
            else:terms.append((v[0],v[1]@old))
        else:
            a,b,c=v[:3]
            x,y,z=[t@old for t in v[3:]]
            V=g[:,:,None]*(x-y)[None,None,:]+g[None,:,:]*(y-z)[:,None,None]+g[:,None,:]*(z-x)[None,:,None]
            terms.append((a+b+c,V))
    for t in set(''.join(k for k,_ in terms)):
        terms.append((t,eta))
    return np.einsum(','.join(k for k,_ in terms)+'->',*(a for k,a in terms),optimize='greedy').real

def spin_test(folder,stem,d):
    if stem=='flavor':
        source=flavor()
        colors=['FAf','S']
    else:
        vals=globals()['colors'](folder,list(blocks()))
        source=(make(left,right,tag,(),{k:w*v for k,v in vals[t,f].items()})
                for left,right,t,f,w in blocks() if vals[t,f] for tag in range(1,5))
        colors=['FFF','FFA','FAA']
    ps=momenta(d,511)
    ext=np.vstack([ps,np.random.default_rng(5).normal(size=d)*.28])
    gam=np.array(gammas(d))
    routing=json.loads((folder/(stem+'_routing.json')).read_text())
    groups={c:json.loads((folder/(c+'.json')).read_text()) for c in colors}
    sums={c:[[]for _ in groups[c]] for c in colors}
    variables={f's{i+1}{j+1}':2*dot(ps[i],ps[j])for i,j in combinations(range(4),2)}
    variables.update({f't{i+1}':2*dot(ps[i],ext[-1])for i in range(4)})
    variables.update(u=dot(ext[-1],ext[-1]),d=d)
    traces=read(folder/stem/'spin.txt')
    err=0
    for (ident,word,closed,den,vertices,weight),route,poly in zip(source,routing,traces,strict=True):
        assert route['id']==ident and route['weight']=={c:str(t)for c,t in weight.items()}
        old=np.vstack([ps[np.argsort(route['order'])],route['loop']@ext])
        assert np.allclose(old[int(ident[-1])-1],ps[0])
        raw=contraction(word,closed,vertices,old,gam)
        calculated=evaluate(poly,variables)
        err=max(err,abs(calculated-raw)/max(1,abs(raw)))
        assert err<3e-11,(ident,err,calculated,raw)
        for c,j in route['group'].items():
            g=groups[c][j]
            assert g['tag']==1
            assert np.allclose(sorted(dot(v@old,v@old)for v in den),sorted(dot(v@ext,v@ext)for v in g['den']))
            sums[c][j].append(raw*float(weight[c]))
    for c in colors:
        for g,terms in zip(groups[c],sums[c],strict=True):
            check=evaluate(g['num'],variables)
            err=max(err,abs(check-math.fsum(terms))/max(1,abs(check)))
            assert terms and err<3e-11,(c,check,terms)
    print(stem,d,'rows',len(traces),'max discrepancy',err,flush=True)

if __name__=='__main__':
    folder=Path(sys.argv[1]).resolve()
    for stem in sys.argv[2:]:
        if stem=='colors':color_test(folder)
        else:
            for d in [4,6]:spin_test(folder,stem,d)
