"""Cross-check FORM index translation against independent matrix traces."""
from chords import *
from functools import lru_cache
import numpy as np

def gamma(n):
    assert n in (4,6)
    x=np.array([[0,1],[1,0]])
    y=np.array([[0,-1j],[1j,0]])
    z=np.diag([1,-1])
    a=[x,y]
    for _ in range(n//2-1):
        a=[np.kron(g,z) for g in a]+[np.kron(np.eye(len(a[0])),g) for g in (x,y)]
    return np.array(a)

def setup(n):
    mom=np.array([[.5,.5j,0,0,0,0],[.5,-.5j,0,0,0,0],[1,-1,0,2,1,0],
                  [0,1,2,-1,0,1],[-1,0,2,1,0,-1]])
    return mom[:,:n]
def direct(g,mom):
    n=mom.shape[1]
    _,w,ps,_,closed,vert,_=g
    G=gamma(n)
    c=4/G.shape[1]
    def v(u):return u@mom
    def slash(u):return np.einsum('i,ijk->jk',v(u),G)
    labels=sorted(set(w)-{'J'}|{x for x in closed if isinstance(x,str)})
    ixs=np.indices([n]*(1+len(labels))).reshape(len(labels)+1,-1)
    idx=dict(zip(['J']+labels,ixs))
    def mu(x):return G[idx[x]]
    def tr(a):return c*np.trace(a,axis1=-2,axis2=-1)
    def seq(word):
        z=np.eye(G.shape[1])
        for x in word:z=z@(mu(x) if isinstance(x,str) else slash(x))
        return z
    t=tr(seq(closed)) if closed else 1
    if vert and vert[0]=='glue':
        from gluons_check import contracted
        t=t*contracted(vert,mom,idx)
    elif vert:
        a1,a2,a3,u1,u2,u3=vert
        i,j,h=idx[a1],idx[a2],idx[a3]
        t=t*((i==j)*(v(u1)-v(u2))[h]+(j==h)*(v(u2)-v(u3))[i]+(h==i)*(v(u3)-v(u1))[j])
    factors=slash(p)
    proj=slash(b)@mu('J')@slash(p)-slash(p)@mu('J')@slash(b)
    vv=dd=factors
    for j,x in enumerate(w):
        vv=vv@mu(x)
        dd=dd@(proj if x=='J' else mu(x))
        if j<len(ps):
            vv=vv@slash(ps[j])
            dd=dd@slash(ps[j])
    tail=slash(b)@mu('J')
    return np.array([(t*tr(dd@tail)).sum(),-(t*tr(vv@tail)).sum()])

@lru_cache(None)
def coeff(expr,n):
    numer,sep,den=expr.partition('/(2*(d-2))')
    assert den=='' and sep and re.fullmatch(r'[0-9d+*^()\-/]+',numer)
    return float(sy.sympify(numer).subs(d,n))
def scalar(row,mom):
    den=row['den']@mom
    u=np.einsum('ij,ij->i',den,den)
    def num(tag):
        out=0j
        for s,w in row[tag].items():
            pref=coeff(w,mom.shape[1])
            for i,(a,b) in enumerate(zip(row['base'],map(int,s.split(',')))):
                if a!=b:
                    assert a>b
                    pref*=u[i]**(a-b)
            out+=pref
        return out
    return np.array([num('D'),num('V')])
def verify(file,graphs):
    data=json.loads(Path(file).read_text())
    rows={name:v for name,v in data.values()}
    for n in (4,6):
        mom=setup(n)
        for g in graphs:
            got=direct(g,mom)
            expect=scalar(rows[g[0]],mom)
            assert np.array_equal(got,expect),(g[0],n,got,expect)
            if g[0].startswith('chord'):
                w=g[1]
                rev=canonical(w[::-1])
                swapped=mom[[1,0]+[2+'ABC'.index(c) for c in dict.fromkeys(w[::-1].replace('J',''))]]
                swapped[2:]*=-1
                val=direct(graph(rev),swapped)
                assert np.array_equal(got,val),(g[0],n,got,val)
        print(file,n,len(graphs),'passed',flush=True)
if __name__=='__main__':
    verify('open.json',list(sources()))
    if Path('chords.json').exists():verify('chords.json',[graph(w) for w in words()])
