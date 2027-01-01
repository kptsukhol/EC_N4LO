"""Feynman gauge proper two-loop pure gauge polarization in G(1,1) G(1,e), G(1,1)^2."""
from polarization import *
from itertools import product
from gluons import quartic_order
import numpy as np

# Vertices list the external indices a,b and repeated internal edge labels.
# Momenta outgoing. (-1)^loops from universal coupling/propagator conventions
# is +1 here. A ghost vertex has f(gluon,out,in) times outgoing momentum
# contracted with the gluon index. Each ghost cycle adds one minus sign.
def kernels():
    A0=('auv','k -l x')
    B0=('brs','-k m -y')
    C0=('urw','l -m z')
    D0=('vsw','-x y -z')
    rung=[A0,B0,C0,D0]
    yield 'K010',rung,'',sy.Rational(1,2),L*R*M*N*Y
    yield 'K015',rung,'ursv',-1,L*R*M*N*Y
    yield 'K011',rung,'rsw',-1,L*R*M*N*Y
    yield 'K019',rung,'uvw',-1,L*R*M*N*Y
    B1=('btv','-k l -x')
    D1=('trw','-l m -z')
    line=[A0,B1,C0,D1]
    yield 'K031',line,'',sy.Rational(1,2),L**2*R*M*Y
    yield 'K008',line,'rw',-1,L**2*R*M*Y
    yield 'K013',line,'urtv',-1,L**2*R*M*Y
    yield 'K014',line,'vtru',-1,L**2*R*M*Y
    q=[A0,C0,('bvrw','')]
    yield 'K036',q,'',sy.Rational(1,2),L*R*M*Y
    # The other labelled placement has identical projections after k -> -k.
    yield 'K046',q,'',sy.Rational(1,2),L*R*M*Y
    yield 'K059',[A0,B0,('uvrs','')],'',sy.Rational(1,4),L*R*M*N
    yield 'K070',[('auvw',''),('buvw','')],'',sy.Rational(1,6),L*Y*N

def color(factors):
    # Two external adjoint indices traced. A connected product of four f
    # is proportional to C_A^2, so an SU(2) evaluation suffices.
    adj=np.zeros((3,3,3),dtype=np.int64)
    for i in range(3):
        adj[i,(i+1)%3,(i+2)%3]=1
        adj[i,(i+2)%3,(i+1)%3]=-1
    assert len(factors)==4
    value=np.einsum(','.join(factors).replace('b','a')+'->',*([adj]*4))
    return sy.Rational(int(value),3*2**2)
def vertex_terms(legs,mom,cycle,extra):
    I=lambda x:'i'+x
    if len(legs)==4:
        for a,b,c,f in quartic_order(legs):
            term=f'(d_(i{a},i{c})*d_(i{b},i{f})-d_(i{a},i{f})*d_(i{b},i{c}))'
            yield [a+b+extra,c+f+extra],term
        return
    p=mom.split()
    cn=set(legs)&set(cycle)
    if not cn:
        yield [legs],cubic(*map(I,legs),*[v.replace('-','n') for v in p])
    else:
        assert len(cn)==2
        g,=set(legs)-cn
        # An oriented length-two bubble has two possible orientations,
        # equivalent under exchange of its internal edges.
        if len(cycle)==2:x,y=([cycle[0],cycle[1]] if 'u' in legs else [cycle[1],cycle[0]])
        else:
            x,y=next((a,b) for a,b in zip(cycle,cycle[1:]+cycle[:1]) if a in cn and b in cn)
        # x incoming and y outgoing at this vertex.
        out=p[legs.index(y)].replace('-','n')
        yield [g+y+x],f'd_(i{g},{out})'
def form_expr(verts,cycle):
    xs=[]
    for parts in product(*[vertex_terms(legs,mom,cycle,j) for (legs,mom),j in zip(verts,'ijhf')]):
        weight=color([a for cols,t in parts for a in cols])
        if weight:xs.append('('+str(weight)+')*'+'*'.join(t for cols,t in parts))
    return '('+'+'.join(xs)+')'
def numerators():
    deck='''Off Statistics;
Symbols d,L,R,M,N,Y;
Dimension d;
Indices ia,ib,iu,iv,ir,is,it,iw;
Vectors k,l,m,x,y,z,nk,nl,nm,nx,ny,nz;
'''
    rows={}
    for label,vs,cycle,w,den in kernels():
        expr=form_expr(vs,cycle)
        for key,P in [('H','d_(ia,ib)'),('K','k(ia)*k(ib)')]:
            deck+=f'Local {label}{key}=({w})*{P}*{expr};\n'
            rows[label+key]=den
    deck+='''contract;
id nk=-k;
id nl=-l;
id nm=-m;
id nx=-x;
id ny=-y;
id nz=-z;
id x=l-k;
id y=m-k;
id z=m-l;
id k.k=1;
id l.l=L;
id m.m=M;
id l.m=(L+M-Y)/2;
id k.l=(1+L-R)/2;
id k.m=(1+M-N)/2;
.sort
Format 255;
'''
    for key in rows:deck+=f'#write <{key}> "%E",{key}\n'
    deck+='.end\n'
    path=Path('pure')
    path.mkdir(exist_ok=True)
    form_settings(path)
    if not (path/'trace.frm').exists() or (path/'trace.frm').read_text()!=deck or not (path/'ok').exists():
        (path/'trace.frm').write_text(deck)
        for key in list(rows)+['ok']:(path/key).unlink(missing_ok=True)
        subprocess.run([form,'-q','trace.frm'],cwd=path,check=True)
        (path/'ok').touch()
    out={}
    for key,den in rows.items():
        t=re.sub(r'[\s\\]+','',(path/key).read_text())
        assert re.fullmatch('[dLRMNY*/+^0-9-]+',t),t
        raw=sy.sympify(t,locals={s.name:s for s in vars5+(d,)})
        idx=[den.as_powers_dict()[s] for s in vars5]
        out[key]={tuple(int(a-i) for a,i in zip(idx,p)):coeff for p,coeff in sy.Poly(raw,*vars5).terms()}
    return out
def pure():
    values={}
    for key,poly in numerators().items():
        value=sy.factor(sum(c*I(*idx) for idx,c in poly.items()))
        print(key,value)
        values[key]=value
    total=sy.factor(sum(v for k,v in values.items() if k.endswith('H'))/(d-1))
    long=sy.factor(sum(v for k,v in values.items() if k.endswith('K')))
    print('H',total)
    print('K',long)
    assert long==0
    assert sy.cancel(total-total.diff(A)*A-total.diff(C)*C)==0
    out={'v022':{'FAA':fmt(total.diff(A))},'v023':{'FAA':fmt(total.diff(C))}}
    print(out)
    Path('pure.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':pure()
