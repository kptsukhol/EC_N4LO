"""Two-loop proper polarization in Feynman gauge, fermionic colors only."""
from targets import *
from openline import form,form_settings
from functools import lru_cache
L,R,M,N,Y=vars5=sy.symbols('L R M N Y')
A,C=sy.symbols('A C') # G11 G(1,e), G11^2
def cubic(a,b,c,u,v,w):
    return '('+'+'.join('d_(%s,%s)*(d_(%s,%s)-d_(%s,%s))'%(i,j,t,x,t,y)
        for i,j,t,x,y in [(a,b,c,u,v),(b,c,a,v,w),(c,a,b,w,u)])+')'
def numerator():
    # k^2=1, x=l-k, y=m-k, z=m-l. Vectors at ordinary cubic outgoing.
    # Pure-gauge loop and fermion loop are included as G11 controls.
    deck='''Off Statistics;
Symbols d,L,R,M,N,Y;
Dimension d;
Indices i,j,a,b,h;
Vectors k,l,m,x,y,z,t,u,v;
'''
    rows={}
    for a,typ in [('i','H'),('k','K')]:
        V1=cubic(a,'j','a','u','t','l')
        V2=cubic(a,'j','b','k','x','v')
        V3=cubic(a,'j','a','k','x','v')
        rows['E'+typ]=('g_(1,%s,x,h,y,%s,m,h,l)'%(a,a),L*R*M*N*Y)
        rows['S'+typ]=('g_(1,%s,x,h,y,h,x,%s,l)'%(a,a),L*R**2*N*Y)
        rows['B'+typ]=(V1+'*'+V2+'*g_(1,a,z,b,m)',L**2*R*M*Y)
        rows['T'+typ]=('g_(1,%s,y,j,z,a,m)*'%a+V3,L*R*M*N*Y)
        rows['F'+typ]=('-g_(1,%s,x,%s,l)'%(a,a),L*R)
        rows['G'+typ]=('-1/2*'+V1+'*'+V3,L*R)
        rows['X'+typ]=('-d_(%s,l)*d_(%s,x)'%(a,a),L*R)
    for key,(expr,den) in rows.items():
        deck+=f'Local {key}={expr};\n'
    deck+='''tracen,1;
contract;
id x=l-k;
id y=m-k;
id z=m-l;
id u=-k;
id v=-l;
id t=k-l;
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
    path=Path('polarization')
    path.mkdir(exist_ok=True)
    form_settings(path)
    if not (path/'trace.frm').exists() or (path/'trace.frm').read_text()!=deck or not (path/'ok').exists():
        (path/'trace.frm').write_text(deck)
        for key in list(rows)+['ok']:(path/key).unlink(missing_ok=True)
        subprocess.run([form,'-q','trace.frm'],cwd=path,check=True)
        (path/'ok').touch()
    out={}
    for key,(_,den) in rows.items():
        t=re.sub(r'[\s\\]+','',(path/key).read_text())
        assert re.fullmatch('[dLRMNY*/+^0-9-]+',t),t
        raw=sy.sympify(t,locals={s.name:s for s in vars5+(d,)})
        poly=sy.Poly(raw,*vars5)
        idx=[den.as_powers_dict()[s] for s in vars5]
        out[key]={tuple(int(a-i) for a,i in zip(idx,p)):coeff for p,coeff in poly.terms()}
    return out
@lru_cache(None)
def G(a,b,outer=False):
    # G(a+offset,b) relative to G(offset,1) (outer) or G(1,1).
    if b<=0 or (not outer and a<=0):return 0
    base=e if outer else sy.S.One
    i=a if outer else a-1
    j=b-1
    return sy.cancel(sy.rf(base+1-d/2,i+j)*sy.rf(d/2-base,-i)*sy.rf(d/2-1,-j)/
                (sy.rf(base,i)*sy.rf(1,j)*sy.rf(d-base-1,-i-j)))

def r(a,b):return (d/2-a)/(d-a-b)
@lru_cache(None)
def Rpower(a,b,n):
    # tensor bubble with L^(-a) Y^(-b), numerator R^n, external m.
    # Strip M^(d/2-a-b) G11. k.m=(1+M-N)/2.
    g=G(a,b)
    if n==0 or not g:return sy.sympify(g)
    u=1+M-N
    h=G(a-1,b)
    if n==1:return h*M+g*(1-u*r(a,b))
    assert n==2
    rr=r(a,b)*(d/2-a+1)/(d-a-b+1)
    gg=(h-g*rr)/d
    return (M*M*G(a-2,b)+2*M*h+g-2*u*(h*M*r(a-1,b)+g*r(a,b))
            +u*u*g*rr+4*M*gg)

@lru_cache(None)
def I(L0,R0,M0,N0,Y0):
    a,b,c,h,f=L0,R0,M0,N0,Y0
    if f<=0:
        assert f>=-1
        # Two independent bubbles with possible numerator Y=(l-m)^2.
        g=G(a,b)*G(c,h)
        if f==0 or not g:return C*g
        return C*(G(a-1,b)*G(c,h)+G(a,b)*G(c-1,h)-2*r(a,b)*r(c,h)*g)
    if min(a,b,c,h)>0:
        assert (a,b,c,h,f)==(1,1,1,1,1)
        # d/dl.(l-m) on five unit propagators.
        return 2/(d-4)*(I(2,1,1,1,0)-I(2,1,0,1,1))
    if min(a,b)>0:a,b,c,h=c,h,a,b
    if b>0:a,b,c,h=b,a,h,c
    assert b<=0
    if min(a,h)<=0:return sy.S.Zero
    P=sy.Poly(Rpower(a,f,-b),M,N)
    return A*sum(w*G(a+f+c-2-i,h-j,True) for (i,j),w in P.terms())

def reduce():
    data=numerator()
    out={}
    for key,obj in data.items():
        if key[0] in 'FGX':
            x=sum(w*G(a,b) for (a,b,_,_,_),w in obj.items())
        else:x=sum(w*I(*idx) for idx,w in obj.items())
        out[key]=sy.factor(x/(d-1) if key[1]=='H' else x)
        print(key,out[key])
    colors={}
    for key in ['H','K']:
        ff=sy.factor(-out['E'+key]-2*out['S'+key])
        fa=sy.factor(out['E'+key]/2+out['B'+key]-out['T'+key])
        print('FFf'+key,ff)
        print('FAf'+key,fa)
        print('Gg'+key,sy.factor(out['G'+key]+out['X'+key]))
        if key=='H':
            ff0=16*(e-1)*(2*e-1)*(e**2-2*e+2)/(e**2*(2*e-3))*A-4*(e-1)*(2*e**2-e+2)/(e*(2*e-3))*C
            # Independent check from NNNLO_FFNF_PREPARATION, section 5.
            assert sy.factor(ff+ff0)==0
            assert sy.factor(out['GH']+out['XH']-(3*d-2)/(2*(d-1)))==0
            assert sy.factor(out['FH']+2*(d-2)/(d-1))==0
            for name,x in [('FFf',ff),('FAf',fa)]:
                assert sy.cancel(x-x.diff(A)*A-x.diff(C)*C)==0
                colors[name]=x
                print(name,'A',fmt(x.diff(A)),'C',fmt(x.diff(C)))
        else:
            assert ff==fa==out['FK']==0
            assert sy.factor(out['GK']+out['XK'])==0
    return colors

def emit(dest):
    from openline import compute
    # Re-evaluate the one-loop open-line numerators. Subtopologies missing
    # an external quark line are scaleless because p1^2=p2^2=0.
    out=compute(('control','AJA',[add(p,k),sub(k,b)],[k],(),None,{}),dest)[1]
    bare=serial()[1]
    for key in ['V','D']:
        control=[sy.sympify(t) for i,t in out[key].items() if i.startswith('1,1,')]
        for j in range(3):
            idx=','.join(map(str,[1,1,1-j]+[0]*9))
            kdx=','.join(map(str,[1-j]+bare['base'][1:]))
            assert sy.cancel(sy.sympify(out[key][idx])-sy.sympify(bare[key][kdx]))==0
        assert len(control)==3
    colors=reduce()
    data={}
    for idx,master,props in [('v022',A,[k,k,add(k,p),sub(k,b),l,sub(m,l),sub(m,k)]),
                             ('v023',C,[k,add(k,p),sub(k,b),l,sub(l,k),m,sub(m,k)])]:
        ds,base=basis(props+[m] if master==A else props)
        if master==A:base[ds.index(m)]=0
        row=dict(den=ds,base=base,colors={name:fmt(x.diff(master)) for name,x in colors.items()})
        for key in ['V','D']:
            row[key]={}
            for j in range(3):
                kdx=','.join(map(str,[1-j]+bare['base'][1:]))
                vdx=','.join(map(str,[base[0]-j]+base[1:]))
                row[key][vdx]=bare[key][kdx]
        data[idx]=['proper_'+str(master),row]
    (dest/'proper.json').write_text(json.dumps(data,indent=1)+'\n')
if __name__=='__main__':emit(Path.cwd())
