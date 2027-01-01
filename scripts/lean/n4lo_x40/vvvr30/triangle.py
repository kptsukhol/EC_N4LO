"""One exchanged photon across G with both adjacent internal lines dressed."""
from reducible import *
import tempfile,subprocess

d,u,v,w=s.symbols('d u v w')


def project():
    with tempfile.TemporaryDirectory() as tmp:
        out=subprocess.run([FORM,'-q',str(Path(__file__).with_name('triangle.frm').resolve())],
                           cwd=tmp,text=True,stdout=subprocess.PIPE,check=True).stdout
    t,b=[s.sympify(''.join(i.split())).subs(u,0) for i in re.findall(r'=([^;]+);',out)]
    assert s.cancel(t/(2*(2-d))-(d-6)*v+2*v**2-2*w*(1+v))==0
    assert s.cancel(b/2-(d-2)*(v+v**2-v*w))==0


def factors(i,j):
    den=2-(2+i+j)*e
    vv=-(1-(1+i)*e)/den
    vw=-j*e/den
    only_w=-s.Rational(j,1+i)
    return d-6-2*vv+2*(only_w+vw),(d-2)*(1+vv-vw)


def checks(vertex):
    a3,a4=s.symbols('a3 a4')
    for i,name,bub in [(1,'ABBGAJ',a4),(0,'AGBBAJ',-(2-3*e)/e*a3)]:
        data=vertex['transverse_and_ward_traces'][name]
        T,W=[s.sympify(data[k]) for k in ('T','W')]
        alpha,beta=factors(i,1-i)
        for lhs,rhs in [(T/(2*(2-d)),alpha),(W/2,beta)]:
            assert s.cancel((lhs-rhs*(2-d)*bub/2).subs(d,4-2*e))==0


def phase(i,j,glu):
    n=1+i+j
    assert n==3
    a,b=1-e,1-4*e
    measure=[(a,1),(b,1),(2*a+b,-1)]
    g0=[(1+e,1),(1-e,2),(2-2*e,-1)]
    triangle=[(1+3*e,1),(1-3*e,1),(1-(1+i)*e,1),(1+j*e,-1),(2-4*e,-1)]
    fac=normalized_gammas(measure+2*g0+triangle,4,3)
    alpha,beta=factors(i,j)
    num=beta*2/(a+b-1) if glu else alpha*2*a/(a+b)
    pref=s.series(4*(1-27*z2*e**2)*num.subs(d,4-2*e),e,0,4).removeO()
    return (fac*pref).expand()/(3*e)


def process():
    project()
    prop=json.loads((RESULTS/'n4lo_cf4/propagator/dressing.json').read_text())
    vertex=json.loads((RESULTS/'n4lo_x31/vvr/vertex.json').read_text())
    checks(vertex)
    line=[1]+[polynomial(prop['series'][str(n)]) for n in (1,2)]
    pairs=[[''],['BB'],['BBCC','BCBC','BCCB']]
    seen=set(sum(groups(prop,vertex).values(),[]))
    result={}
    total=0
    for i in (0,1,2):
        j=2-i
        selected=[]
        for left in pairs[i]:
            for right in pairs[j]:
                word=norm_words('A'+left+'G'+right.lower()+'AJ')
                selected.extend([word,norm_words(word[::-1])])
        assert not seen.intersection(selected)
        assert set(selected)<=all_words()
        seen.update(selected)
        val=line[i]*line[j]*(phase(i,j,True)+phase(i,j,False))
        result[str(i)+str(j)]=dict(words=selected,value=coeffs(val))
        total+=val
    assert len(seen)==62
    result['sum']=coeffs(total)
    return result


if __name__=='__main__':
    print(json.dumps(process(),indent=2))
