"""Integrate ternary roots by matching their exact conditional polynomials."""
from pathlib import Path
import json
import sys
import mpmath as mp
import sympy as sp

six=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(six/'near'))
from combine import expand,d,h,values
from m6.source import partition,data

e=sp.Symbol('e')
m,s=map(sp.Function,['m','s'])


def parse(text):
    return sp.sympify(text.replace('[','(').replace(']',')').replace('^','**'),locals={'m':m,'s':s})


def read(path):
    return json.loads((data/path).read_text())


def coeffs(values):
    return sum(sp.sympify(x)*e**int(i) for i,x in values.items())


def reference():
    table={}
    for key,text in read('near/central.json').items():
        ab,bc=[x[1:] for x in key.split(',')[1:] if key.split(',').count(x)==1]
        table.setdefault((ab,bc),(key,parse(text)))
    assert len(table)==3
    return table


def common():
    a,b,c=m(6),m(56),m(60)
    w,y,z=s(1,6),s(1,56),s(6,56)
    axis=read('near/axis.json')
    pref=-8*(d-3)*(d-2)**3/(d-4)
    kernel=pref*(b*w**2+a*y**2-w*y*z)/(a*b**2)
    first=coeffs(axis['B4'])
    reg=mp.mpf(-4)
    hyp=(2-5*reg)/(2-3*reg)*mp.hyp3f2(1,-reg,2-3*reg,2-5*reg,3-3*reg,1)
    avg=float(sp.sympify(axis['phase_factor']).subs(d,12))*float(hyp)
    # A is the singleton 2, B the tag, C the four-body recoil.
    w,y,z=s(1,2),s(1,60),s(2,60)
    simple=w*(c*w-y*z)/c**3
    rf=sp.rf
    integral=sp.factor(-rf(4*h,-3)/rf(5*h,-3)*rf(3*h,-3)*h/rf(6*h,-2)
                       *rf(5*h-3,-1)/rf(6*h-2,-1))
    return {('123','1456'):(kernel,first,avg),
            ('12','13456'):(simple,integral,float(integral.subs(d,12)))}


def assemble(work):
    cross=read('cross/summary.json')
    ref=reference()
    axis=common()
    rows=read('m6/ternary/conditional.json')
    sample=read('m6/ternary/sample.json')
    assert len(rows)==15 and rows.keys()==sample['groups'].keys()
    r7=sp.Symbol('R7')
    finite=values('RRRR[7]',0)
    assert list(finite)==[0]
    R=finite[0].subs(sp.Symbol('z2'),sp.zeta(2))
    out={}
    for key,text in rows.items():
        pair=tuple(partition(key)[-1][-1])
        if pair in axis:
            base,num,avg=axis[pair]
            name='common '+','.join(pair)
        else:
            name,base=ref[pair]
            num=sum(e**(i-3)*v for i,v in enumerate(cross['crossings'][name]))
            avg=cross['d12'][name]
        ratio=sp.factor(sp.cancel(parse(text)/base))
        assert ratio.free_symbols<={d,r7} and not ratio.has(s,m)
        assert ratio.diff(r7,2)==0
        if pair==('12','13456'):
            _,ans=expand({'RRRR[1]':num*ratio.subs(r7,0),'RRRR[7]':num*ratio.diff(r7)})
            ans=coeffs(ans)
        else:
            assert sp.denom(ratio).subs(d,4)!=0
            assert sp.series(ratio.diff(r7).subs(d,4-2*e),e,0,3).removeO()==0
            ans=sp.series(num*ratio.subs({d:4-2*e,r7:R}),e,0,1).removeO().expand()
        assert sp.expand(ans*e**3).is_polynomial(e)
        mu=avg*float(ratio.subs({d:12,r7:sample['R7']['value']}))
        se=abs(avg*float(ratio.diff(r7).subs(d,12)))*sample['R7']['se']
        test=sample['groups'][key]
        assert abs(mu-test['raw'])<5*(test['raw_se']+se), (key,mu,test)
        out[key]=dict(ref=name,ratio=str(ratio),average12=mu,R7_se12=se,
                      B4={i:str(ans.coeff(e,i)) for i in range(-3,1)})
    total=sp.expand(sum(coeffs(row['B4']) for row in out.values()))
    result=dict(groups=out,B4=[float(total.coeff(e,i)) for i in range(-3,1)])
    print(result['B4'])
    (work/'integrated.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    assemble(Path(sys.argv[1]))
