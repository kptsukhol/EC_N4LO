"""Check polarization rows by analytic gamma integration, independent of IBP."""
from compare import *


def check(weights):
    tri=lambda a:[(a+e,1),(1-e-a,2),(2-2*e-a,-1)]
    exprs={}
    d=4-2*e
    u=s.Integer(1)
    for k,args in [('v022',Gargs(u,u)+Gargs(u,e)),('v023',Gargs(u,u)*2)]:
        for kind,num in [('V',[-2,d-8,-2]),('D',[-2,(d*d-14*d+32)/(d-2),2*(d-6)*(d-3)/(d-2)])]:
            t=sum(normalized_gammas(args+tri(1+2*e-j),3,3)*v for j,v in enumerate(num))
            for color,src in weights[k][1]['colors'].items():
                c=s.sympify(src).subs(s.Symbol('d'),d)
                assert c.as_leading_term(e).as_coeff_exponent(e)[1]>=-2
                val=normalize(s.series(t*c,e,0,2).removeO())
                key=color+'_'+kind
                exprs[key]=exprs.get(key,s.S.Zero)+val
    return {k:v.expand() for k,v in exprs.items()}


if __name__=='__main__':
    assert __debug__
    ref=check(json.loads(Path(sys.argv[1]).read_text()))
    for k,row in json.loads(Path(sys.argv[2]).read_text())['totals'].items():
        diff=(ref.pop(k)-polynomial(row)).expand()
        assert not diff,(k,diff)
    assert not ref
    print('both polarization terms agree through epsilon^1')
