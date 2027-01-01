"""Both scalar masters of the ABGCCBAJ vertex and their longitudinal integral."""
from reducible import *
d=s.Symbol('d')


def m4():
    return [(1-e,4),(3*e-2,1),(4-4*e,-1)]


def m6():
    return [(1-e,2),(2-2*e,-1),(3*e,1),(1-e,2),
            (1-2*e,1),(1-3*e,1),(2-3*e,-1),(2-4*e,-1)]


def integrated(args,prefactor,alpha,beta):
    c=1-e
    b=1-4*e
    measure=[(c,1),(b,1),(2*c+b,-1)]
    factors=4*(1-27*z2*e**2)*(2*c/(c+b)*alpha+2/(c+b-1)*beta)
    rat=s.cancel(factors.subs(d,4-2*e))
    lo=rat.as_leading_term(e).as_coeff_exponent(e)[1]
    part=normalized_gammas(measure+args,4,4)
    return (s.series(rat,e,0,4).removeO()*part*prefactor).expand()


def evaluate():
    src=json.loads((RESULTS/'n4lo_x40/vvvr30/ABGCCBAJ.json').read_text())
    result={}
    values=[]
    for stem,key,func,f in [
        ('M4','vp[0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0]',m4,1),
        ('M6','vp[0, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0]',m6,(1+6*z2*e**2-6*z3*e**3)/(2*e**2))]:
        a,b=[s.sympify(src[k][key]) for k in ('alpha','beta')]
        v=integrated(func(),f,a,b)
        result[stem]=coeffs(v)
        values.append(v)
    result['sum']=coeffs(sum(values))
    return result


if __name__=='__main__':
    print(json.dumps(evaluate(),indent=2))
