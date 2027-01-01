"""Four-body decay checks for both spectator bubble tags 99 and 100."""
from flint import acb, acb_poly, ctx
import mpmath as mp
import sympy as sp

from constants import numeric
import tagged


def beta(a,b):
    return a.gamma()*b.gamma()/(a+b).gamma()


def gauss(a,b,c):
    terms=[acb(1)]
    for j in range(192):
        terms.append(terms[-1]*(a+j)*(b+j)/((c+j)*(j+1)))
    return acb_poly(terms)


def half(v,left,right):
    # Continue the second Gauss function to z=0 before integrating to 1/2.
    a,b,c=right
    r=c-a-b
    common=gauss(*left)*gauss(-v,acb(1),acb(1))
    def moment(q,params):
        data=(common*gauss(*params)).truncate(193)
        return sum(data[j]*acb(2)**(-j)/(q+j) for j in range(193))*acb(2)**(-q)
    regular=beta(c-b,b)
    return (beta(b,r)*moment(1+v,(a,b,1-r))+
            beta(c-b,-r)*moment(1+v+r,(c-a,c-b,1+r)))/regular


def bubble(e):
    a=-e
    c=1+a
    F=(-a,2*c-1,3*c-1)
    G=(acb(1),2+3*a,2+5*a)
    norm=beta(2*a,2+3*a)/beta(2*c,2*c)*beta(c+a,c)/beta(c,c)**2*(3*c-1)/(2*c-1)
    return norm*(half(a,F,G)+half(a,G,F))


if __name__=='__main__':
    e=sp.Symbol('e')
    c=1-e
    exact=2*(3*c-1)*(4*c-1)/((2*c-1)*(3*c-2))
    assert exact.series(e,0,6).removeO().expand()==sum(v*e**j for j,v in tagged.values(100,5).items())
    ctx.dps=85
    mp.mp.dps=65
    points=[(acb(2*j+1)/64).exp_pi_i()/32 for j in range(32)]
    values=[bubble(z) for z in points]
    for j,v in tagged.values(99,3).items():
        total=sum(y/z**j for y,z in zip(values,points)).real/32
        delta=abs(mp.mpf(total.mid().str(65,radius=False))-numeric(v,65))
        print(j,mp.nstr(delta,5))
        assert delta<mp.mpf('1e-40')
