"""After the bare calculation, test Z_ns (D-L)/V against the evanescent tensor weight."""
import re
from compare import digest, e, s, normalize, polynomial

CF,CA,f,a=s.symbols('CF CA f a')
HASHES={
    'F_ns_bare_1':'3d3960cc1a8a17f11cc2971c32bdac2b5ab72851b6a85832d11f45608ab35ab0',
    'F_ns_bare_2':'ac0ff0c91cc0064d603f6d5a2633cda84c1a2701f0b9cbe0963e95c60235b4e9',
    'F_ns_bare_3':'52aceb258319e0860e7c02ff45bb10f48c4acba3e7acb8d3e36f6a1623612bfa',
    'Z_ns':'60615c6154ceadaa8afecaccf6d6a86bf461844ad91a8a48fbd80876b3151ee5',
    'Z_a':'47c2e6c44cbff15314875e8b24819c9aee19d8b90ea0d86fac4445e2c6e37faa',
}


def read(x):
    x=''.join(x.split()).replace('Zeta','zeta').replace('as','a').replace('eps','e').replace('Pi','pi')
    x=re.sub(r'Color\[([CFAnf*^0-9]+)\]',r'(\1)',x)
    x=re.sub(r'zeta\[(\d)\]',r'z\1',x)
    assert re.fullmatch(r'(?:[0-9()eaf+*/^\-]|CF|CA|nf|pi|z[2357])+',x)
    return normalize(s.sympify(x,locals={'nf':2*f,'e':e}))


def correction(path,cross):
    def get(name):
        p=path/(name+'.m')
        assert digest(p)==HASHES[name]
        raw=p.read_text()
        if name.startswith('F'):
            raw=raw.split('eps^'+str(8-2*int(name[-1]))+'*(')[0].strip().removesuffix('+')
        if name.startswith('Z'):
            raw=raw.split('as^3*(')[0].strip().removesuffix('+')
        return read(raw)

    l1,l2,l3=(get('F_ns_bare_'+str(i)) for i in (1,2,3))
    za=get('Z_a')
    zn=get('Z_ns')
    a1,a2=za.coeff(a),za.coeff(a,2)
    z1,z2=zn.coeff(a),zn.coeff(a,2)
    def trunc(x,lo,hi):
        t=x.expand()
        return sum(e**j*t.coeff(e,j) for j in range(lo,hi+1))
    v1,v2,d1,d2=[read(cross[k]) for k in ('V1','V2','D1','D2')]
    delta1=trunc(d1-l1,-2,5)
    assert delta1.coeff(e,1)==-2*CF/3 and trunc(delta1,-2,0)==0
    delta2=trunc(d2-l2,-4,3)
    assert trunc(delta2,-4,-2)==0
    # Compute the quotient recursively, multiplying by the renormalized vector denominator.
    num2=trunc(delta2+(a1+z1)*delta1,-2,3)
    ratio2=trunc(num2-v1*delta1,-2,3)
    assert trunc(ratio2,-2,0)==0
    # The direct D3 is added outside this function and only after the IBP sum.
    num3=-l3+(2*a1+z1)*delta2+(a2+z1*a1+z2)*delta1
    ratio3=num3-v1*ratio2-(v2+a1*v1)*delta1
    return trunc(ratio3,-6,1).expand()


def check(path,cross,totals,colors):
    remainder=correction(path,cross)
    hard={}
    for c in colors:
        extract=remainder.coeff(CF,c.count('F')).coeff(CA,c.count('A')).coeff(f,c.count('f'))
        ratio=(polynomial(totals[c+'_D'])+extract).expand()
        # w=(d-3)(d-4)/6 = -epsilon/3 + O(epsilon^2)
        h=-3*ratio.coeff(e,1)
        assert (ratio+e*h/3).expand()==0,(c,ratio)
        hard[c]=str(h.expand())
        print(c,'D through epsilon^0 verified, h =',hard[c],flush=True)
    return hard
