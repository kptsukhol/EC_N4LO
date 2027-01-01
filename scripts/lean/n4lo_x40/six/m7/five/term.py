"""Integrate the constant subtraction in the physical squared pair mass."""
from hashlib import sha256
from pathlib import Path
import json
import lzma
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[3].parent/'n4lo_x31'))
from constants import normalize,numeric


def integrate(work):
    table=json.loads(lzma.decompress((work/'coefficients.json.xz').read_bytes()))
    assert sha256((work/'rrr.json').read_bytes()).hexdigest()==table['sha256']
    cut=json.loads((work/'complete.json').read_text())
    assert not cut['unresolved'] and cut['needed'].keys()==table['weights'].keys()
    terms={int(i):normalize(s) for i,s in cut['evaluated_part'].items() if s!='0'}
    assert max(terms)==1
    e=sp.Symbol('e')
    D=sp.prod(2-2*e+j for j in range(4))
    degree=1-min(terms)
    # log of exp(gamma e) Gamma(1-e)/Gamma(2-2e).
    def log_derivative(i):
        return 2**i+((1-2**i)*sp.zeta(i) if i>1 else 0)
    scale=[sp.S.One]
    for m in range(1,degree+1):
        scale.append(sp.expand(sum(log_derivative(j)*scale[m-j] for j in range(1,m+1))/m))
    # The monomial integral is -1/e. Divide out the polynomial used to clear beta moments.
    den=sp.Poly(D,e)
    coeff=[]
    for i,c in enumerate(scale):
        coeff.append(sp.expand((-c-sum(den.nth(k)*coeff[i-k] for k in range(1,min(4,i)+1)))/den.nth(0)))
    with mp.workdps(42):
        eps=mp.mpf('-0.0001')
        exact=-mp.exp(mp.euler*eps)*mp.gamma(1-eps)/mp.gamma(2-2*eps)/mp.rf(2-2*eps,4)
        check=sum(mp.mpf(str(x.evalf(41)))*eps**j for j,x in enumerate(coeff))
        assert abs(check-exact)<200*abs(eps)**(degree+1)
    series={i:normalize(sum(x*terms.get(i+1-j,0) for j,x in enumerate(coeff)))
            for i in range(min(terms)-1,1)}
    decimals={k:mp.nstr(numeric(t,30),22) for k,t in series.items()}
    print(decimals)
    return dict(profile='constant in the squared pair mass on [0,1]',masters=len(table['weights']),
                B4={k:str(v) for k,v in series.items()},decimal=decimals)


if __name__=='__main__':
    assert __debug__
    work=Path(sys.argv[1])
    result=integrate(work)
    (work/'term.json').write_text(json.dumps(result,indent=2)+'\n')
