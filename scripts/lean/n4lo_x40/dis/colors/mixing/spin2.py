"""Coefficient of y=C_A/C_F in the spin-two DIS mixing data at f^0 after rescaling."""
import json
from pathlib import Path

from sympy import Matrix, Rational, S, eye, expand, symbols, sympify, zeros


HERE = Path(__file__).resolve().parent
DIS = HERE.parents[5]/'results/lean/n4lo_x40/dis'
eps, z3, z4, z5 = symbols('eps z3 z4 z5')
beta = Rational(11,3)   # [y] beta_0/C_F


def data():
    pure = json.loads((DIS/'mixing/mixing.json').read_text())
    aq, bg = ([sympify(v) for v in pure[key]] for key in ('A', 'B'))
    z, u = ([Matrix(m) for m in pure[key]] for key in ('Z', 'Zinv'))
    rho = [sympify(v) for v in pure['rho']]
    # arXiv:1707.08315 (B.1), N=2. Pure singlet terms have extra flavor.
    da = [S.Zero, Rational(376,27), -Rational(8528,243)-64*z3,
          Rational(238676,2187)+31040*z3/81-704*z4/3+1280*z5/3]
    # arXiv:1811.07879 (71)-(74), then arXiv:2111.15561 (8).
    # Restore n_f -> 2 f, dividing the first source by 2 for ln(mu^2).
    db = [S.Zero, -Rational(70,27), Rational(278,9)-208*z3/3,
          2*(-Rational(1153727,13122)+7108*z3/81-1136*z4/9+2000*z5/9)]

    # Differentiate the exact stationary column and ordered Z recurrence at y=0.
    dr = []
    for n in range(4):
        residual = da[n] + sum(db[j]*rho[n-j] for j in range(n+1))
        dr.append(expand(-(residual + sum(bg[j]*dr[n-j] for j in range(1,n+1)))/bg[0]))
    dz, du = [zeros(2)], [zeros(2)]
    for n in range(1,4):
        row = -(n-1)*beta*z[n-1]
        inv = zeros(2)
        for j in range(n):
            row += Matrix([[da[j],db[j]],[0,0]])*z[n-1-j]
            row += Matrix([[aq[j],bg[j]],[0,0]])*dz[n-1-j]
        dz.append((row/(n*eps)).expand())
        for j in range(1,n+1):
            inv -= dz[j]*u[n-j] + z[j]*du[n-j]
        du.append(inv.expand())

    # Direct polynomial identities through y^1, including the reverse product.
    x, y = symbols('x y')
    def series(base, delta):
        return sum((a+y*b)*x**j for j,(a,b) in enumerate(zip(base,delta,strict=True)))
    stationary = expand(series(aq,da)+series(bg,db)*series(rho,dr))
    for n in range(4):
        assert all(stationary.coeff(x,n).coeff(y,k) == 0 for k in (0,1))
        reverse = sum(((u[j]+y*du[j])*(z[n-j]+y*dz[n-j]) for j in range(n+1)),zeros(2))
        assert all(v.expand().coeff(y,k) == 0 for v in reverse-int(n==0)*eye(2) for k in (0,1))

    # Explicit operator poles from Tanaka (75), (76), columns q and g.
    published = [zeros(2), zeros(2),
                 Matrix([[-44/(9*eps**2)+188/(27*eps),22/(9*eps**2)-35/(27*eps)],[0,0]]),
                 Matrix([[-352/(27*eps**3)+5744/(243*eps**2)-16*(972*z3+533)/(729*eps),
                          2*(88/(27*eps**3)-26/(81*eps**2)+(417-936*z3)/(81*eps))],[0,0]])]
    assert all((a-b).expand() == zeros(2) for a,b in zip(dz,published,strict=True))
    return dict(A=da, B=db, rho=dr, Z=[m.tolist() for m in dz], Zinv=[m.tolist() for m in du])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    print(json.dumps(data(),indent=1,default=str))
