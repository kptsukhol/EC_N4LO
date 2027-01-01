"""Exact lower-order normalization for the pure C_F^3 energy moment.

Run with Python 3.9+ and no packages. All orders use a = alpha_s/(4*pi)
and the full d-dimensional Born rate. The new N3LO cut integrals are inputs.
See tasks/lean/N4LO_X31.md for definitions, references and scope.
"""
from fractions import Fraction as F


def assemble(l30, l31, z2, z3, z4, z5):
    """Accept numbers or symbolic objects. l30 and l31 are the two L3
    coefficients BEFORE rate division, after all pole checks and color stripping.
    """
    # Normalized discontinuity of the nonsinglet vacuum polarization.
    # Baikov et al. 1206.1284, Eqs. 3.2-3.4, after removing C_F^k.
    p0 = F(20, 9)
    p1 = F(55, 12) - 4*z3
    p2 = -F(143, 72) - F(37, 6)*z3 + 10*z5
    g0 = F(4, 3)
    r10, r20 = 3, -F(3, 2)
    r11 = (2*4*p1 - r10*p0)/g0
    r21 = (3*16*p2 - r20*p0)/g0

    # NNLO finite and epsilon terms from the two completed detector blocks.
    l10, l11 = 3, F(35, 2)
    rr0 = F(861, 2) - 108*z2 + 96*z3
    rv0 = -438 + 108*z2 - 96*z3
    rr1 = F(22148, 15) - 864*z2 - F(1208, 5)*z3 + 1032*z4
    rv1 = -1580 + 744*z2 + 216*z3 - 812*z4
    l20, l21 = rr0 + rv0, rr1 + rv1

    # Series division via L = ell * R, with L starting at order a.
    e20 = l20 - l10*r10
    e21 = l21 - l11*r10 - l10*r11
    e30 = l30 - e20*r10 - l10*r20
    e31 = l31 - e21*r10 - e20*r11 - l11*r20 - l10*r21
    return dict(R11=r11, R21=r21, X11=2*l10-3*l11, X21=2*e20-3*e21,
                ell30=e30, ell31=e31, X30=-3*e30, X31=2*e30-3*e31)


def check():
    # Up to epsilon^1 in this color all zeta dependences occur linearly
    # outside the supplied L3 coefficients. Evaluate each formal basis vector.
    names = ['1', 'zeta2', 'zeta3', 'zeta4', 'zeta5']
    offset = {}
    for i, name in enumerate(names):
        z2, z3, z4, z5 = [int(i == k) for k in range(1, 5)]
        # Finite validation only. Riembau and Son Eq. (10) uses alpha_s/(2*pi).
        ref30 = 8*(-F(541, 80) - F(358, 5)*z3 + 92*z5)
        a = assemble(ref30, 0, z2, z3, z4, z5)
        expected = dict(R11=F(45, 2)-24*z3, R21=-69-222*z3+360*z5,
                        X11=-F(93, 2), X21=F(3187, 5)+360*z2-F(696, 5)*z3-660*z4,
                        X30=F(3, 10)+F(8592, 5)*z3-2208*z5)
        for key, value in expected.items():
            if a[key] != value:
                raise ValueError(f'{key} failed at {name}')
        offset[name] = a['X31'] - (offset['1'] if i else 0)
        if assemble(ref30, 1, z2, z3, z4, z5)['X31'] != a['X31'] - 3:
            raise ValueError('Wrong L31 coefficient')
    print('PASS: lower-order normalization and finite benchmark only.')
    print('Using the finite benchmark, X31 = -3*L31 plus these coefficients:')
    for name, value in offset.items():
        print(f'{name:>6} {value}')


if __name__ == '__main__':
    check()
