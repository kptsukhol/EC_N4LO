"""N=2 DIS coefficient of a^4 d_F^{abcd} d_A^{abcd}/N_F, both targets."""
import json
from pathlib import Path
import sys

import sympy as s
from assemble import bare, canon, ep, read
from spin2 import DIS, z3, z5


def assemble(raw):
    if set(raw) != {'4q', '4g'} or any('lab' in v for v in raw.values()):
        raise ValueError('expected only fourth-order longitudinal 4q and 4g')
    longitudinal, _ = bare(raw, 4, 4, 3)
    q, g = longitudinal[4]
    for target, value in zip('qg', (q, g)):
        if value.has(ep):
            raise ValueError(('uncancelled QFA poles', target, value-value.coeff(ep, 0)))

    # arXiv:1707.08315 (B.1), arXiv:2111.15561 (8). The gluon color
    # factor (C_F/f) n_f d_FA/N_A already equals d_FA/N_F.
    a4 = (-736+1984*z3+5120*z5)/9
    b4 = (368-992*z3-2560*z5)/9
    pure = read(DIS/'mixing/mixing.json')
    rho0 = -canon(pure['A'][0])/canon(pure['B'][0])
    rho3 = canon(-(a4+rho0*b4)/canon(pure['B'][0]))
    assert rho0 == 2 and rho3 == 0
    clt = canon(q+rho0*g)
    x = canon(-9*clt/4)
    return dict(CL=[q,g], CLT=clt, rho3=rho3, critical=x, X=x,
                energy=canon(-x/2), poles_cancelled=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    if len(sys.argv) == 1:
        raw = {'4q':'120', '4g':'-360'}
        result = assemble(raw)
        assert result['CL'] == [1,3] and result['CLT'] == 7
        assert result['X'] == -s.Rational(63,4) and result['energy'] == s.Rational(63,8)
        for field in raw:
            try:
                assemble({**raw, field:raw[field]+'+1/ep'})
            except ValueError as exc:
                assert exc.args[0][:2] == ('uncancelled QFA poles',field[1])
            else:
                raise AssertionError('perturbed pole survived')
        print('QFA mixing, projectors and separate pole checks passed.')
    else:
        path, = sys.argv[1:]
        print(json.dumps(assemble(read(Path(path))),indent=1,default=str))
