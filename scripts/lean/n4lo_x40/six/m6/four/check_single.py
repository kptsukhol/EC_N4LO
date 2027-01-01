"""Sample the central numerators before the single-pair angular and beta integrals.

Both values are normalized phase averages, without V6/(d-2).
"""
import json
from math import exp, lgamma
import re

import numpy as np

from single import data, groups, integral, rule


def log_beta(*shapes):
    # A singleton has zero mass and its coordinate is absent.
    return sum(lgamma(q) for q in shapes if q) - lgamma(sum(shapes))


def sample(program, masks, eps, rng, batches, size):
    A, B, C = masks
    a, b = A.bit_count()-1, C.bit_count()-1
    h = 1-eps
    # Importance sample the inverse masses and 1/t_A. Restore their
    # powers explicitly when weighting the original projected integrand.
    frac = (-(a+1)*eps, h, 1-(b+1)*eps)
    rad = (2*h, -a*eps, -b*eps, h, h)
    norm = exp(log_beta(*frac) - log_beta((1+a)*h, h, (1+b)*h)
               + log_beta(*rad) - log_beta(2*h, a*h, b*h, h, h))
    values = []
    for _ in range(batches):
        fa, fb, fc = rng.dirichlet(frac, size).T
        t = fa+fb
        radial = np.array([rng.gamma(q, size=size) if q else np.zeros(size) for q in rad])
        r, u, w, z, y = radial/radial.sum(axis=0)
        m = {A: fa*u, C: fc*w}
        ab = fb*u+t*z
        # Tag and the four outer propagators 1A, 1AB, 1C and AB.
        ds = r*(m[A]+fa*r)*(m[A]+ab+t*r)*(m[C]+fc*r)*(m[A]+ab)
        cosine = 2*rng.beta(h-.5, h-.5, size)-1
        cross = 2*np.sqrt(fa*fb*fc*z*y)*cosine
        avg = 0
        for c in (cross, -cross):
            ac = fc*u+fa*w+(fa*y+fb*fc*z+c)/t
            bc = fb*w+(fb*y+fa*fc*z-c)/t
            assert np.max(np.abs(r+ab+ac+bc+m[A]+m[C]-1)) < 2.e-14
            dot = {(1,A): fa*r, (1,B): fb*r, (1,C): fc*r, (A,B): ab,
                   tuple(sorted((A,C))): ac, tuple(sorted((B,C))): bc}
            f = eval(program, {'__builtins__': {}}, dict(s=dot, m=m, d=4-2*eps))
            avg += np.mean(norm*f*fa*m[A]**a*m[C]**b/ds)/2
        values.append(avg)
    return float(np.mean(values)), float(np.std(values, ddof=1)/np.sqrt(batches))


def check():
    eps, seed, batches, size = -.75, 112589, 120, 8192
    rng = np.random.default_rng(seed)
    work = data/'m6/four'
    rows = json.loads((work/'central.json').read_text())
    cases = json.loads((work/'single.json').read_text())
    assert [item['index'] for item in cases.values()] == [105, 180, 144]
    nodes, weights = (x.astype(float) for x in rule(128, 4))
    report = {}
    for key, item in cases.items():
        index = item['index']
        assert re.fullmatch(r'(?:s\[\d+, \d+\]|m\[\d+\]|[ d0-9*/^+()\-])+', rows[key])
        program = compile(rows[key].replace('^', '**'), '<central>', 'eval')
        mean, err = sample(program, groups[index], eps, rng, batches, size)
        a = groups[index][0].bit_count()-1
        ref = float(integral(a, eps, nodes, weights, bare=False))
        pull = (mean-ref)/err
        assert abs(pull) < 5, (index, mean, err, ref)
        report[key] = dict(index=index, sampled=mean, standard_error=err,
                           quadrature=ref, pull=pull)
    return dict(epsilon=eps, seed=seed, batches=batches, pairs_per_batch=size, groups=report)


if __name__ == '__main__':
    assert __debug__
    print(json.dumps(check(), indent=2))
