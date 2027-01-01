"""Solve the requested fourth-order colors together and compare the separate calculations."""
import json
import sys

from assemble import canon, read
from flavor import compute, DIS


def assemble(channels):
    shifts = read(DIS.parent/'shifts.json')['X40_minus_rho4']
    assert len(shifts) == 15
    if channels and (len(set(channels)) != len(channels) or set(channels)-shifts.keys()):
        raise ValueError('unknown or duplicate colors')
    colors = [k for k in shifts if not channels or k in channels]
    rows = read(DIS/'colors/lower/flavor.json')
    saved = {}
    for k in colors:
        base = {'FFFF': DIS, 'FFFA': DIS/'colors/adjoint'}.get(k, DIS/'colors/full'/k)
        source = read(base/'raw.json')
        if k in ('FFFF','FFFA'):
            source = {key: source[key] for key in ('4q','4g')}
        elif k in source:
            assert set(source) == {k}
            source = source[k]
        assert set(source) == {'4q','4g'}
        rows[k] = source
        data = read(base/'coefficient.json')
        assert data['poles_cancelled']
        if k == 'FFFF':
            x = data['X'][4]
            saved[k] = dict(CL=data['CL'][4], critical=x, X=x)
        elif k == 'FFFA':
            saved[k] = dict(data['detector']['4'], CL=data['CL'][4])
        elif k == 'QFA':
            saved[k] = data
        else:
            saved[k] = data['detector'][k]
    combined = compute(rows)
    assert combined['poles_cancelled'] and set(combined['detector']) == set(rows)
    out = {}
    for k in colors:
        v = combined['detector'][k]
        old = saved[k]
        pair = old['CL'][4] if k in ('FFAA','FAAA') else old['CL']
        assert v['order'] == 4 and len(pair) == len(v['CL']) == 2
        assert all(canon(a) == canon(b) for a,b in zip(v['CL'],pair)), (k,'CL')
        for name in ('critical','X'):
            assert canon(v[name]) == canon(old[name]), (k,name)
        assert canon(v['critical']) + canon(shifts[k]) == canon(v['X']), k
        assert 2*canon(v['energy']) == -canon(v['X']), k
        out[k] = dict(rho4=v['critical'], X40=v['X'], A4=v['energy'])
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    print(json.dumps(assemble(sys.argv[1:]), indent=1))
