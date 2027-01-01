"""Convert the spectator-corrected four-loop G series to bare MSbar DIS rows."""
import re

import sympy as sp


EP = sp.Symbol('ep')
ZETA = {f'z{k}': sp.zeta(k) for k in range(2, 10)}


def restore(result, divisor=1):
    """Use J_G after slope_batch.finish's +1 shift. No JTJ projector prefactor."""
    rows = {int(k): v['exact'] for k, v in result['J_G'].items() if int(k) <= 0}
    if not rows or set(rows) != set(range(min(rows), 1)):
        raise ValueError('incomplete four-loop G series')
    # Logarithmic derivative of [exp(gamma_E ep) Gamma(1+ep) Gamma(1-ep)^2
    # / Gamma(2-2ep)]^4. The rational 1/(1-2ep)^4 is included here.
    log = [0, 8] + [4*(2**k + ((-1)**k + 2 - 2**k)*sp.zeta(k)) for k in range(2, 5)]
    factor = [sp.S.One]
    for n in range(1, 5):
        factor.append(sum(log[k]*factor[n-k] for k in range(1, n+1))/n)
    series = sp.S.Zero
    for power, value in rows.items():
        if not re.fullmatch(r'(?:pi|zeta\([3579]\)|[0-9 +*/()-])+', value):
            raise ValueError(f'unsupported G coefficient {value}')
        coeff = sp.sympify(value)
        if power < -4 and coeff != 0:
            raise ValueError('pole beyond four loops')
        series += coeff*sum(f*EP**(power+j) for j, f in enumerate(factor[:1-power]))
    symbols = {sp.zeta(k): sp.Symbol(f'z{k}') for k in (3, 5, 7, 9)}
    for k in (2, 4, 6, 8):
        symbols[sp.pi**k] = sp.Symbol(f'z{k}')*sp.pi**k/sp.zeta(k)
    assert type(divisor) is int and divisor > 0
    raw = str(sp.expand(series/divisor).xreplace(symbols)).replace('**', '^').replace(' ', '')
    if not re.fullmatch(r'(?:ep|z[2-9]|[0-9+*/^()-])+', raw):
        raise ValueError(f'unsupported MSbar series {raw}')
    return raw


def compare(actual, expected):
    """Compare all powers including the poles, identifying even zeta products."""
    def parse(text):
        text = re.sub(r'[\s\\]+', '', text)
        if not re.fullmatch(r'(?:ep|z[2-9]|[0-9+*/^()-])+', text):
            raise ValueError('expected a four-loop FORCER expression')
        return sp.sympify(text, locals=ZETA)

    diff = sp.expand(parse(actual) - parse(expected))
    if diff != 0:
        raise ValueError(f'MSbar difference from FORCER {diff}')
    return True


if __name__ == '__main__':
    import json
    from pathlib import Path

    # Four independent unit bubbles have J_G = ep^-4 exactly.
    units = Path(__file__).resolve().parents[5]/'results/lean/n4lo_x40/dis/forcer/units.json'
    bubbles = {str(i): {'exact': str(int(i == -4))} for i in range(-4, 1)}
    compare(restore({'J_G': bubbles}), json.loads(units.read_text())['msbar_depth4']['B4'])
