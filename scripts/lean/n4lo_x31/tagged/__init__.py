"""Stripped four-loop moments at q²=1. Row numbering follows Zenodo 15079434."""
from functools import cache
import json
import lzma
from pathlib import Path

RESULTS=Path(__file__).resolve().parents[4]/'results/lean/n4lo_x31/tagged'


@cache
def table():
    with lzma.open(RESULTS/'moments.json.xz','rt') as f:
        return {int(i):entry for i,entry in json.load(f).items()}


def values(row, through=None, inclusive=None):
    """Return {epsilon power: SymPy expression} for ∫dx I_row(x)/x.

    For pending rows, inclusive(j, through) must give the same normalized
    coefficient dictionary for ∫dx x^j I_row(x), where j is nonnegative.
    """
    import sympy as sp
    entry=table()[row]
    if 'depth' not in entry:
        raise ValueError(f'row {row} has unresolved endpoint terms')
    depth=entry['depth']
    if through is None:
        through=depth
    if through>depth:
        raise ValueError(f'row {row} supplied only through epsilon^{depth}')
    shift=entry['shift']
    if shift and inclusive is None:
        raise ValueError(f'row {row} requires inclusive moments j=0..{shift-1}')
    y={int(i):sp.sympify(v) for i,v in entry['coeff'].items() if int(i)<=through}
    for j in range(shift):
        for i,v in inclusive(j,through).items():
            if i<=through:
                y[i]=y.get(i,0)+(-1)**j*sp.binomial(shift,j+1)*v
    return {i:v.expand() for i,v in y.items() if v!=0}


def dx(row, through=None):
    """Ordinary ∫dx I_row(x), if directly integrated or matched."""
    import sympy as sp
    e=table()[row]
    if 'dx' not in e or (through is not None and through>e['dx_depth']):
        raise ValueError(f'row {row} lacks dx at requested depth')
    return {int(j):sp.sympify(c) for j,c in e['dx'].items() if through is None or int(j)<=through}
