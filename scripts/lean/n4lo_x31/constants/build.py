"""Extract exact Nikhef substitutions for the residual GPL words."""
from pathlib import Path
import sys, re, json
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tagged.moments import endpoint
from constants import RESULTS

words = {'ccccdccd'}  # zeta(5,3)
for src in (RESULTS/'vvstar/series.wl', RESULTS/'vvr_integration/series.wl',
            *RESULTS.glob('vvr_color_integration/*/series.wl')):
    for match in re.findall(r'H\[([0-9,\s-]+)\]',src.read_text()):
        words.add(''.join(chr(99+int(i)) for i in match.split(',')))
rules = {}
for w in sorted(words):
    assert w[0]!='d' and w[-1]!='c' and set(w)<=set('bcd')
    rules[w] = str(sum(sp.Rational(str(c))*sp.prod(map(sp.Symbol,mon))
                       for mon,c in endpoint(w)))
print(json.dumps(rules,indent=2))
