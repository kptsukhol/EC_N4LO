"""Export unpermuted Garland amplitudes and tag-specific CDR Gram matrices."""
from pathlib import Path
import sys
from sympy.printing.mathematica import mathematica_code
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'nnlo_detector_rv_moment'))
from source import coeffs, masters
from tensors import tensor, bilinear, ps, y, z

labels = ['A11', 'A12', 'A13', 'A22', 'A21', 'A23', 'B']
def gram(w):
    t = tensor(w)
    return [[bilinear(t[i], t[j]) for i in labels] for j in labels]

# Exchanged current tensors have an extra minus from charge conjugation.
def amplitude(h):
    exchange = {y:z, z:y, **dict(zip(masters, (masters[i] for i in [0,1,3,2,5,4,6])))}
    a = [h[key] for key in labels[:3]]
    return a + [-t.xreplace(exchange) for t in a] + [h['B'] + h['B'].xreplace(exchange)]

if __name__ == '__main__':
    h = coeffs()
    data = [[gram(w) for w in ps], [amplitude(h[c]) for c in ('invN','N')], masters]
    Path(sys.argv[1]).write_text(mathematica_code(data)+'\n')
