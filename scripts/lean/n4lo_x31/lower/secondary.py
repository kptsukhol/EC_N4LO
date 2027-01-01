"""Construct both secondary tags of the distinct-flavor four-quark tree in RR01."""
from pathlib import Path
import json, os, sys
import sympy as s
tmp = Path(os.environ['X31_TMP'])
root = Path(__file__).resolve().parents[4]
lean = root/'scripts/lean'
sys.path.extend(str(lean/p) for p in ['nnnlo_detector_nf','soft_ca_cubic01','nnlo_detector_rr_analytic'])
from derive import S, a, b, d, t, u, v
from decode_cubic import decode
from orbit_map import canonical

e = s.Symbol('e')
# p3,p4,p1,p2 -> k1,k2,k3,k4. The antiquark tag is equal by exchange.
numer = s.Poly(s.cancel(S.subs(b,e-a-t)*u**2*v**2), e,t,u,v,a)
rows = {(1,1,1,1,1-i,2-j,2-k,2-l,-m):s.factor(2*c/(d-2))
        for (i,j,k,l,m),c in numer.terms()}
tab = decode(root/'results/lean/nnlo_detector_moments/ibp/tables/RR01.tables')[0]
missing = sorted(rows.keys()-tab.keys())
print('secondary',len(rows),'missing',len(missing))
if missing:
    (tmp/'nf.wl').write_text('{'+','.join('{801,{'+','.join(map(str,x))+'}}' for x in missing)+'}\n')
    new = decode(root/'results/lean/n4lo_x31/lower/nf.tables.txt')[0]
    for m in missing:
        tab[m] = new[m]
out={}
for nu,c in rows.items():
    for m,f in tab[nu]:
        assert m[:4]==(1,1,1,1)
        orb = canonical(1,m[4:])['orbit']
        out[orb]=s.cancel(out.get(orb,0)+c*s.sympify(f.replace('^','**')))
out={k:str(s.factor(v)) for k,v in out.items()}
print(out)
(tmp/'nf.json').write_text(json.dumps(out))
