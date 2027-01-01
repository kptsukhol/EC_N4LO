"""Check integer DIS routings, FORCER unit normalizations and optionally each topology."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from backend import FORM, FORCER, comb, neg, pn, route, run, templates, unit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from forward import base


def census():
    # Reconstruct each original denominator vector in the independent coordinates
    # of the FORCER incidence graph, starting solely from the signed k_i aliases.
    graphs={vx:out for rows in templates().values() for _,out,_,vx,_ in rows}
    totals={}
    pilots={}
    for L in range(1,5):
        for target in ('q','g'):
            counts=Counter()
            for j,seq,edges,photons in base(L,target):
                vectors=list(dict.fromkeys(edges))+photons
                r=route(vectors)
                coords={}
                for i,v in enumerate(graphs[r.vx]):
                    coords[pn(i)]=v
                    coords['-'+pn(i)]=neg(v)
                basis=[coords['Q'],*(coords[v] for v in r.loops)]
                assert [comb(row,basis) for row in vectors]==[coords[v] for v in r.p]
                counts[r.topology]+=1
                pilots.setdefault(r.topology,r.term())
            totals[str(L)+target]=dict(graphs=sum(counts.values()),topologies=len(counts))
    assert len(pilots)==77
    return totals,pilots


def units(work):
    exprs={}
    for L in range(1,5):
        q=unit(0,L+1)
        vectors=[]
        for i in range(1,L+1):
            k=unit(i,L+1)
            vectors.extend([k,tuple(a+b for a,b in zip(q,k))])
        exprs['B'+str(L)]=route(vectors).term()
    b=route([[0,1],[1,1]])
    exprs.update(sign=b.term('2*Q.k1+1'),
                 raised=b.term('1',[2,1])+'+'+b.term('1-2*ep'),
                 pinch=b.term('Q.k1',[0,1]),
                 projector=b.term('lab*d'))
    exprs['ladder']=route([[0,1,0],[0,0,1],[1,1,0],[1,0,1],[0,1,-1]]).term()
    # nphotons=1 and v1=-Q. The fermion v2 momentum equals the photon momentum.
    # Compensate the repeated pole with a v2.v2 dot. The full integral is zero by reflection.
    exprs['trace']=route([[-1,0],[0,1],[1,1],[0,1]]).trace(
        'z1*z2*z3*v2.v2*(1-2*v1.v2)',1)
    # k1 is not a propagator here. 2Q.(k1+Q) has expectation -1 in the bubble.
    exprs['shift']=route([[1,1],[2,1]]).term('2*Q.k1+3')
    ans=run(work,exprs)
    for name in ('sign','raised','pinch','trace','shift'):
        assert ans[name]=='0',(name,ans[name])

    # Independent series from e^(gamma_E ep) Gamma(1+ep) Gamma(1-ep)^2 /
    # (ep (1-2ep) Gamma(1-2ep)), expanded formally through relative order four.
    lines=['Off Statistics;','S ep,z2,z3,z4,z5,lab;']
    expected='(1+2*ep+4*ep^2+8*ep^3+16*ep^4)*(1-z2/2*ep^2-7*z3/3*ep^3+(z2^2/8-13*z4/4)*ep^4)'
    for L in range(1,5):
        lines.append(f'L C{L}=({ans["B"+str(L)]})*ep^{L}-({expected})^{L};')
    lines.append(f'L Cp=ep*(({ans["projector"]})-lab*(4-2*ep)*({ans["B1"]}));')
    lines.append(f'L Ct=({ans["ladder"]})-6*z3;')
    lines.extend(['if (count(ep,1)>4) Discard;','.sort','Skip;','NSkip Ct;','if (count(ep,1)>0) Discard;','.sort'])
    for tag in ('1','2','3','4','p','t'):
        lines.extend([f'#if termsin(C{tag}) != 0',f'#message Error in C{tag}','#terminate','#endif'])
    lines.append('.end')
    (work/'verify.frm').write_text('\n'.join(lines)+'\n')
    subprocess.run([FORM,'-q','verify.frm'],cwd=work,check=True)
    return ans


def verify(work,full):
    totals,pilots=census()
    ans=units(work/'units')
    report=dict(loops=totals,msbar_depth4=ans,notation_sha256=sha256((FORCER/'forcer/notation.h').read_bytes()).hexdigest())
    (work/'units.json').write_text(json.dumps(report,indent=2)+'\n')
    if full:
        results=run(work/'topologies',pilots)
        assert all(x!='0' for x in results.values())
        (work/'topologies.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    verify(args.work,args.full)
