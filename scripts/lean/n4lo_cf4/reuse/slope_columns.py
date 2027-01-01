"""Collect distinct unshifted three-exchange groups, retaining all three colors."""
import json
from pathlib import Path
import sys
import sympy as sp
from all_chords import ROOT, canon
from slope_batch import WORK, MANIFEST, CONTROL, PRIMES, read, repeated_manifest, sha
from reconstruct import convolve, fmt, label, normalize, polynomial
from products import taylor

DATA=ROOT/'reuse'
SOURCE=DATA/'slope_source.json'
OUTPUT=DATA/'slope_columns.json'
COLORS=['CF^3','CF^2 CA','CF CA^2']
F4=Path(__file__).resolve().parents[2]/'soft_nnnlo_v1_integration/assemble.py'


def verify(name,folder,rec,manifest=None,*,primes=PRIMES):
    summary=sha(manifest or MANIFEST)
    assert rec['primes']==list(primes) and rec['shapes']==[name]
    exact={label(m,k):polynomial(a)/polynomial(b) for m,k,(a,b) in rec['terms']}
    assert len(exact)==len(rec['terms'])
    for p,digest in zip([*primes,CONTROL],[*rec['inputs'],None],strict=True):
        path,=[x for x in folder.glob(f'{p}_*_*.json') if not digest or sha(x)==digest]
        img=read(path)
        assert img['summary']==summary and list(img['sources'])==[name]
        assert img['p']==p
        d,n=img['d'],img['N']
        img['normalized']=normalize(img)
        if p==CONTROL:
            assert (d,n)==(734,1) and img==rec['control']
        expected={k:taylor(v,p,d,n) for k,v in exact.items()}
        actual={label(m,k):v for m,k,v in img['normalized']}
        assert len(actual)==len(img['normalized'])
        assert actual=={k:v for k,v in expected.items() if any(v)}
    series,depths=convolve(exact)
    assert {str(i+1):v for i,v in fmt(series,min(series)).items()}==rec['J_G']
    assert {str(k):v for k,v in depths.items()}==rec['depths']


def factor(depth):
    # Coefficients of epsilon F4'/F4 for the factored four-loop prefactor.
    log=[0]
    terms=[-sp.Rational(3,280)]
    for i in range(1,depth+1):
        gamma=3*((-1)**i+2-2**i)*sp.zeta(i) if i>1 else 0
        log.append(2+4*2**i+sp.Rational(2,5)**i+sp.Rational(2,7)**i+gamma)
        terms.append(sp.expand(sum(log[k]*terms[i-k] for k in range(1,i+1))/i))
    assert terms[:2]==[sp.Rational(-3,280),-sp.Rational(561,4900)]
    return terms


def build():
    src=read(SOURCE)
    routes=read(MANIFEST)
    assert routes['source_sha256']==sha(SOURCE)
    gids={g['name']:g['gid'] for g in routes['parents']}
    table=read(DATA/'all_chords.json')['algebra']['words']
    paths=[DATA/f for f in ['slope_zero.json','slope_one.json']]
    known={}
    for path in paths:
        groups=read(path)['groups']
        assert known.keys().isdisjoint(groups)
        known.update({k:(path.name,v) for k,v in groups.items()})
    result={}
    waiting={}
    sums=[{i:sp.S.Zero for i in range(-4,2)} for _ in COLORS]
    seen=set()
    count=0
    for name,marks in sorted(src['groups'].items()):
        members=[s for m in marks.values() for s in m['members']]
        assert sum(m['weight'] for m in marks.values())==len(members)==len(set(members))
        assert seen.isdisjoint(members)
        seen.update(members)
        colors=set()
        parents=sorted({s.split(':')[0] for s in members})
        assert len(members)==17*len(parents)
        for key in parents:
            edges=src['parents'][key]['chords']
            labels={i:j for j,pair in enumerate(edges) for i in pair}
            word=canon([labels[i] for i in sorted(labels)])
            v=table[word+'dd']
            assert v[0]=='1' and v[3:]==['0','0']
            colors.add(tuple(v[:3]))
        color,=colors
        entry=dict(ordered=len(members),parents=parents,color=list(color))
        base=WORK/'repeated'/name
        repeated=(base/'sums/0/result.json').is_file()
        if name in known and not repeated:
            origin,rec=known[name]
            assert sorted(rec['parents'])==parents and rec['color']==list(color)
            assert rec.get('placements',rec.get('ordered'))==len(members)
            entry['source']=origin
        else:
            if repeated:
                folder,manifest=base/'sums/0',repeated_manifest(base,name)
            elif name in gids:
                folder,manifest=WORK/f'sums/{gids[name]}',MANIFEST
            else:
                folder,manifest=WORK/name,None
            if not (folder/'result.json').exists():
                waiting[name]=entry
                continue
            rec=read(folder/'result.json')
            if manifest:
                verify(name,folder,rec,manifest)
                assert rec['control']['sources'][name]['placements']==len(members)
            else:
                assert rec['name']==name and rec['ordered']==len(members)
                assert rec['input_sha256']==src['input_sha256'][name]
            entry['reduction']=rec
        vals={int(i):sp.sympify(x['exact']) for i,x in rec['J_G'].items()}
        assert 1 in vals and all(-4<=i<=1 for i,x in vals.items() if x)
        for v,total in zip(color,sums,strict=True):
            for i in total:
                total[i]+=sp.Rational(v)*vals.get(i,0)
        count+=len(members)
        result[name]=entry
    assert len(seen)==1785 and count+sum(x['ordered'] for x in waiting.values())==len(seen)
    first=min(i for total in sums for i,x in total.items() if sp.expand(x))
    f=factor(max(1,1-first))
    def text(expr):
        return str(sp.expand(expr))
    out={}
    for key,total in zip(COLORS,sums,strict=True):
        bare={str(i):text(sum(total[i-j]*f[j] for j in range(i-first+1))) for i in range(first,2)}
        out[key]=dict(J_G={str(i):text(total[i]) for i in range(first,2)},F4_times_J_G=bare)
    return dict(scope='Bare three-exchange source only, Feynman gauge, P^2=mu^2=1. Includes only listed groups.',
                ordered=count,groups=result,pending=waiting,columns=out,
                inputs={p.name:sha(p) for p in [SOURCE,MANIFEST,*paths,DATA/'all_chords.json',F4]})


if __name__=='__main__':
    assert __debug__ and len(sys.argv)==1
    print(json.dumps(build(),separators=(',',':'),sort_keys=True))
