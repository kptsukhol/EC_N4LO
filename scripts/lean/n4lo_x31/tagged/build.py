"""Rebuild stripped four-loop moments, with explicit residual inclusive targets."""
from collections import Counter, defaultdict
from functools import cache
import hashlib
import json
import lzma
from pathlib import Path
import subprocess
import sys
import tempfile

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import catalog
from tagged.audit import check
from tagged import RESULTS
from tagged.moments import integrate, project_zero, read, reduce_terms, safety, source
from tagged.soft import check_modes, soft


@cache
def monomial(s):
    return sp.prod(sp.Symbol(k) for k in s.split('*') if k!='1')


PROJECT={383,386,398,408,462,653}
REGULAR={42,50,82,101,104}
TRIANGLES={102,106,157}


def moment(bare, fac, end, power, shift=0, project=False):
    if project:
        assert power==-1
        terms,bad=project_zero(bare,fac,end,shift)
    else:
        terms,bad=integrate(bare,fac,end,power,shift)
    assert not reduce_terms(bad), 'unregulated residue'
    pieces=defaultdict(list)
    for (j,z),c in reduce_terms(terms).items():
        assert project or 'g' not in z, ('unreduced GPL', z)
        pieces[j].append(sp.Rational(str(c))*monomial(z))
    return {j:sp.Add(*v) for j,v in pieces.items()}


def strings(y):
    return {k:str(x) for k,x in sorted(y.items()) if x!=0}


def extend_dx(i,ordinary):
    """Add orders supplied by the independent inclusive reduction."""
    via=f'dx{i}.json'
    ref=json.loads((RESULTS.parent/'catalog'/via).read_text())['coeff']
    basis=reduce_terms({('z53',''):1})
    z53=sum(sp.Rational(str(v))*monomial(k) for (k,),v in basis.items())
    y={int(j):sp.sympify(c,locals={'z5_3':z53}).expand() for j,c in ref.items()}
    assert strings(ordinary)==strings({j:c for j,c in y.items() if j<=max(ordinary)})
    return via,y


def ordinary_depth(i,n,end):
    if i==26:
        return 3  # VA four-particle cut after the signed basis change
    return end if i in (54,425) else min(6-n,end)


def run(work):
    rows={i:(cut,den,tag) for i,cut,den,tag in catalog.tagged_rows()}
    depth={i:6-len(cut) for i,(cut,_,_) in rows.items()}
    depth.update({int(i):int(d) for i,d in map(str.split,Path(__file__).with_name('depths.txt').read_text().splitlines())})
    spec=work/'depths'
    for j,(name,digest) in enumerate([
        ('values-4l.m','b3e4775cd13fc7844db27c012b15ad549dc165a5c6ad74e4c92efb49ded8ae48'),
        ('factored-values-4l.m','4b0d2227e7e18223943bcd886776796daf2455a2f8d63054f2923f45a063136c')
    ]):
        # See the README for endpoint bounds and the independent soft modes.
        spec.write_text(''.join(f'{i} {d-j*(i in REGULAR or i in TRIANGLES)}\n' for i,d in depth.items()))
        with (source/name).open('rb') as data,(work/str(j)).open('wb') as out:
            if hashlib.file_digest(data,'sha256').hexdigest()!=digest:
                raise ValueError(name)
            data.seek(0)
            subprocess.run([source/'terms','4','1',str(j),spec],stdin=data,stdout=out,check=True)
    denominators=catalog.TAGGED.read_text().splitlines()
    bare,fac=read(work/'0'),read(work/'1')
    entries={}
    projected={}
    dx={}
    tagged={}
    for a in bare:
        assert a==next(fac)
        i,n,d=a
        assert d==denominators[i-1].strip(' {},') and n==len(rows[i][0])
        b,f=list(next(bare)),list(next(fac))
        k=safety(f)
        if i in PROJECT:
            assert k is None
            k=2 if i in (398,408,462) else 1
            projected[i]=(b,f)
        if k is None:
            entries[i]={'n':n,'reason':'unregulated'}
            continue
        end=depth[i]
        if i in REGULAR:
            assert k==0 and moment([],f,end-1,-1)=={}
            f=[]
        if i in TRIANGLES:
            assert k==0 and end==5
            check_modes(i,f)
            tagged[i]=moment(b,[],end,-1)
            for m in (3,4):
                for j,c in soft(i,m).items():
                    tagged[i][j-1]=(tagged[i].get(j-1,0)-c/m).expand()
        else:
            tagged[i]=moment(b,f,end,-1,k,i in PROJECT)
        if not k:
            dx[i]=moment(b,f,ordinary_depth(i,n,end),0)
        entries[i]={'n':n,'depth':end,'shift':k,'via':None}
        if i in PROJECT:
            entries[i]['projected']=True
    assert next(fac,None) is None and rows.keys()==entries.keys()
    checks=0
    for i,(cut,den,tag) in rows.items():
        e=entries[i]
        n=len(cut)
        _,inv=next(catalog.frames(cut,den))
        ds=catalog.signature(den,inv)
        ids=catalog.inclusive(n,ds)
        via=None
        dx_end=ordinary_depth(i,n,depth[i])
        if i==398:
            via='dx398.json'
            ref=json.loads((RESULTS.parent/'catalog'/via).read_text())
            ordinary={int(j):sp.sympify(c) for j,c in ref['coeff'].items()}
        elif ids:
            via=min(ids)
            ordinary=catalog.values(via,dx_end)
        else:
            aliases=sorted(j for j in catalog.match(n,ds) if j in dx and depth[j]>=dx_end)
            if aliases:
                via=aliases[0]
                ordinary={j:c for j,c in dx[via].items() if j<=dx_end}
        if via is not None:
            if i in dx:
                assert strings(dx[i])==strings(ordinary), (i,via)
                checks+=int(bool(ids))
            if i in PROJECT and (n==4 or i==462):
                path=f'catalog/x{i}.json' if n==4 else 'tangent/462.json'
                ref=json.loads((RESULTS.parent/path).read_text())
                x1={int(j):sp.sympify(c) for j,c in ref['coeff' if n==4 else 'x1'].items()}
                assert max(x1)==dx_end
                check(i,*projected[i],dx_end,ordinary,x1)
                if e['shift']==2:
                    for j in ordinary.keys() | x1.keys():
                        tagged[i][j]=tagged[i].get(j,0)+ordinary.get(j,0)-x1.get(j,0)
                    e.update(shift=1,x1=path)
            if e.get('shift')==1:
                for j,c in ordinary.items():
                    tagged[i][j]=tagged[i].get(j,0)+c
                e.update(shift=0,via=via)
            if i in (54,125,363,425):
                dx_via,ordinary=extend_dx(i,ordinary)
                e.update(dx_via=dx_via)
                dx_end=max(ordinary)
            e.update(dx=strings(ordinary),dx_depth=dx_end)
            if i==653:
                check(i,*projected[i],dx_end,ordinary)
        if i in tagged:
            e['coeff']=strings(tagged[i])
    assert checks==152, checks
    print('Matched inclusive references',checks)
    print('Coverage by (cut multiplicity, shift)',Counter((e['n'],e.get('shift')) for e in entries.values()))
    out=RESULTS/'moments.json.xz'
    data=lzma.compress(json.dumps(entries,separators=(',',':')).encode())
    out.with_suffix('.new').write_bytes(data)
    out.with_suffix('.new').replace(out)


if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=source) as work:
        run(Path(work))
