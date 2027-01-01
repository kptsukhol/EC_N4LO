"""Extend just the two inverse moments required at one order beyond the RRR cut."""
import hashlib
import json
import lzma
from pathlib import Path
import subprocess
import sympy as sp
import sys

x31=Path(__file__).resolve().parents[4]/'n4lo_x31'
sys.path.insert(0,str(x31))
from tagged.build import source,read,safety,catalog,moment,strings
from tangent.__main__ import tagged,integrate


def extend(work):
    cut=json.loads((work/'cut.json').read_text())
    depths={i:cut['needed'][f'tag[{i}]'] for i in (77,83)}
    assert depths=={77:3,83:2} and set(cut['unresolved'])=={'tag[77]','tag[83]'}
    spec=work/'depths'
    spec.write_text(''.join(f'{k} {d}\n' for k,d in depths.items()))
    for j,(name,digest) in enumerate([
        ('values-4l.m','b3e4775cd13fc7844db27c012b15ad549dc165a5c6ad74e4c92efb49ded8ae48'),
        ('factored-values-4l.m','4b0d2227e7e18223943bcd886776796daf2455a2f8d63054f2923f45a063136c')]):
        with (source/name).open('rb') as data,(work/str(j)).open('wb') as out:
            assert hashlib.file_digest(data,'sha256').hexdigest()==digest
            data.seek(0)
            subprocess.run([source/'terms','4','1',str(j),spec],stdin=data,stdout=out,check=True)
    den=catalog.TAGGED.read_text().splitlines()
    bare,fac=read(work/'0'),read(work/'1')
    extra={}
    for i,depth in depths.items():
        assert next(bare)==next(fac)==(i,5,den[i-1].strip(' {},'))
        b,f=list(next(bare)),list(next(fac))
        assert safety(f)==tagged.table()[i]['shift']==0
        new=moment(b,f,depth,-1)
        assert {k:v.expand() for k,v in new.items() if k<depth}==tagged.values(i)
        # Check ordinary moments through the same new order independently.
        dx=moment(b,f,depth,0)
        _,cut,denom,_=next(r for r in catalog.tagged_rows() if r[0]==i)
        _,inv=next(catalog.frames(cut,denom))
        signature=catalog.signature(denom,inv)
        if i==77:
            assert signature==((0,1,0,1,0),(1,1,1,0,1))
            e=sp.Symbol('e')
            h=1-e
            ref=(5*h-1)*(5*h-2)*(4*h-1)/((2*h-1)*(3*h-1)*(h-1))
            poly=sp.series(ref,e,0,depth+1).removeO().expand()
            assert dx=={j:poly.coeff(e,j) for j in range(-1,depth+1)}
        else:
            assert 'RRRR[27]' in catalog.inclusive(5,signature)
            assert dx==catalog.values('RRRR[27]',depth)
        extra[i]=strings(new)
        print(i,extra[i][depth],flush=True)
        tagged.table()[i]=dict(tagged.table()[i],depth=depth,coeff=extra[i])
    assert next(bare,None) is next(fac,None) is None
    (work/'extra.json').write_text(json.dumps(extra,indent=2)+'\n')
    result=integrate(json.loads(lzma.decompress((work/'coefficients.json.xz').read_bytes())))
    assert not result['unresolved']
    (work/'complete.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    extend(Path(sys.argv[1]))
