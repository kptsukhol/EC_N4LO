"""Re-expand individual scalar cuts and check source hashes and physical pole bounds."""
import json,lzma,sys
from pathlib import Path
from tangent.__main__ import integrate,encode
from catalog.collect import add
import sympy as sp
from four import grouped
from weight import evaluate,unpack,ROOT


def load(path):
    raw=path.read_bytes()
    return json.loads(lzma.decompress(raw) if path.suffix=='.xz' else raw)


def check(label, folder):
    rrr=ROOT/'charge/rrr'
    d=load(rrr/f'{label}.json.xz')
    five=integrate(d)
    assert json.loads(json.dumps(five))==load(rrr/f'{label}.json')
    f=load(folder/f'{label}.json.xz')
    coverage,_=grouped(label)
    assert coverage==f['coverage'],label
    four=evaluate(unpack(f['weights']),'VRR')
    assert json.loads(json.dumps(four))=={k:f[k] for k in four}
    for row in (five,four):
        assert not row['unresolved']
        e=row['evaluated_part']
        assert max(e)==1 and all(v=='0' for k,v in e.items() if k< -6)
    print(label,len(d['weights']),len(f['weights']),five['evaluated_part'].get(-6,'0'),four['evaluated_part'].get(-6,'0'),flush=True)


def planar(labels,folder):
    """Combine at generic d before looking up any scalar values."""
    rrr=ROOT/'charge/rrr'
    for cut,path,rows in [('RRR',rrr,(462,653)),('VRR',folder,(383,386,398,408))]:
        combined={}
        ordinary={}
        expected={}
        tags={f'tag[{i}]' for i in rows}
        for label,mult in zip(labels,(1,2,4),strict=True):
            data=load(path/f'{label}.json.xz')
            assert tags<=data['weights'].keys()
            for k,(p,q) in unpack(data['weights']).items():
                add(combined,k,p*mult,q)
            if cut=='RRR':
                assert not ordinary or ordinary==data['ordinary']
                ordinary=data['ordinary']
                data=load(path/f'{label}.json')
            for j,value in data['evaluated_part'].items():
                expected[int(j)]=expected.get(int(j),0)+mult*sp.sympify(value)
        assert tags.isdisjoint(combined), (labels,cut)
        direct=integrate(dict(weights=encode(combined),ordinary=ordinary)) if cut=='RRR' else evaluate(combined,cut)
        assert not direct['unresolved'] and max(direct['evaluated_part'])==1
        got=direct['evaluated_part']
        for j in expected.keys()|got.keys():
            assert sp.expand(expected.get(j,0)-sp.sympify(got.get(j,0)))==0,(cut,labels,j)
        print(labels,cut,len(combined),'weights, projected rows cancel at generic d',flush=True)


if __name__=='__main__':
    assert __debug__ and len(sys.argv)>=3
    for k in sys.argv[2:]:check(k,Path(sys.argv[1]))
    for prefix in ('','O'):
        labels=[prefix+c for c in ('FFF','FFA','FAA')]
        if set(labels)<=set(sys.argv[2:]):planar(labels,Path(sys.argv[1]))
