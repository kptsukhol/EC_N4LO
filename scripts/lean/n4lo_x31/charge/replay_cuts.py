"""Re-expand individual scalar cuts and check source hashes and physical pole bounds."""
import json,lzma,sys
from pathlib import Path
from tangent.__main__ import integrate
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


if __name__=='__main__':
    assert __debug__ and len(sys.argv)>=3
    for k in sys.argv[2:]:check(k,Path(sys.argv[1]))
