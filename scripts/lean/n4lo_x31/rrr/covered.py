"""Apply nested averages to every compatible group of the RRR sector file."""
from pathlib import Path
import json
import re
import subprocess
import sys
import tempfile
from nested import KERNEL, averages, orientation


def name(v):
    if len(v)!=5 or set(v)-{0,1}:
        raise ValueError(v)
    return ''.join(str(i) for i,k in enumerate(v,1) if k) or 'x1'


def calculate(sectors,star=False):
    rows=[]
    groups={}
    for idx,group in enumerate(sectors):
        den=dict(zip(map(name,group['den']),group['pow'],strict=True))
        shape=orientation(den.items())
        if not shape or bool(shape[1])!=star:
            continue
        weights=[]
        for powers,coeff in group['terms']:
            row=den.copy()
            for s,k in zip(map(name,group['extra']),powers,strict=True):
                assert s not in row
                if k:
                    row[s]=-k
            assert all(p.isdigit() and re.fullmatch(r'-?[0-9]+(?:/[0-9]+)?',v)
                       for p,v in coeff.items())
            weights.append([len(rows)+1,coeff])
            rows.append(row)
        groups[str(idx)]=weights
    print(len(groups),'groups,',len(rows),'terms',file=sys.stderr)
    vals=averages(rows)
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        (p/'weights.json').write_text(json.dumps([groups,vals]))
        (p/'sum.wls').write_text('''
{groups,vals}=Import["weights.json","RawJSON"];
vals=ToExpression/@vals;
poly[c_]:=Total[KeyValueMap[ToExpression[#2]d^ToExpression[#1]&,c]];
group[terms_]:=ToString[Factor[Total[(vals[[First[#]]] poly[Last[#]])& /@ terms]],InputForm];
Export["sums.json",group/@groups,"RawJSON"];
''')
        subprocess.run([KERNEL,'-noprompt','-script','sum.wls'],cwd=p,check=True,stdout=sys.stderr)
        result=json.loads((p/'sums.json').read_text())
        assert result.keys()==groups.keys()
        return result


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--star'])
    print(json.dumps(calculate(json.load(sys.stdin),bool(sys.argv[1:])),indent=2))
