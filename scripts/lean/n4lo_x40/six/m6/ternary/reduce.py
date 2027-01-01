"""Lift homogeneous four-body averages to normalized five-body integrals."""
from collections import Counter
import json
from pathlib import Path
import sys

from prepare import six, partition
sys.path.insert(0,str(six/'near'))
from inclusive import collect, Sectors, fmpq_mpoly


def reduce(work):
    inputs=json.loads((work/'input.json').read_text())
    rows=json.loads((work/'scalar.json').read_text())
    assert len(rows)==7
    for key,num in rows.items():
        i=inputs[key][0]
        inner,= [child for child in partition(key)[-1][1] if len(child)==4]
        remap=str.maketrans(inner,'1234')
        factors=[s[1:].translate(remap) for s in key.split(',')[1:] if set(s[1:])<set(inner)]
        assert sorted(Counter(factors).values())==[1,1,2]
        f=fmpq_mpoly(num,Sectors(5).ctx)
        assert all(sum(e[:-1])==4 for e,v in f.terms())
        print(i,factors,flush=True)
        collect(work,'row'+str(i),{key:(factors,num)})


if __name__=='__main__':
    assert __debug__
    reduce(Path(sys.argv[1]))
