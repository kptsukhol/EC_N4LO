"""Project one exchange denominator group in CDR using the common gluon FORM writer."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from exchange.source import groups
from gluon.source import PILOT, run


def project(key):
    terms = Counter()
    records = {}
    for n,slots,weight,labels in [(2,[1],-1,'ablr'),(3,[0,1,2],1,'lmrs')]:
        traces,maps = groups(n,'123456',slots)
        records[str(n)] = [row for row in maps if row[-2]==key]
        assert sum(abs(v) for v in traces[key].values()) <= len(records[str(n)])
        rename = dict(zip(labels,'abch',strict=True))
        for term,coeff in traces[key].items():
            terms[tuple(rename.get(v,v) for v in term)] += weight*coeff
    if not terms:
        raise ValueError('No exchange terms for this key')
    with TemporaryDirectory() as tmp:
        return run(Path(tmp)/'trace',{key:terms}),records


if __name__=='__main__':
    assert __debug__
    result,records=project(PILOT)
    assert len(records['2'])==4 and not records['3']
    print(json.dumps(result))
