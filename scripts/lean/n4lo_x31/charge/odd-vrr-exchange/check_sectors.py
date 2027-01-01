"""Check CF(CF-CA/2) factor after all sector descents, by rational coefficient."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json,sys
from pathlib import Path

def verify(folder):
    report=json.loads((folder/'report.json').read_bytes())
    coeff=Counter()
    coverage=Counter()
    for c,w in [('FFF',1),('FFA',2),('FAA',4)]:
        raw=(folder/('O'+c+'.json')).read_bytes()
        assert sha256(raw).hexdigest()==report[c]['sha256']
        rows=json.loads(raw)
        assert len(rows)==report[c]['sectors']
        seen=set()
        for row in rows:
            den=tuple(map(tuple,row['den']))
            extra=tuple(map(tuple,row['extra']))
            assert len(den)+len(extra)==10 and len(den)==len(row['pow'])
            for other,poly in row['terms']:
                assert len(extra)==len(other)
                key=(den,extra,tuple(row['pow']),tuple(other))
                assert key not in seen
                seen.add(key)
                for i,v in poly.items():
                    coeff[key,int(i)]+=w*Fraction(v)
        coverage.update(seen)
        assert len(seen)==report[c]['targets']
    assert not any(coeff.values())
    return dict(unique_targets=len(coverage),powers_checked=len(coeff),color_multiplicity=dict(Counter(coverage.values())))

if __name__=='__main__':
    assert __debug__
    print(json.dumps(verify(Path(sys.argv[1])),indent=1))
