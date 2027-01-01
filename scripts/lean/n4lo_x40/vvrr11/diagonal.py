"""Extract the same-tree internal self-energy pairs, keeping all four tags."""
from pathlib import Path
from collections import Counter
import gzip,json,sys

w=Path(sys.argv[1])
with gzip.open(w/'G/routing.json.gz') as f: routes=json.load(f)
with gzip.open(w/'G/projected.json.gz') as f: projected=json.load(f)
subset=Counter()
for row in routes:
    _,left,right,tag=row['id'].split('.')
    if 'cC' in left and 'cC' in right and left.replace('cC','')==right.replace('cC',''):
        subset[row['group']]+=1
assert sum(subset.values())==96
assert sum(1 for row in routes if row['group'] in subset)==96
data=[dict(index=i,n=subset[i],**projected[i]) for i in sorted(subset)]
assert len(data)==16
(w/'diagonal.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
