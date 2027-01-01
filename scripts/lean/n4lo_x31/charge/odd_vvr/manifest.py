"""Compact per-source routes and checksums without the full polynomial scratch."""
from pathlib import Path
from hashlib import sha256
import json,sys,gzip
work=Path(sys.argv[1])
read=lambda f:json.loads((work/f).read_text())
raw=read('odd.json')
fixed=read('odd/fixed.json')
assert len(raw)==len(fixed)==136
seen=set()
out=[]
targets={'FFf':set(),'FAf':set()}
for a,b in zip(raw,fixed):
    assert a['id']==b['id'] and a['colors']==b['colors'] and a['id'] not in seen
    seen.add(a['id'])
    row=dict(id=a['id'],tag=a['tag'],colors=a['colors'],source_den=a['den'],basis=b['basis'],family=b['fam'],mapped_den=b['den'])
    for label,item in (('source',a),('mapped',b)):
        row[label+'_sha256']=sha256(json.dumps(item['num'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    for c in a['colors']:targets[c].update(b['num'])
    out.append(row)
assert len(targets['FFf'])==1087 and len(targets['FAf'])==1668 and len(set.union(*targets.values()))==1946
with gzip.GzipFile(filename=str(work/'routes.json.gz'),mode='wb',mtime=0) as stream:
    stream.write(json.dumps(out,separators=(',',':')).encode()+b'\n')
