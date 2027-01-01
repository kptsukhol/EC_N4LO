"""Compact per-source routes and checksums without the full polynomial scratch."""
from pathlib import Path
from hashlib import sha256
import json,sys,gzip
work=Path(sys.argv[1])
read=lambda f:json.loads((work/f).read_text())
raw=read('odd.json')
fixed=read('odd/fixed.json')
assert len(raw)==len(fixed)==1240
seen=set()
out=[]
targets={c:set() for c in ('FFF','FFA','FAA')}
for a,b in zip(raw,fixed):
    assert a['id']==b['id'] and a['colors']==b['colors'] and a['id'] not in seen
    seen.add(a['id'])
    row=dict(id=a['id'],tag=a['tag'],colors=a['colors'],source_den=a['den'],basis=b['basis'],family=b['fam'],mapped_den=b['den'])
    for label,item in (('source',a),('mapped',b)):
        row[label+'_sha256']=sha256(json.dumps(item['num'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    for c in a['colors']:targets[c].update(b['num'])
    out.append(row)
assert [len(s) for s in targets.values()]==[5638,6423,5927] and len(set.union(*targets.values()))==6978
with gzip.GzipFile(filename=str(work/'routes.json.gz'),mode='wb',mtime=0) as stream:
    stream.write(json.dumps(out,separators=(',',':')).encode()+b'\n')
