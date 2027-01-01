"""Require complete diagram coverage and compare all overlapping evaluations."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from batch import jobs


def collect(root,order,weighted=None):
    out={}
    raw={}
    pending=dict(weighted or {})
    for n in range(1,order+1):
        for t in 'qg':
            key=f'{n}{t}'
            table=jobs(key)
            total=0
            overlap=0
            for name,rows in sorted(table.items()):
                checks=[json.loads(p.read_text()) for directory in ('direct','fast')
                        if (p:=root/directory/key/(name+'.json')).exists()]
                if len(checks)>1:
                    assert checks[1]==checks[0],(key,name)
                family=key+'/'+name
                if family in pending:
                    from weighted.restore import compare
                    extra=pending.pop(family)
                    assert n==4 and extra['ids']==[row[0] for row in rows]
                    assert extra['source']==sha256(json.dumps(rows).encode()).hexdigest()
                    if checks:
                        compare(extra['raw'],checks[0]['raw'])
                    checks.append(extra)
                if not checks:
                    raise FileNotFoundError((key,name))
                a=checks[0]
                if len(checks)>1:
                    overlap+=1
                assert a['ids']==[row[0] for row in rows]
                assert a['source']==sha256(json.dumps(rows).encode()).hexdigest()
                out.setdefault(key,{})[name]=a
                total+=len(rows)
            raw[key]='+'.join('('+row['raw']+')' for row in out[key].values())
            print(key,total,'sources,',len(table),'families,',overlap,'compared')
    if pending:
        raise ValueError(f'unassigned weighted families {sorted(pending)}')
    return out,raw


if __name__=='__main__':
    assert __debug__
    assert len(sys.argv) in (4,5)
    extra=json.loads(Path(sys.argv[4]).read_text()) if len(sys.argv)==5 else None
    records,raw=collect(Path(sys.argv[1]),int(sys.argv[2]),extra)
    target=Path(sys.argv[3])
    target.mkdir(exist_ok=True,parents=True)
    for filename,table in [('families',records),('raw',raw)]:
        (target/(filename+'.json')).write_text(json.dumps(table,indent=1)+'\n')
