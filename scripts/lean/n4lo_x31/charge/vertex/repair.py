"""Close cross-family RHS residuals in their own Kira family using raised seeds."""
from pathlib import Path
import json,sys,hashlib
from collections import defaultdict

import reduce
from integrate import HEAD,decode,parse


def plan(path):
    graphs=json.loads((path/'graphs.json').read_text())
    known=set()
    unresolved=set()
    reduced=set()
    required=set()
    for file in [*(path/'results').glob('*/kira_*.m'),*(path/'close').glob('*/results/*/kira_*.m')]:
        for line in (file.parent/'masters.final').read_text().splitlines():
            if not line.strip():
                continue
            name=line.split()[0]
            known.add(name)
            if not set(decode(name)[1]) <= {0,1}:
                unresolved.add(name)
        for k,row in parse(file):
            known.add(k)
            if row.keys()!={k}:
                reduced.add(k)
            required.update(row)
    extra=(required-known)|((required&unresolved)-reduced)
    yield from jobs(path,graphs,extra)


def jobs(path,graphs,extra):
    groups=defaultdict(list)
    for key in sorted(extra):
        fam,ns=decode(key)
        groups[fam,sum(1<<i for i,v in enumerate(ns) if v>0)].append(ns)
    print('extra targets',len(extra),'groups',len(groups),flush=True)
    for (fam,sector),ns in groups.items():
        gid,g=graphs[fam]
        data=dict(g,D={','.join(map(str,a)):'1' for a in ns},V={},base=[max(0,*a) for a in zip(*ns)])
        stamp=hashlib.sha256(json.dumps(ns).encode()).hexdigest()[:16]
        yield path/'close'/f'{fam}_{stamp}',{fam:[gid,data]}


def worker(task):
    path,gs=task
    reduce.graphs=gs
    return reduce.worker((path,list(gs)))


if __name__=='__main__':
    path=Path(sys.argv[1])
    reduce.args=reduce.argparse.Namespace(extra=1)
    reduce.guard.WORKER=4*reduce.guard.GIB
    sys.exit(0 if reduce.guard._run(worker,list(plan(path)),1) else 1)
