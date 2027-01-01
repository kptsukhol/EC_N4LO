"""Close cross-family RHS residuals in their own Kira family using raised seeds."""
from pathlib import Path
import json,sys,hashlib
from collections import defaultdict

import reduce
from integrate import HEAD,decode,parse


def plan(path):
    graphs=json.loads((path/'graphs.json').read_text())
    known=set()
    required=set()
    for file in [*(path/'results').glob('*/kira_*.m'),*(path/'close').glob('*/results/*/kira_*.m')]:
        known.update(l.split()[0] for l in (file.parent/'masters.final').read_text().splitlines() if l)
        for k,row in parse(file):
            known.add(k)
            required.update(row)
    groups=defaultdict(list)
    for key in sorted(required-known):
        fam,ns=decode(key)
        groups[fam,sum(1<<i for i,v in enumerate(ns) if v>0)].append(ns)
    print('extra targets',len(required-known),'groups',len(groups),flush=True)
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
