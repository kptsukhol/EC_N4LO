"""Close cross-family RHS residuals in their own Kira family using raised seeds."""
from pathlib import Path
import json,sys,hashlib
from collections import defaultdict

import reduce
from integrate import decode,parse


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
    # Keep each detected dotted or tensor master separate from the foreign RHS
    # group in the same sector, as in the archived Kira exports.
    yield from jobs(path,graphs,(required&unresolved)-reduced)
    yield from jobs(path,graphs,required-known,foreign=True)


def jobs(path,graphs,extra,foreign=False):
    groups=defaultdict(list)
    for key in sorted(extra):
        fam,ns=decode(key)
        groups[fam,sum(1<<i for i,v in enumerate(ns) if v>0)].append(ns)
    print('extra targets',len(extra),'groups',len(groups),flush=True)
    for (fam,sector),ns in groups.items():
        gid,g=graphs[fam]
        data=dict(g,D={','.join(map(str,a)):'1' for a in ns},V={},base=[max(0,*a) for a in zip(*ns)])
        stamp=hashlib.sha256(json.dumps(ns).encode()).hexdigest()[:16]
        # The larger seed rectangle timed out for the v036 sector 477.
        # Only foreign targets use the smaller windows. Actual dotted
        # masters in the same sector still require raised seeds.
        narrow=foreign and fam=='v036' and sector in {159,215,223,397,413,461,477}
        suffix='_exact' if narrow else ''
        yield path/'close'/f'{fam}_{stamp}{suffix}',{fam:[gid,data]},int(not narrow)


def worker(task):
    path,gs,more=task
    reduce.args=reduce.argparse.Namespace(extra=more)
    reduce.graphs=gs
    return reduce.worker((path,list(gs)))


if __name__=='__main__':
    path=Path(sys.argv[1])
    reduce.guard.WORKER=4*reduce.guard.GIB
    sys.exit(0 if reduce.guard._run(worker,list(plan(path)),1) else 1)
