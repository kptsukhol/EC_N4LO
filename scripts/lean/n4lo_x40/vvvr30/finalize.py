"""Collect each available batch with explicit validated maps and depth requirements."""
from evaluate import *
from functools import cache
import subprocess,gzip

def results(wd):
    file=wd/'graphs.json'
    graphs=json.loads(file.read_text())
    @cache
    def match(k):
        return lookup(k,graphs)
    records={}
    mappings={}
    missing={}
    for name,(word,g,r) in graphs.items():
        path=wd/'results'/name/'reduced.json'
        if not path.exists():
            missing[word]='no reduction'
            continue
        data=json.loads(path.read_text())
        ids={}
        for k in data['alpha']:
            assert k in data['beta']
            hits=match(k)
            if not hits:
                missing.setdefault(word,[]).append(k)
                continue
            assert len(hits)==1
            ids[k]=next(iter(hits))
            mappings[k]=dict(row=ids[k],**hits[ids[k]])
        row=dict(family=name,**data)
        if word not in missing:
            try:
                row.update(evaluate_graph(row,ids))
            except ValueError as err:
                missing[word]=str(err)
        records[word]=row
    return dict(maps=mappings,words=records,missing=missing)


def run(wd,dest):
    report=results(wd)
    print(len(report['words']),'graphs,',len(report['maps']),'master maps')
    if report['missing']:print(report['missing'])
    temp=dest.with_suffix('.partial')
    temp.write_text(json.dumps(report,sort_keys=True,indent=1)+'\n')
    temp.replace(dest)


if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]))
