"""Serialize active masks and IBP operators for each lower chart."""
import json
from pathlib import Path
import sys
from chart import Chart
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'reduce'))
from cuts import cuts

def chart_config(reg,gid,out):
    f=Chart(reg)
    rows=tuple(map(tuple,f.basis['physical']))
    m=tuple(sum(1<<i for i in f.lines if x>>f.bit[i]&1)+sum(1<<i for i in f.deltas)
            for x in f.nonzero_sectors)
    print(gid,len(f.preferred),len(m),*reg['shifts'],*([0]*len(f.isps)),file=out)
    for k in f.preferred:print(*k,file=out)
    for mask in sorted(m,reverse=True):
        kind=cuts(rows,mask,reg['shifts'])[0]
        assert kind!='zero'
        print(mask,kind[0],file=out)
    for t in f.templates:
        moves=[(i,i,-c//2) for i,c in t['zero']]+[(i,j if j>=0 else 14,-c//2) for i,j,c in t['shift']]
        print(int(t['dterm']),len(moves),*sum(map(list,moves),[]),file=out)

if __name__=='__main__':
    registry=json.loads(Path(sys.argv[1]).read_text())
    with Path(sys.argv[2]).open('w') as out:
        print(len(registry),file=out)
        for gid,item in enumerate(registry):chart_config(item,gid,out)
        print('END',file=out)
