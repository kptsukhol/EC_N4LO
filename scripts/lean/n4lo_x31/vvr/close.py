"""Collect otherwise unselected mapped targets from the six two-loop families."""
import argparse,re,shutil
from pathlib import Path
from collections import defaultdict

def missing(dirs, fixed=False):
    masters=set()
    rhs=set()
    reduced=set()
    for d in dirs:
        if not fixed or d==dirs[0]:
            for p in d.glob('results/*/masters.final'):
                masters.update(line.split()[0] for line in p.read_text().splitlines() if line.strip())
        for p in d.glob('results/*/kira_*.m'):
            for i,is_lhs in re.findall(r'\b([a-z]{2}\[[0-9,-]+\])( ->)?',p.read_text()):
                (reduced if is_lhs else rhs).add(i)
    return sorted(rhs-masters-reduced)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixed',action='store_true',
                        help='Accept only the first project’s masters and seed residual sectors at their actual rank.')
    parser.add_argument('out',type=Path)
    parser.add_argument('runs',nargs='+',type=Path)
    args=parser.parse_args()
    out,runs=args.out,args.runs
    todo=defaultdict(list)
    for integral in missing(runs,args.fixed):
        todo[integral[:2]].append(integral)
    print('missing',sum(map(len,todo.values())))
    if todo:
        shutil.copytree(runs[0]/'config',out/'config')
        text=(runs[0]/'jobs.yaml').read_text()
        lines=[]
        for line in text.splitlines():
            name=re.search(r'\[([a-z]{2})[,\]]',line)
            if name and name[1] not in todo:
                continue
            if args.fixed and name and 'sectors:' in line:
                # A local Kira master can be a tensor beyond the previous rank bound.
                fam=name[1]
                seeds=set()
                for key in todo[fam]:
                    v=list(map(int,key[3:-1].split(',')))
                    sector=sum(1<<i for i,n in enumerate(v) if n>0)
                    r=sum(max(0,n) for n in v)
                    rank=r-sum(v)
                    seeds.update(((sector,r,max(rank,1)),(sector,r+1,2)))
                for sector,r,rank in sorted(seeds):
                    lines.append(f'        - {{topologies: [{fam}], sectors: [{sector}], r: {r}, s: {rank}, d: {r-sector.bit_count()}}}')
                continue
            lines.append(re.sub(r'r: 8, s: [0-9]+, d: 1','r: 8, s: 3, d: 3',line).replace('r: 9, s: 1, d: 2','r: 9, s: 2, d: 3'))
        (out/'jobs.yaml').write_text('\n'.join(lines)+'\n')
        for f,ids in todo.items():
            (out/f'{f}.txt').write_text('\n'.join(ids)+'\n')
