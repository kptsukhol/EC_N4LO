"""Collect otherwise unselected mapped targets from the six two-loop families."""
import re,sys,shutil
from pathlib import Path
from collections import defaultdict

def missing(dirs):
    masters=set()
    rhs=set()
    reduced=set()
    for d in dirs:
        for p in d.glob('results/*/masters.final'):
            masters.update(line.split()[0] for line in p.read_text().splitlines())
        for p in d.glob('results/*/kira_*.m'):
            for i,is_lhs in re.findall(r'\b([a-z]{2}\[[0-9,-]+\])( ->)?',p.read_text()):
                (reduced if is_lhs else rhs).add(i)
    return sorted(rhs-masters-reduced)

if __name__=='__main__':
    out,*runs=map(Path,sys.argv[1:])
    todo=defaultdict(list)
    for integral in missing(runs):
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
            lines.append(re.sub(r'r: 8, s: [0-9]+, d: 1','r: 8, s: 3, d: 3',line).replace('r: 9, s: 1, d: 2','r: 9, s: 2, d: 3'))
        (out/'jobs.yaml').write_text('\n'.join(lines)+'\n')
        for f,ids in todo.items():
            (out/f'{f}.txt').write_text('\n'.join(ids)+'\n')
