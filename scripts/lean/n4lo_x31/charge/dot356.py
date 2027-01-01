"""Switch a dotted triangle to a basis regular enough for the charge moment."""
import os
from itertools import combinations
from pathlib import Path
import sys
from flint import fmpq_poly as P

from batch import execute
from catalog.collect import X, add, identify, parse_head, rules
from cut_kira import write
from sectors import Sectors
from weight import evaluate, read
import memory_guard

# In units of 1/[45(5d−22)]. Coefficients ascend in d.
NUM = {359:(2760,-690), 379:(25200,-13020,1680), 380:(-600,150),
       390:(-3900,975), 50:(-12950,7585,-1110)}
DEN = P([-990,225])
DS = (X,(0,0,0,0,1),(0,1,0,1,-1),(1,1,1,1,-1),(1,1,0,1,0))


def substitute(weights):
    if 'tag[356]' in weights:
        a,b = weights.pop('tag[356]')
        for i,coeffs in NUM.items():
            add(weights,f'tag[{i}]',a*P(list(coeffs)),b*DEN)
    return weights


def prepare(path,extra):
    groups,preferred = [],[]
    for size in (5,4,3):
        for slots in combinations(range(5),size):
            for dot in (-1,*slots):
                if dot==0:
                    continue
                powers = [int(i in slots)+int(i==dot) for i in range(5)]
                nu = (1,)*4+tuple(powers)+(0,)*5
                name,_ = identify(4,DS+extra,nu)
                if name.startswith('native'):
                    continue
                if name!='tag[356]':
                    preferred.append('ps['+','.join(map(str,nu))+']')
                groups.append(dict(den=list(map(list,DS)),pow=powers,
                                   extra=list(map(list,extra)),terms=[([0]*5,{'0':'1'})]))
    write(path,4,groups[0],[(1,2),(2,1)],7,groups[1:])
    (path/'prefer').write_text('\n'.join(preferred)+'\n')
    cfg = path/'jobs.yaml'
    cfg.write_text(cfg.read_text().replace('      select_integrals:',
                   '      preferred_masters: "prefer"\n      select_integrals:'))
    if memory_guard.headroom() < memory_guard.START:
        raise MemoryError('insufficient headroom')
    execute(path,[356],min(os.sched_getaffinity(0)),8)


def check(path):
    _,(extra,_) = Sectors(4).basis(DS)
    if not path.exists():
        prepare(path,extra)
    assert read(path/'status.json')['exported']
    src = read(path/'group.json')['source']
    assert tuple(map(tuple,src['den']+src['extra']))==DS+extra
    targets = list(map(parse_head,(path/'targets').read_text().splitlines()))
    table = rules(path,targets)
    key, = [k for k in targets if identify(4,DS+extra,k)[0]=='tag[356]']
    diff = substitute({'tag[356]':(P([1]),P([1]))})
    for nu,(a,b) in table[key].items():
        name,n = identify(4,DS+extra,nu)
        add(diff,name,a*n,b)  # the original detector power contributes another -1
    assert not diff, diff
    # The published row reaches epsilon^5. Test the whole overlap at once.
    scale = P([4,-1])**3
    w = substitute({'tag[356]':(P([1]),scale)})
    w['tag[356]'] = (P([-1]),scale)
    result = evaluate(w,'VRR')
    assert result['needed']['tag[356]']==5 and not result['unresolved']
    assert set(result['evaluated_part'].values())=={'0'}
    print('row 356 verified at generic d and through epsilon^5')


if __name__=='__main__':
    assert __debug__
    check(Path(sys.argv[1]))
