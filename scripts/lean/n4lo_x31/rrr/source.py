"""Generate the two Abelian five-body tree sources in CDR with FORM."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
import json
import re
import subprocess
import sys

LEGS = '12345'
PAIRS = [''.join(p) for p in combinations(LEGS, 2)]
MOMENTA = [''.join(p) for n in range(1, 5) for p in combinations(LEGS, n)]
FORM = '/home/anjie/programs/form/bin/form'


def line(i, j, order, outgoing):
    """Read a gamma chain from ubar(i) to v(j), one incoming vertex J or H."""
    word, den, sign = [], [], 1
    for n, v in enumerate(order):
        word.append(v)
        if n == len(order) - 1:
            break
        if v in outgoing and all(a in outgoing for a in order[:n+1]):
            momentum = i + ''.join(outgoing[a] for a in order[:n+1])
        else:
            momentum = j + ''.join(outgoing[a] for a in order[n+1:])
            sign *= -1
        den.append(''.join(sorted(momentum)))
        word.append(den[-1])
    return tuple(word), den, sign


def diagrams(channel, right=False):
    if channel == 'ggg':
        for order in permutations('Jabc'):
            word, den, sign = line('1', '2', order, dict(zip('abc','345')))
            yield ''.join(order), word, (), den, sign
    else:
        i, k = ('3','1') if right else ('1','3')
        h = 'r' if right else 'l'
        for primary, secondary in [('J'+h+'a',h), ('J'+h,h+'a')]:
            virtual = ''.join(sorted(k+'4'+('5' if 'a' in secondary else '')))
            for p, s in product(permutations(primary),permutations(secondary)):
                first, dp, sp = line(i,'2',p,{h:virtual,'a':'5'})
                last, ds, ss = line(k,'4',s,{'a':'5'})
                yield ''.join(p)+'/'+''.join(s), first, last, dp+ds+[virtual], sp*ss


@cache
def canonical(tag, den):
    def candidate(order):
        perm = dict(zip(LEGS, order))
        ds = tuple(sorted(''.join(sorted(perm[k] for k in s)) for s in den))
        return ds, order
    return min(candidate(p) for p in permutations(LEGS) if p[int(tag)-1] == '1')


def groups(channel):
    traces = defaultdict(Counter)
    maps = []
    for left, right in product(diagrams(channel), diagrams(channel,True)):
        il, pl, sl, dl, cl = left
        ir, pr, sr, dr, cr = right
        word = ('1',)+pl+('2',)+pr[::-1]
        if channel == 'exchange':
            word += ('3',)+sl+('4',)+sr[::-1]
        assert len(word) == 16 and len(dl+dr) == 6
        for tag in LEGS:
            ds, order = canonical(tag,tuple(sorted(dl+dr)))
            perm = dict(zip(LEGS, order))
            def rename(s):
                if s == 'J':
                    return 'p1'
                return 'p'+''.join(sorted(perm[k] for k in s)) if s.isdigit() else s
            key = 'x1,'+','.join('s'+d for d in ds)
            renamed = tuple(map(rename, word))
            traces[key][renamed] += cl*cr
            maps.append([il,ir,tag,cl*cr,''.join(order),key])
    assert len(maps) == 5 * (24 if channel == 'ggg' else 10)**2
    return traces, maps


def program(channel, traces):
    yield 'Off Statistics;'
    yield 'S d,'+','.join('s'+p for p in PAIRS)+';'
    yield 'Dimension d;'
    yield 'V '+','.join('p'+p for p in MOMENTA)+';'
    yield 'I a,b,c,l,r;'
    for i, terms in enumerate(traces.values()):
        # Three or one physical gluon sums in Feynman gauge. Exchange has
        # the extra factor -2 for identical statistics and two flavor choices.
        yield f'L F{i} = '+('-1/6' if channel == 'ggg' else '2')+'*('
        for word, coeff in terms.items():
            yield f'{coeff:+d}*g_(1,'+','.join(word)+')'
        yield ');'
    yield 'tracen,1;'
    yield '.sort'
    for m in reversed(MOMENTA[5:]):
        yield 'id p'+m+' = '+'+'.join('p'+p for p in m)+';'
    for i in LEGS:
        yield f'id p{i}.p{i}=0;'
    for i, j in PAIRS:
        yield f'id p{i}.p{j}=s{i}{j}/2;'
    yield '.sort'
    yield 'Format 255;'
    for i in range(len(traces)):
        yield f'#write <{channel}.out> "{i}=%E;", F{i}'
    yield '.end'


def run(work, channel):
    traces, maps = groups(channel)
    print(channel,len(maps),len(traces),flush=True)
    path = work / channel
    path.with_suffix('.maps.json').write_text(json.dumps(maps)+'\n')
    path.with_suffix('.frm').write_text('\n'.join(program(channel,traces))+'\n')
    subprocess.run([FORM,'-q',channel+'.frm'],cwd=work,check=True)
    data = re.sub(r'[\s\\]+','',path.with_suffix('.out').read_text())
    rows = data.split(';')
    assert len(rows)==len(traces)+1 and rows[-1]==''
    result = {}
    for i, (key,row) in enumerate(zip(traces,rows)):
        index, poly = row.split('=')
        assert index == str(i) and re.fullmatch(r'(?:s(?:'+'|'.join(PAIRS)+r')|[d0-9*/^+\-])+',poly)
        result[key]=poly
    path.with_suffix('.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(channel,len(result),sum(x!='0' for x in result.values()),'nonzero',flush=True)


if __name__=='__main__':
    work = Path(sys.argv[1]).resolve()
    work.mkdir(parents=True,exist_ok=True)
    for channel in ('exchange','ggg'):
        run(work,channel)
