"""Integrate by reducing normalized five-body averages after an outer split."""
import json
from pathlib import Path
import sys

from nested import ctx, v, PAIRS, fmpq_mpoly
from sectors import Sectors
from tangent.__main__ import reduce


def one_leaf(key,val):
    f = fmpq_mpoly(val,ctx)
    p,rem = divmod(f,v[PAIRS.index('16')])
    assert not rem and all('6' not in ij or not n for ij,n in zip(PAIRS,p.degrees()))
    den = [k[1:] for k in key.split(',')[1:] if k!='s12345']
    assert len(den)==6 and all('6' not in k for k in den)
    assert all(sum(t[:-1])==5 for t,a in p.terms())
    return den,str(p)


def two_leaves(key,val,tag_inside):
    f = fmpq_mpoly(val,ctx)
    y = dict(zip(PAIRS,v))
    den = [k[1:] for k in key.split(',')[1:]]
    if tag_inside:
        assert den.count('56')==2
        p,rem = divmod(f,y['16']*y['56'])
        assert not rem and all(not n or set(ij)<=set('1234') for ij,n in zip(PAIRS,p.degrees()))
        den = [k for k in den if k!='56']
    else:
        assert den.count('12')==2
        p,rem = divmod(f,y['12']**2)
        assert not rem and all(sum(t[:5])==sum(t[:9])==1 and not t[0] for t,c in p.terms())
        # p1.p_i -> (p1.R) X_i(R)/2. Keep the inverse R^2 as a denominator.
        for i in '3456':
            y['1'+i] = sum(y[w] for w in PAIRS if i in w and not set('12')&set(w))
        p = p.compose(*y.values(),v[-1])
        assert all(not n or set(ij)<=set('3456') for ij,n in zip(PAIRS,p.degrees()))
        den = [k for k in den if k!='12']+['3456']
        rename = str.maketrans('3456','1234')
        den = [k.translate(rename) for k in den]
        p = p.compose(*[v[PAIRS.index(ij.translate(rename))] if '1' not in ij and '2' not in ij else ctx.constant(0) for ij in PAIRS],v[-1])
    assert len(den)==(6 if tag_inside else 7) and all(set(k)<=set('1234') for k in den)
    assert all(sum(t[:-1])==4 for t,a in p.terms())
    return den,str(p)


def collect(work,name,groups):
    tab = Sectors(5)
    for den,num in groups.values():
        ds = [tuple(int(str(i) in k) for i in range(1,6)) for k in den]
        tab.put(ds,fmpq_mpoly(num,tab.ctx))
    data = list(tab.collect())
    path=work/(name+'.json')
    path.write_text(json.dumps(data))
    print('inputs',len(groups),'sectors',len(data),'terms',sum(len(g['terms']) for g in data),flush=True)
    result = reduce(path,1)
    (work/(name+'.masters.json')).write_text(json.dumps(result,indent=2)+'\n')
    print('masters',list(result['weights']),flush=True)


if __name__=='__main__':
    assert __debug__
    work = Path(sys.argv[1])
    source = json.loads((work/'source.json').read_text())
    status = json.loads((work/'status.json').read_text())
    groups = {'five':{},'four':{},'pair':{},'root':{}}
    for k,f in source.items():
        if status[k][0]!='crossed':
            continue
        den = k.split(',')[1:]
        if den.count('s12345')==2:
            groups['five'][k]=one_leaf(k,f)
        elif den.count('s56')==den.count('s1234')==2:
            groups['four'][k]=two_leaves(k,f,True)
        elif den.count('s12')==den.count('s3456')==2:
            groups['pair'][k]=two_leaves(k,f,False)
        else:
            groups['root'][k]=None
    assert list(map(len,groups.values()))==[17,4,2,7]
    (work/'plan.json').write_text(json.dumps({k:list(v) for k,v in groups.items()},indent=2)+'\n')
    for name in ['four','pair','five']:
        collect(work,name,groups[name])
