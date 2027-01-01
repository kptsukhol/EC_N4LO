"""Parity-even W charge cut of the four-quark one-loop x tree interference."""
from pathlib import Path
from collections import defaultdict, Counter
from hashlib import sha256
import json,lzma,sys,os
import sympy as s
repo=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))
src=repo/'scripts/lean/n4lo_x31'
root=repo/'results/lean/n4lo_x31/vrr_pairs'
sys.path.insert(0,str(src))
from sectors import Sectors,X,orient,fmpq_mpoly

def derive():
    # Compare W weights to the energy source with x_i/2. After reflection
    # each term has (Q_i + reflected Q_i)/[(Q_A-Q_B)x_i] relative weight.
    a,b,c=s.symbols('Q_A Q_B Q_C')
    tags={}
    for mode,raw,ref in [('D',(a,-b,c,-c),(-b,a,-c,c)),
                         ('E',(a,-b,a,-a),(-b,a,-b,b))]:
        assert sum(raw)==sum(ref)==a-b
        tags[mode]=[int(s.cancel((u+v)/(a-b))) for u,v in zip(raw,ref)]
    assert tags=={'D':[1,1,0,0],'E':[1,1,1,-1]}
    return tags

def load(path):
    return json.loads(lzma.decompress(path.read_bytes()))

def write(out,data):
    tmp=out.with_suffix('.part')
    tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
    tmp.replace(out)
    return sha256(out.read_bytes()).hexdigest()

def build(col,out):
    tags=derive()
    mapping=load(root/'mapping.json.xz')
    assert len(mapping)==448
    groups=load(root/(col+'.json.xz'))
    weights=defaultdict(set)
    census=Counter()
    for row in mapping:
        if col not in row.get('groups',{}): continue
        mode,topology,*_,tag=row['id'].split('.')
        assert mode=='D' or (mode=='E' and topology=='fermion')
        assert row['order'][0]==int(tag)
        weights[row['groups'][col]].add(tags[mode][int(tag)-1])
        census[mode+tag]+=1
    assert set(weights)==set(range(len(groups)))
    sectors=Sectors(4)
    multipliers=[]
    for i,g in enumerate(groups):
        # Fail whenever grouping mixed different charge factors.
        value,=weights[i]
        multipliers.append(value)
        assert g['tag']==1
        ds=[orient(tuple(v)) for v in g['den']]+[X,X]
        sectors.put(ds,value*fmpq_mpoly(g['num'],sectors.ctx))
    data=list(sectors.collect())
    assert all(len(g['den'])+len(g['extra'])==10 for g in data)
    info=dict(color=col,tag_vectors=tags,group_weights=multipliers,nonzero_spin_by_tag=dict(census),
              inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (root/'mapping.json.xz',root/(col+'.json.xz'))},
              groups=len(data),targets=sum(len(g['terms']) for g in data),
              sha256=write(out/('P'+col+'.json'),data))
    print(col,info['groups'],info['targets'],info['sha256'],flush=True)
    return info

if __name__=='__main__':
    out=Path(sys.argv[1] if len(sys.argv)>1 else '.')
    out.mkdir(parents=True,exist_ok=True)
    write(out/'pairs.json',[build(c,out) for c in ('FFf','FAf')])
