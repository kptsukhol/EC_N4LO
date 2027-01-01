"""Select full grouped one-scale virtual integrals with nested phase-space support."""
from collections import Counter
from pathlib import Path
import json,lzma,sys
from project import here

rrr = here.parents[1]/'n4lo_x31/rrr'
sys.path.insert(0,str(rrr))
from nested import orientation,prepare

# Extra supports with an exact factor in the loop-integrated numerator.
# moments.wls checks polynomial divisibility before removing each edge.
pinches={25:['23'],810:['45'],1774:['23'],2075:['23'],2076:['23']}

def label(v):
    assert all(i in (0,1)for i in v)
    return ''.join(str(i+1)for i,x in enumerate(v[:5])if x)

def select(groups):
    for i,g in enumerate(groups):
        if g['num']=='0':continue
        loops=sorted([label(v)for v in g['den'] if v[-1]],key=len)
        assert loops[0]==''
        if len(loops)==3:
            if list(map(len,loops))!=[0,1,2]:continue
            assert loops[1] in loops[2]
        elif len(loops)!=2:continue
        mass=loops[-1]
        den=Counter(label(v)for v in g['den'] if not v[-1])
        if len(loops)==3:den[mass]+=1
        assert mass in den
        den['x1']=1
        for edge in pinches.get(i,[]):
            assert den[edge]==1 and edge!=mass
            del den[edge]
        items=sorted(den.items())
        orient=orientation(items)
        if orient is None:continue
        tree,dens,_,pow=prepare(items)
        yield i,dict(loops=loops,tree=tree,den=dens,num=g['num'],pinch=pinches.get(i,[]))

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    groups=json.loads(lzma.open(w/'projected.json.xz').read())
    rows=dict(select(groups))
    assert len(rows)==42+len(pinches) and pinches.keys()<=rows.keys()
    print(Counter((len(v['loops']),len(v['den']),sum(r[-1] for r in v['tree']))for v in rows.values()))
    print('groups',len(rows),'size',len(json.dumps(rows)))
    (w/'moments.json').write_text(json.dumps(rows))
