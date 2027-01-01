"""Find legitimate bubble and triangular subintegrations in momentum space."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'families'))
from shared import Shared
from sector import binary

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sub(a,b,c=1):
    return tuple(x-c*y for x,y in zip(a,b))

@lru_cache(None)
def directions(rows):
    L=len(rows[0])-1
    result=[]
    # A primitive direction with support minimal among nonzero directions
    # is a column of the inverse of some network basis and has entries 0,+-1.
    for v in product((0,1,-1),repeat=L):
        if next((x for x in v if x),0)!=1: continue
        s=[dot(r,v) for r in rows]
        result.append((v,s))
    return result

def cuts(rows,mask,shift):
    slots=[j for j in range(len(rows)) if mask>>j&1]
    pm={binary(rows[j]):j for j in slots}
    bubble=[]
    tri=[]
    for direction,s in directions(rows):
        pick=[j for j in slots if s[j]]
        if len(pick)>3: continue
        if len(pick)<2: return 'zero',[]
        if any(abs(s[j])!=1 for j in pick): continue
        if len(pick)==2:
            a,b=pick
            bubble.append((a,b,s[a]*s[b],tuple(x*s[a] for x in direction)))
            continue
        for a in pick:
            if shift[a]:continue
            arms=[b for b in pick if b!=a]
            qs=[pm.get(binary(rows[a])^binary(rows[b])) for b in arms]
            if any(j is None or shift[j] for j in qs):continue
            for b,j in zip(arms,qs):
                q=sub(rows[b],rows[a],s[a]*s[b])
                assert q==rows[j] or q==tuple(-x for x in rows[j])
            tri.append((a,*arms,*qs,tuple(x*s[a] for x in direction)))
    if bubble:return 'bubble',bubble
    if tri:return 'triangle',tri
    return 'irreducible by these rules',[]

def classify(physical,shift,valid):
    rows=tuple(map(tuple,physical))
    out={}
    for i in valid:
        kind,ops=cuts(rows,i,shift)
        assert kind!='zero'
        out[i]=kind
    return out

def physical_shifts(powers):
    """A four-loop chart can place the dressed quark on any physical line."""
    assert len(powers) in (8,11) and powers.count(1)==1 and powers.count(0)==len(powers)-1
    return powers+[0]*(11-len(powers))

def run(m3):
    db=Shared()
    counts=defaultdict(Counter)
    for sid,s in enumerate(db.sectors):
        fam=db.families[s['family']]
        rows=tuple(tuple(map(int,q)) for q in fam['physical_momentum_rows'])
        slots=s['slots']
        kind,opts=cuts(rows,sum(1<<(i-1) for i in slots),[0]*14)
        assert kind!='zero'
        counts['L5'][kind]+=1
        counts['masterL5' if sid in db.by_sector else 'nonmasterL5'][kind]+=1
    sys.path.insert(0,str(HERE.parent/'dressed2'))
    from placements import placements
    index=json.loads((m3/'index.json').read_text())
    for key,data in index.items():
        rows=data['basis']['physical']
        coeff=data['powers']
        shift=physical_shifts(coeff)
        pref,masks=placements(rows,coeff,3)
        cls=classify(rows,shift,masks)
        counts['L4shift'].update(cls.values())
        counts['L4top'][cls[2047]]+=1
        out=dict(preferred=[[k,v] for k,v in pref.items()],classes=cls)
        (m3/(key+'.cuts')).write_text(json.dumps(out)+'\n')
    return counts

if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=1))
