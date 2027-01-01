"""Even charge qqgg and ghost VRR. Run from EC_N4LO with the FORM traces from vrr_gluon."""
from pathlib import Path
from collections import Counter
from hashlib import sha256
import sys, json, lzma
from flint import fmpq,fmpq_mpoly
src=Path("scripts/lean/n4lo_x31")
res=Path("results/lean/n4lo_x31/vrr_gluon")
sys.path[:0]=[str(src),str(src/"vrr")]
from project import read
from sectors import Sectors,X,orient

from itertools import permutations
from project import transform,basis
def antisymmetry(sectors,ds,delta):
    for tail in permutations(range(1,4)):
        order=(0,)+tail
        for v in set(ds):
            if not v[-1]: continue
            shift = tuple(-v[-1]*v[i] for i in order)+(0,)
            for sgn in (1,-1):
                def mv(v): return transform(v,order,sgn,shift)
                if tuple(sorted(orient(mv(a)) for a in ds))!=tuple(ds):continue
                mat=tuple(map(mv,basis))
                if delta.compose(*sectors.change(mat))==-delta:return True
    return False

def generate(cache,stem,colors):
    def load(name):
        return json.loads(lzma.decompress((res/(name+'.json.xz')).read_bytes()))
    routing=load(stem+'_routing')
    assert routing==json.loads((cache/(stem+'_routing.json')).read_bytes())
    file=cache/stem/'spin.txt'
    assert sha256(file.read_bytes()).hexdigest()=={
        'adjoint':'1b974cbab9d0b69210e25e2f0228281914432f8ad493eac091672e17eadcb6dd',
        'flavor':'7676948f78db1a01481a72b62ecc44b1e6eaa536e6d23eeb6ccf458c64940b57'}[stem]
    sectors=Sectors(4)
    def poly(x): return fmpq_mpoly(x,sectors.ctx)
    originals={c:load(c) for c in colors}
    sums={c:[[0]*4 for _ in g] for c,g in originals.items()}
    tags=Counter()
    for r,p in zip(routing,read(file),strict=True):
        t=r['order'][0]
        assert int(r['id'][-1])==t and r['zero']==(p=='0')
        for c in colors:
            if c in r['weight']:tags[c,t]+=1
        if not r['group'].keys() & colors:continue
        val=poly(p)
        for c,j in r['group'].items():
            if c in colors:sums[c][j][t-1]+=fmpq(r['weight'][c])*val
    for c,n in colors.items():
        assert [tags[c,i] for i in range(1,5)]==[n]*4
        cut=Sectors(4)
        nontrivial=0
        for g,terms in zip(originals[c],sums[c],strict=True):
            assert g['tag']==1 and sum(terms)==poly(g['num'])
            # At Q^2=1 energy x/2 gives 2/x. Charge reflection gives
            # (Q_A-Q_B)/(2*(Q_A-Q_B)) on each primary, hence 2/x^2.
            ds=[orient(tuple(v)) for v in g['den']]
            if terms[0]!=terms[1]:
                # A unit-Jacobian change of variables fixes x_1 and all denominator powers.
                assert antisymmetry(cut,ds,terms[0]-terms[1])
                nontrivial+=1
            cut.put(ds+[X,X],terms[0]+terms[1])
        data=list(cut.collect())
        assert nontrivial==dict(FFF=15,FFA=14,FAA=0,FAf=0)[c]
        assert all(len(g['den'])+len(g['extra'])==10 for g in data)
        print(c,len(data),sum(len(g['terms']) for g in data),nontrivial,flush=True)
        target=out/('G'+c+'.json')
        target.write_text(json.dumps(data,separators=(',',':'))+'\n')

if __name__=='__main__':
    assert __debug__
    cache=Path(sys.argv[1])
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    generate(cache,'flavor',dict(FAf=36))
    generate(cache,'adjoint',dict(FFF=288,FFA=554,FAA=720))
