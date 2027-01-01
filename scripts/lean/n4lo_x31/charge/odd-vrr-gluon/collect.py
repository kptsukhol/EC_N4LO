"""Collect complete pure-color VA gluon VRR packets and check every spin sum."""
from odd_vrr import *
from itertools import permutations
from math import prod


def symmetries(cut,ds):
    seen=set()
    for tail in permutations(range(1,4)):
        order=(0,)+tail
        for v in set(ds):
            if not v[-1]:continue
            shift=tuple(-v[-1]*v[i] for i in order)+(0,)
            for sign in (1,-1):
                def mv(v):return s.transform(v,order,sign,shift)
                if tuple(sorted(s.square(mv(a)) for a in ds))!=ds:continue
                mat=tuple(map(mv,s.basis))
                if mat not in seen:
                    seen.add(mat)
                    yield cut.change(mat)


def gram(cut):
    # Five vectors in four dimensions. Off diagonal entries are 2 p_i.p_j.
    C=cut.ctx
    M=[[C.constant(0) if i==j and i<4 else fmpq_mpoly(
        '2*u' if i==j else f't{min(i,j)+1}' if max(i,j)==4 else
        f's{min(i,j)+1}{max(i,j)+1}',C) for j in range(5)] for i in range(5)]
    return sum((-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))*
               prod(M[i][p[i]] for i in range(5)) for p in permutations(range(5)))


def collect(out,pilot=False):
    rows=physical(out)
    tasks=batches(out,rows,pilot)
    cut=Sectors(4)
    def poly(t):return fmpq_mpoly(t,cut.ctx)
    by=defaultdict(lambda:[0]*4)
    seen=set()
    for _,kind,j,raw in tasks:
        folder=out/f'{kind}{j:03d}'
        data=json.loads(lzma.decompress((folder/'packet.json.xz').read_bytes()))
        expanded=[r for row in raw for r in expand(row)]
        assert sha256(repr(expanded).encode()).hexdigest()==data['key']
        sums=defaultdict(int)
        for row,route,num in zip(expanded,data['routing'],s.read(folder/'spin.txt'),strict=True):
            ident,_,_,ds,_,weights,(order,sgn,shift)=row
            assert route['id']==ident and ident not in seen
            seen.add(ident)
            assert route['order']==[i+1 for i in order] and route['loop']==[*shift[:4],sgn]
            assert route['zero']==(num=='0')
            assert route['weight']=={k:str(v) for k,v in weights.items()}
            if num=='0':continue
            p=poly(num)
            h=2*(int(ident[-1])-1)+(ident[0]=='R')
            for c,a in weights.items():
                ix=route['group'][c]
                g=data['sums'][c][ix]
                assert ds==tuple(map(tuple,g['den'])) and g['tag']==1
                term=fmpq(str(a))*p
                by[c,ds][h]+=term
                sums[c,ix]+=term
        assert all(sums[c,i]==poly(g['num']) for c in data['sums']
                   for i,g in enumerate(data['sums'][c]))
    assert len(seen)==sum(len(x[-1])*4 for x in tasks)
    print('verified all individual and grouped polynomials',len(seen),flush=True)
    if pilot:return
    assert len(seen)==8096
    report={}
    D4=(*cut.ctx.gens()[:-1],cut.ctx.constant(4))
    det=gram(cut)
    for c in COLORS:
        sectors=Sectors(4)
        count=Counter()
        for (color,ds),vals in sorted(by.items()):
            if c!=color:continue
            vals=[v if v else cut.ctx.constant(0) for v in vals]
            a,b,h,k=vals
            count['groups']+=1
            for delta in (a-h,b-k):
                if not delta:continue
                count['reflection_symmetries']+=1
                mats=list(symmetries(cut,ds))
                assert mats and not sum(delta.compose(*mat) for mat in mats),(c,ds,'reflection')
            for delta in (a-b,h-k):
                if not delta:continue
                count['different_orientations']+=1
                trial=delta.compose(*D4)
                if trial:
                    count['d4_gram_terms']+=1
                    assert not trial%det,(c,ds,'d4 orientation')
            sectors.put([orient(v) for v in ds]+[X],sum(vals))
        result=list(sectors.collect())
        assert all(len(t['den'])+len(t['extra'])==10 for t in result)
        target=out/('OG'+c+'.json')
        target.write_text(json.dumps(result,separators=(',',':'))+'\n')
        report[c]=dict(count,sectors=len(result),terms=sum(len(t['terms']) for t in result),
                       checksum=sha256(target.read_bytes()).hexdigest())
        print(c,report[c],flush=True)
    (out/'collect_checks.json').write_text(json.dumps(report,indent=2)+'\n')


def run(t):
    try:collect(*t);return True
    except Exception:traceback.print_exc();return False

if __name__=='__main__':
    guard.WORKER=1350<<20
    assert __debug__ and guard.START==20*guard.GIB and guard.RESERVE==5*guard.GIB
    raise SystemExit(0 if guard.run(run,[(Path(sys.argv[1]).resolve(),'--pilot' in sys.argv)],1) else 1)
