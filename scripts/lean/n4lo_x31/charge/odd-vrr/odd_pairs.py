"""One-loop x tree four-fermion cut of the connected VA charge dipole."""
from pathlib import Path
from collections import defaultdict,Counter
from hashlib import sha256
import json,sys,os,lzma,gzip
ROOT=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))
src=ROOT/'scripts/lean/n4lo_x31'
sys.path[:0]=[str(src/'vrr_pairs'),str(src)]
import source as so
from sectors import Sectors,X,orient,fmpq_mpoly

colors=('FFf','FAf')
weights={'D':(1,-1,0,0),'E':(1,-1,1,-1)}

def sources():
    # Keep the two occurrences of J distinct from the external momenta.
    p1,p2,p3,p4=so.basis[:4]
    old={r[0]:r[1:] for r in so.sources()}
    assert len(old)==448
    for tag,t in enumerate(so.basis[:4],1):
        for right in ('Jb','bJ'):
            for u,v,first,second,gl,kind in so.graphs():
                mode='E' if kind=='fermion' else 'D'
                charge=weights[mode][tag-1]
                if not charge: continue
                i,P=(p1,so.pair) if mode=='D' else (p3,so.add(p1,p4))
                A,da=so.line(p1,p2,u,first,'J')
                S,ds=so.line(p3,p4,v,second,'J')
                B,db=so.line(i,p2,right,dict(J=so.neg(so.q),b=P),'K')
                primary=(p1,)+A+(p2,)+B[::-1]
                split=(p3,)+S+(p4,'b')
                words=(primary,split) if mode=='D' else (primary+split,)
                terms=list(so.factors(words,kind,u,first,second))
                den=da+db+ds+gl+(P,)
                co=so.colors[kind][mode=='E']
                assert set(co)<=set(colors)
                ident=f'{mode}.{kind}.{u}-{v}.{right}.{tag}'
                assert ([(c,sq,so.replace(w,{'J':t,'K':t})) for c,sq,w in terms],den,co)==old[ident]
                yield ident,terms,den,co

def trace(chain,left,tag='p1'):
    # left=True is O_loop V_tree; otherwise V_loop O_tree, before bar(Gamma[3]).
    assert chain.count('J')==chain.count('K')==1
    vec,ax=('K','J') if left else ('J','K')
    def g(a,b):
        seq=','.join(chain).replace(vec,a).replace(ax,b)
        return 'g_(1,'+seq+')'
    return '('+g('mu','q,mu,'+tag)+'-'+g('q',tag)+'+q.'+tag+'*'+g('mu','mu')+'-'+g(tag,'q')+')'

def spin(rows,out):
    vec=set()
    for _,terms,*_ in rows:
        for _,sq,words in terms:
            if sq:vec.add(sq)
            for w in words:vec.update(v for v in w if type(v)==tuple)
    labels={v:f'v{i}' for i,v in enumerate(sorted(vec))}
    lines=so.header+['Dimension d;','I a,b,c,z,mu;','V p1,p2,p3,p4,l,q,'+','.join(labels.values())+';']
    born=('p1','J','p2','K')
    # Divide the overall signs later, leaving both raw Born orientations positive.
    lines.extend(['L BornL=2*'+trace(born,True)+'-2*'+trace(born,True,'p2')+';',
                  'L BornR=-2*'+trace(born,False)+'+2*'+trace(born,False,'p2')+';'])
    for i,(_,terms,*_) in enumerate(rows):
        for side in (0,1):
            parts=[]
            for c,sq,words in terms:
                factors=[f'({c})']
                if sq:factors.append(f'{labels[sq]}.{labels[sq]}')
                chain, *sea=[[labels.get(v,v) for v in w] for w in words]
                factors.append(trace(chain,side==0))
                if sea:factors.append('g_(2,'+','.join(sea[0])+')')
                parts.append('*'.join(factors))
            lines.append(f'L F{2*i+side} = '+'+'.join(parts)+';')
    lines+=['tracen,1;','tracen,2;','.sort','Skip BornL,BornR;',
            'id q=p1+p2+p3+p4;','.sort','Skip; NSkip BornL,BornR;','id q=p1+p2;','.sort']
    for v,alias in labels.items():lines.append(f'id {alias}={so.name(v)};')
    for i in range(1,5):
        lines+=[f'id p{i}.p{i}=0;',f'id l.p{i}=t{i}/2;']
        lines.extend(f'id p{i}.p{j}=s{i}{j}/2;' for j in range(i+1,5))
    lines+=['id l.l=u;','.sort','Format 255;','#write <born.txt> "%E|%E", BornL,BornR']
    polys=so.run(lines,2*len(rows),out,'spin')
    assert ''.join((out/'born.txt').read_text().split())=='-8*s12^2+4*d*s12^2|-8*s12^2+4*d*s12^2'
    return polys

def save(path,obj):
    raw=(json.dumps(obj,separators=(',',':'))+'\n').encode()
    path.write_bytes(gzip.compress(raw,mtime=0) if path.suffix=='.gz' else raw)
    return sha256(path.read_bytes()).hexdigest()

def build(out):
    out.mkdir(exist_ok=True,parents=True)
    if any((out/f).exists() for f in ('spin.txt','born.txt')):raise ValueError('Needs clean FORM directory')
    rows=list(map(so.route,sources()))
    assert Counter(row[0][0] for row in rows)=={'D':92,'E':16}
    archive=ROOT/'results/lean/n4lo_x31/vrr_pairs/mapping.json.xz'
    old={x['id']:x for x in json.loads(lzma.decompress(archive.read_bytes()))}
    (out/'form.set').write_text('ScratchSize 80M\nLargeSize 170M\nSmallSize 18M\nSmallExtension 32M\nSortIOSize 1M\nWorkspace 10M\n')
    polys=spin(rows,out)
    sectors={c:Sectors(4) for c in colors}
    groups={c:defaultdict(int) for c in colors}
    ctx=sectors['FFf'].ctx
    for i,(ident,_,den,co,meta) in enumerate(rows):
        assert all(old[ident][k]==v for k,v in meta.items())
        charge=weights[ident[0]][int(ident[-1])-1]
        meta.update(charge=charge,polys=[2*i,2*i+1],den=den)
        # bar(Gamma3)=-Gamma3 on the reversed tree.
        spinLR=fmpq_mpoly(polys[2*i],ctx)-fmpq_mpoly(polys[2*i+1],ctx)
        for col,k in co.items():groups[col][den]+=spinLR*(k*charge)/4
    report={'traces':len(polys),'weights':weights,'energy_mapping_sha256':sha256(archive.read_bytes()).hexdigest()}
    save(out/'maps.json.gz',[r[-1] for r in rows])
    for col,tab in groups.items():
        data=[dict(den=ds,tag=1,num=str(poly).replace(' ','')) for ds,poly in tab.items() if poly]
        save(out/(col+'.json.gz'),data)
        s=sectors[col]
        s.load(out/(col+'.json.gz'))
        collected=list(s.collect())
        assert all(len(g['den'])+len(g['extra'])==10 for g in collected)
        report[col]=dict(groups=len(data),sectors=len(collected),targets=sum(len(r['terms']) for r in collected),
             sha256=save(out/('O'+col+'.json'),collected))
        print(col,report[col],flush=True)
    save(out/'report.json',report)
if __name__=='__main__':
    assert __debug__
    build(Path(sys.argv[1]).resolve())
