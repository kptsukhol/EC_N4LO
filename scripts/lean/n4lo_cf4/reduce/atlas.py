"""Common four-loop shifted sectors across m3 and m4 bubble images."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import hashlib
import sys
from functools import lru_cache
import io
import json

from cuts import cuts,Shared
from grouped import Groups,_bits,_signatures,_lift,_identity
from bubble import write_bubble,_pair,_project
from triangle import layout,inverse,canon_lib
from sector import UNIT,Support,match



HERE=Path(__file__).resolve().parent
RESULTS=HERE.parents[3]/'results/lean'
sys.path.insert(0,str(HERE.parent/'dressed2'))
import placements
OUT=RESULTS/'n4lo_cf4/reduce'
M3=Path('/tmp/cf4_src/m3')
SHORT={'bubble':'B','triangle':'T','irreducible by these rules':'R'}


def connected(rows):
    """Full loop rank and connectivity to p (binary network matroid)."""
    if not rows:return False
    dim=len(rows[0])
    basis={}
    supports=[]
    for b in (1<<(dim-1),*map(_bits,rows)):
        v=0
        while b:
            j=b.bit_length()
            if j not in basis:
                basis[j]=b,v|(1<<len(basis))
                break
            pivot,c=basis[j]
            b^=pivot
            v^=c
        else:supports.append(v)
    if len(basis)!=dim:return False
    reach=1
    while True:
        prev=reach
        for v in supports:
            if reach&v:reach|=v
        if prev==reach:return reach==(1<<dim)-1


def subset(rows,slopes,mask):
    ids=[j for j in range(len(rows)) if mask>>j&1]
    return tuple(rows[j] for j in ids),tuple(slopes[j] for j in ids)


def kind(rows,slopes):
    return SHORT[cuts(rows,(1<<len(rows))-1,slopes)[0]]


class Atlas:
    def __init__(self):
        self.g=Groups()
        self.edges=[]
        self.kinds=[]
        self.m3={}
        self.m4={}
        self.top=defaultdict(set)
        self.source={'m3':{},'m4':{}}
        self.reps={}
        self.m3_preferred={}

    def closure(self):
        while len(self.edges)<len(self.g.records):
            i=len(self.edges)
            rows,s=self.g._data[i]
            self.kinds.append(kind(rows,s))
            lower=[]
            for j,m in enumerate(s):
                if m:lower.append('fixed');continue
                r=rows[:j]+rows[j+1:]
                lower.append(self.g.match(r,s[:j]+s[j+1:]) if connected(r) else None)
            self.edges.append(lower)

    def descendants(self,roots):
        work=list(roots)
        reached=set(work)
        for i in work:
            for d in self.edges[i]:
                if d is None or d=='fixed':continue
                if d[0] not in reached:
                    reached.add(d[0])
                    work.append(d[0])
        return reached

    def read_m3(self,path):
        for key,item in json.loads((path/'index.json').read_text()).items():
            b=item['basis']
            rows=tuple(map(tuple,b['physical']))
            s=tuple(item['powers'])+(0,)*3
            meta=json.loads((path/(key+'.cuts')).read_text())
            known={int(m):SHORT[c] for m,c in meta['classes'].items()}
            self.source['m3'][key]=dict(basis=b,shifts=list(s))
            self.m3_preferred[key]=meta['preferred']
            valid={i for i in range(1<<len(rows)) if i>>s.index(1)&1 and connected(subset(rows,s,i)[0])}
            assert valid==known.keys()
            record={}
            for mask,c in known.items():
                r,t=subset(rows,s,mask)
                gid,phi,pm=self.g.match(r,t)
                record[mask]=(gid,phi,pm)
                self.reps.setdefault(gid,(key,mask))
                self.top['m3'].add(gid)
                assert kind(*self.g._data[gid])==c
            self.m3[key]=record
        self.closure()
        assert len(self.g.records)==len(self.top['m3'])

    def read_m4(self):
        db=Shared()
        for sid,sector in enumerate(db.sectors):
            b=db.families[sector['family']]
            rows=tuple(tuple(map(int,r)) for r in b['physical_momentum_rows'])
            mask=sum(1<<(i-1) for i in sector['slots'])
            typ,ops=cuts(rows,mask,[0]*14)
            if typ!='bubble':continue
            low,slopes,ka,kb=write_bubble(io.StringIO(),b,[0]*14,mask,ops[0])
            assert ka==kb==0
            self.source['m4'][sid]=dict(basis=low,shifts=slopes,op=ops[0])
            gid,phi,pm=self.g.match(low["physical"],slopes)
            # G(1,1) is external to the atlas. Group by remaining powers alone.
            self.m4[sid]=(gid,phi,pm)
            self.top['m4'].add(gid)
        self.closure()

    def tally(self,roots):
        return dict(sorted(Counter(self.kinds[i]+str(len(self.g._data[i][0])) for i in roots).items()))

    def summary(self):
        out={}
        for name,roots in self.top.items():
            res={i for i in roots if self.kinds[i]=='R'}
            out[name]=dict(roots=len(roots),direct=self.tally(roots),residual=len(res),
                           below_residual=self.tally(self.descendants(res)),
                           descendants=self.tally(self.descendants(roots)))
        return out

# Distance order in n4lo_f48_conformal/generalize.py. Vertices 4 and 5
# are respectively p and zero, with p^2 fixed to one.
DIST=((0,5),(0,4),(3,4),(3,5),(0,1),(1,5),(2,4),(2,3),(1,2),
      (2,5),(1,4),(0,2),(0,3),(1,3))
DROWS=tuple(tuple(int(a==i)-int(b==i) for i in range(5)) for a,b in DIST)
X={0,2,4,5,6,7}


def dual_index():
    dual=defaultdict(list)
    for n in (8,9,10,11):
        for slots in combinations(range(14),n):
            rows=tuple(DROWS[i] for i in slots)
            if not connected(rows):continue
            key=_signatures(rows,(0,)*n)[0]
            dual[key].append(slots)
    return dual


def dual_map(rows,shifts,dual):
    n=len(rows)
    supports=dual.get(_signatures(rows,(0,)*n)[0],())
    options=[]
    for slots in supports:
        f48=slots==tuple(range(n)) if n in (9,10) else False
        if n==8 and max(slots)<9:f48=True
        for delta in (slots if sum(shifts) else [None]):
            base=(0 if f48 else 1,0 if delta in X else 1)
            options.append((base,slots,delta))
    for (extra,_),slots,delta in sorted(options):
        target=tuple(DROWS[i] for i in slots)
        h=tuple(int(i==delta) for i in slots)
        res=_lift(rows,shifts,target,h)
        if res:
            phi,pm=res
            pm=[(1 if x>0 else -1)*(slots[abs(x)-1]+1) for x in pm]
            tag='other dual'
            if not extra:
                tag='F48 ' + ('X-shift' if delta in X else 'integer X')
                if n==10: tag='F48 plus Ak'
                if n==8: tag='F48 pinch'
            return dict(kind=tag,phi=phi,line_map=pm,delta=None if delta is None else delta+1)
    return None


def old_index():
    old=defaultdict(list)
    for path in sorted((RESULTS/'n4lo_capability/bubbles_all/families').glob('*.json')):
        f=json.loads(path.read_text())
        if f['loops']!=4:continue
        slots=[s for s in f['slots'] if s['kind']!='isp']
        rows=tuple(tuple(map(int,s['vector_over_r1..rL_p'])) for s in slots)
        slopes=tuple(s['k'] for s in slots)
        for n in range(8,len(slots)+1):
            for ids in combinations(range(len(slots)),n):
                if any(k and i not in ids for i,k in enumerate(slopes)):continue
                q=tuple(rows[i] for i in ids)
                s=tuple(slopes[i] for i in ids)
                if connected(q):
                    old[_signatures(q,s)[0]].append((path.stem,ids,len(slots),q,s))
    return old


def analyze(atlas):
    dual=dual_index()
    old=old_index()
    out={}
    for i,(q,s) in enumerate(atlas.g._data):
        if atlas.kinds[i]!='R':continue
        item=dict(dual=dual_map(q,s,dual),old={})
        for fid,ids,n,u,v in old.get(_signatures(q,s)[0],()):
            hit=_lift(q,s,u,v)
            if hit is not None:
                phi,pm=hit
                item['old'].setdefault(fid,dict(phi=phi,full=len(ids)==n,line_map=[
                    (1 if x>0 else -1)*(ids[abs(x)-1]+1) for x in pm]))
        out[i]=item
    return out


def report(a,info):
    data=a.summary()
    for k,roots in [*a.top.items(),('all',set(info))]:
        rr=set(info)&roots
        summary=data.setdefault(k,{})
        summary['dual']=dict(Counter((info[i]['dual'] or {'kind':'none'})['kind'] for i in rr))
        summary['weighted_known']=sum(bool(info[i]['old']) for i in rr)
        summary['weighted_known_full']=sum(any(c['full'] for c in info[i]['old'].values()) for i in rr)
        summary['old_ids']=sorted({fid for i in rr for fid in info[i]['old']})
    return data


def active(mask):
    return tuple(j+1 for j in range(mask.bit_length()) if mask>>j&1)


def preferred(record):
    """Literal active placements from the restoration in dressed2/placements.py."""
    db,buckets=placements.library()
    fixed=[j for j,s in enumerate(record['shifts']) if s]
    assert sum(record['shifts'])<=1
    rows=[tuple(q[:-1])+(0,q[-1]) for q in record['basis']['physical']]
    t=fixed[0] if fixed else None
    q=rows[t] if fixed else UNIT[5]
    u=UNIT[4]
    preferred=defaultdict(list)
    masks=[record['mask']]
    if fixed:masks.append(record['mask']^(1<<t))
    for mask in masks:
        ids=active(mask)
        sup=Support(tuple(rows[j-1] for j in ids)+(u,placements.sub(q,u)))
        for cid,dst in buckets.get(sup.key,()):
            hit=next(match(sup,dst),None)
            if not hit:continue
            _,pm=hit
            slots=[db.sectors[cid]['slots'][abs(j)-1]-1 for j in pm]
            for nu,k in db.dotted(cid).items():
                v=[nu[i] for i in slots]
                ix=[0]*14
                for j,power in zip(ids,v[:-2],strict=True):
                    ix[j-1]=power
                if fixed:ix[t]+=v[-1]+v[-2]-2
                preferred[tuple(ix)].append([int(k),0,v[-2:]])
            break
    return [[list(n),terms] for n,terms in sorted(preferred.items())]


@lru_cache(8192)
def _transform(phi,src_coords,dst_coords,dst_matrix):
    inv=inverse(dst_matrix)
    out=[]
    for i,j in src_coords:
        if i==j:
            r=tuple(phi[i][u]*phi[i][v] for u,v in dst_coords)
        else:
            r=_pair(phi[i],phi[j],dst_coords)
        out.append(_project(r,inv))
    return tuple(out)


def image_matrix(src,dst,phi):
    """Rows express source denominators + ISP + p² in the target coordinates."""
    _,a,M=layout(src)
    _,b,N=layout(dst)
    phi=tuple(map(tuple,phi))
    transform=_transform(phi,a,b,N)
    return tuple(_project(r,transform) for r in M)


def compose(first,second,intermediate_mask):
    """Compose signed maps retaining only slots surviving the second map."""
    _,a,pm=first
    cid,b,qm=second
    jmap=dict(zip(active(intermediate_mask),qm,strict=True))
    p=tuple((1 if s>0 else -1)*jmap[abs(s)] for s in pm if abs(s) in jmap)
    return cid,tuple(_project(r,b) for r in a),p


@lru_cache(None)
def determinant(phi):
    return canon_lib.det_int(phi)


def validate(record,mask,link,target,check_matrix=False):
    _,phi,pm=link
    phi=tuple(map(tuple,phi))
    assert abs(determinant(phi))==1 and phi[-1]==_identity(5)[-1]
    slots=active(mask)
    assert sorted(map(abs,pm))==list(active(target['mask']))
    if check_matrix:
        T=image_matrix(record['basis'],target['basis'],phi)
        assert T[-1]==_identity(15)[-1]
    for k,l in zip(slots,pm,strict=True):
        i,j=k-1,abs(l)-1
        r=record['basis']['physical'][i]
        q=target['basis']['physical'][j]
        assert _project(r,phi)==tuple((1 if l>0 else -1)*v for v in q)
        assert record['shifts'][i]==target['shifts'][j]
        if check_matrix:
            assert T[i]==_identity(15)[j]


def export(a,info):
    output=dict(records=[],m3={},m4={},source=a.source)
    rec=output['records']
    slots=[]
    for cid,b in enumerate(a.g.records):
        origin=a.reps.get(cid)
        if origin:
            key,mask=origin
            record=dict(**a.source['m3'][key],mask=mask,m3_key=key)
        else:
            mask=(1<<len(b['shifts']))-1
            record=dict(basis=b['basis'],shifts=b['shifts'],mask=mask,m3_key=None)
        src=subset(tuple(map(tuple,record['basis']['physical'])),record['shifts'],mask)
        assert src==a.g._data[cid]
        slots.append(active(mask))
        record.update(kind=a.kinds[cid],drop={},**info.get(cid,{}))
        record['preferred']=preferred(record)
        if origin:
            t=record['shifts'].index(1)
            old=[x for x in a.m3_preferred[key]
                 if sum(1<<j for j,h in enumerate(x[0]) if h>0)|(1<<t)==mask]
            assert sorted(old)==record['preferred'],(cid,old,record['preferred'])
        rec.append(record)
    checks=Counter()

    def convert(record,mask,link):
        if link is None:return None
        cid,phi,pm=link
        q=tuple((1 if v>0 else -1)*slots[cid][abs(v)-1] for v in pm)
        out=(cid,phi,q)
        check_matrix=rec[cid]['kind']=='R'
        validate(record,mask,out,rec[cid],check_matrix)
        checks['maps']+=1
        checks['slot_matrices']+=check_matrix
        return out

    for key,records in a.m3.items():
        chart=a.source['m3'][key]
        output['m3'][key]={mask:convert(chart,mask,r) for mask,r in records.items()}
    for sid,r in a.m4.items():
        chart=a.source['m4'][sid]
        output['m4'][sid]=convert(chart,(1<<len(chart['shifts']))-1,r)
    for cid,edges in enumerate(a.edges):
        entry=rec[cid]
        for j,v in zip(slots[cid],edges,strict=True):
            if v=='fixed':continue
            entry['drop'][j]=convert(entry,entry['mask']^(1<<(j-1)),v)
            checks['zero_drops']+=v is None
    checks['preferred_records']=sum(bool(r['preferred']) for r in rec)
    checks['preferred_residuals']=sum(bool(r['preferred']) and r['kind']=='R' for r in rec)
    checks['preferred_tuples']=sum(len(r['preferred']) for r in rec)
    checks['preferred_ints']=len({k for r in rec for nu,h in r['preferred'] for k,_,_ in h})
    output['checks']=dict(checks)
    output['distances']=DIST
    return output


class AtlasData:
    """Read-only transport for a canonical sector and any side pinch."""
    def __init__(self,path=OUT/'atlas.json.gz'):
        self.data=json.loads(gzip.decompress(path.read_bytes()))
        self.records=self.data['records']

    def m3(self,key,mask):
        """None denotes a zero sector, given a valid shifted source mask."""
        src=self.data['source']['m3'][key]
        fixed=1<<src['shifts'].index(1)
        if not (mask&fixed and 0<mask<1<<len(src['shifts'])):
            raise ValueError('invalid m3 mask or missing shifted slot')
        return self.data['m3'][key].get(str(mask))

    def m4(self,sid,mask=None):
        """Input chart is the first natural 5L->4L bubble image."""
        first=self.data['m4'][str(sid)]
        if mask is None:return first
        cid,_,pm=first
        s=self.data['source']['m4'][str(sid)]['shifts']
        if not 0<=mask<1<<len(s) or any(t and not mask>>j&1 for j,t in enumerate(s)):
            raise ValueError('invalid m4 mask or missing shifted slot')
        mapped=sum(1<<(abs(slot)-1) for j,slot in enumerate(pm) if mask>>j&1)
        second=self.pinch(cid,mapped)
        return None if second is None else compose(first,second,mapped)

    @lru_cache(65536)
    def pinch(self,cid,mask):
        """Mask uses actual physical slots of records[cid], including shifts."""
        chart=self.records[cid]
        full=chart['mask']
        if mask<0 or mask&~full or any(t and not mask>>j&1 for j,t in enumerate(chart['shifts'])):
            raise ValueError('invalid pinch or missing shifted slot')
        if mask==full:return cid,_identity(5),active(mask)
        lost=(full^mask).bit_length()
        first=chart['drop'][str(lost)]
        if first is None:return None
        sub,_,pm=first
        after=full^(1<<(lost-1))
        mapped=sum(1<<(abs(t)-1) for j,t in zip(active(after),pm) if mask>>(j-1)&1)
        if mapped==self.records[sub]['mask']:return first
        second=self.pinch(sub,mapped)
        return None if second is None else compose(first,second,mapped)


def verify_descendants(db):
    """Traverse independent source masks in the stored atlas, including zeros."""
    totals=Counter()
    for source in ('m3','m4'):
        for key,chart in db.data['source'][source].items():
            shifts=chart['shifts']
            fixed=sum(1<<i for i,x in enumerate(shifts) if x)
            full=(1<<len(shifts))-1
            rows=chart['basis']['physical']
            if source=='m3':
                first=db.m3(key,full)
                root,_,pm=first
            for mask in range(full+1):
                if mask&fixed!=fixed:continue
                if source=='m4':
                    link=db.m4(int(key),mask)
                    expected=connected(subset(rows,shifts,mask)[0])
                    assert (link is not None)==expected
                else:
                    mapped=sum(1<<(abs(s)-1) for j,s in enumerate(pm) if mask>>j&1)
                    second=db.pinch(root,mapped)
                    link=None if second is None else compose(first,second,mapped)
                    expected=db.m3(key,mask)
                    assert (link is None and expected is None) or link[0]==expected[0]
                if link is not None:
                    validate(chart,mask,link,db.records[link[0]])
                totals[source+('_nonzero' if link else '_zero')]+=1
    return dict(totals)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--m3',type=Path,default=M3)
    parser.add_argument('--out',type=Path,default=OUT)
    args=parser.parse_args()
    a=Atlas()
    a.read_m3(args.m3)
    a.read_m4()
    info=analyze(a)
    out=export(a,info)
    data=report(a,info)
    data['checks']=out['checks']
    data['index_sha256']=hashlib.sha256((args.m3/'index.json').read_bytes()).hexdigest()
    data['sectors_sha256']=hashlib.sha256((RESULTS/'n4lo_cf4/families/sectors.json.gz').read_bytes()).hexdigest()
    packed=gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0)
    args.out.mkdir(exist_ok=True,parents=True)
    (args.out/'atlas.json.gz').write_bytes(packed)
    data['atlas_sha256']=hashlib.sha256(packed).hexdigest()
    data['descendant_tests']=verify_descendants(AtlasData(args.out/'atlas.json.gz'))
    (args.out/'atlas_summary.json').write_text(json.dumps(data,indent=2)+'\n')
    print(len(out['records']),len(packed),data['checks'])


if __name__=='__main__':
    main()
