"""Collect exact independent Kira families with all pinches in the target powers."""
from collections import defaultdict
from pathlib import Path
import gzip, hashlib, json, sys, time
from collect import Double, X, basis, canonical, fmpq_mpoly, fmpq_mpoly_ctx
from flint import fmpq


class Families(Double):
    def __init__(self):
        super().__init__()
        self.ictx=fmpq_mpoly_ctx.get(['a'+str(i+1) for i in range(16)]+['unused','d'])
        self.point=(2,3,5,7,11,13,17,19,23,-39,29,31,37,41,43,47,53,7)
        assert self.linear(self.sq(self.q))(*self.point)==1

    def independent(self,ds):
        den=tuple(dict.fromkeys(ds))
        k,info=self.basis(den)
        if k is not None:
            for i,c in info:
                new=list(ds)
                new.remove(den[i-1])
                if k:new.append(den[k-1])
                for key,mat,w in self.independent(tuple(sorted(new))):
                    yield key,mat,w*c
            return
        key,mat=canonical(ds,0 if X in ds else None)
        yield key,mat,fmpq(1)

    def families(self,inputs):
        grouped=defaultdict(list)
        for i,row in enumerate(inputs):
            if row['num']=='0':continue
            ds=tuple(sorted([X]+[tuple(v) for v in row['den']]))
            assert canonical(ds,0)[0]==ds
            pieces=defaultdict(int)
            for key,mat,c in self.independent(ds):
                pieces[key,mat]+=c
            for (key,mat),c in pieces.items():
                if c:grouped[key].append((i,mat,c))
        self.basis.cache_clear()
        return grouped

    def encode(self,inputs,ds,rows):
        den=tuple(dict.fromkeys(ds))
        k,(extra,subst)=self.basis(den)
        assert k is None and len(den)+len(extra)==16 and len(subst)==18
        # q^2=1 leaves sixteen independent quadratic forms plus d.
        change=tuple(self.ictx.from_dict(a.to_dict()) for a in subst)
        out=self.ictx.constant(0)
        values=tuple(self.linear(self.sq(v))(*self.point) for v in den+extra)+(0,7)
        ref=0
        for j,mat,c in rows:
            num=fmpq_mpoly(inputs[j]['num'],self.ctx)
            ref+=c*num(*(v(*self.point) for v in self.change(mat)))
            if mat==basis:
                tr=change
            else:
                tr=tuple(v.compose(*change) for v in self.change(mat))
            out+=c*num.compose(*tr)
        assert out(*values)==ref
        exps=out.degrees()
        assert int(exps[-2])<=0 and int(exps[-1])<=4
        src=[[j,mat,str(c)] for j,mat,c in rows]
        return dict(den=den,pow=[ds.count(v) for v in den],extra=extra,src=src,
                    terms=len(out),num=str(out).replace(' ',''))


def main(w,ch):
    s=Families()
    start=time.monotonic()
    with gzip.open(w/ch/'projected.json.gz','rt') as f: rows=json.load(f)
    grouped=s.families(rows)
    print(ch,'families',len(grouped),'routes',sum(map(len,grouped.values())),flush=True)
    name='families.jsonl.gz'
    digest=hashlib.sha256()
    terms=total=zeros=0
    with (w/ch/name).open('xb') as file, gzip.GzipFile(filename='',mode='wb',fileobj=file,compresslevel=2,mtime=0) as out:
        for j,(ds,rr) in enumerate(sorted(grouped.items())):
            a=s.encode(rows,ds,rr)
            line=(json.dumps(a,separators=(',',':'))+'\n').encode()
            terms+=a['terms']
            zeros+=int(a['terms']==0)
            total+=len(line)
            digest.update(line)
            out.write(line)
            if j%100==0:print(ch,j,terms,total,file.tell(),round(time.monotonic()-start,1),flush=True)
    print(ch,'terms',terms,'zeros',zeros,'raw',total,'sha256',digest.hexdigest(),'seconds',round(time.monotonic()-start,2),flush=True)


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]),sys.argv[2])
