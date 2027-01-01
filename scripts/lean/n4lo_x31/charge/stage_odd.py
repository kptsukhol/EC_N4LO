"""Assemble the signed odd real cuts from their evaluated records, using the common Euler-sum basis."""
import argparse, hashlib, json, lzma, os
from pathlib import Path

def collect(vvr_path, vrr_dir, rrr_dir, sectors, pure=None, square=None):
    vvr=json.loads(vvr_path.read_bytes())
    colors=['FFf','FAf']
    if pure:
        from constants import normalize, vvr as integrate
        square_terms=json.loads(square.read_bytes())
        for c in ('FFF','FFA','FAA'):
            path=pure/c/'series.wl'
            if path.is_file():
                colors.append(c)
                vvr[c]={'VVR':{str(k):str(v) for k,v in integrate(c,path).items()}}
        assert len(colors)>2
    out={}
    for c in colors:
        assert set(vvr[c])=={'VVR'}
        rows={'VVR':vvr[c]['VVR']}
        refs={'VVR':hashlib.sha256(vvr_path.read_bytes()).hexdigest()}
        if 'f' not in c:
            rows.update(square_terms[c])
            assert set(rows)=={'VVR','VVstarR'}
            refs['VVR']=hashlib.sha256((pure/c/'series.wl').read_bytes()).hexdigest()
            refs['VVstarR']=hashlib.sha256(square.read_bytes()).hexdigest()
        for k,path in [('RRR',rrr_dir/f'O{c}.json'),('VRR',vrr_dir/f'O{c}.json.xz')]:
            raw=path.read_bytes()
            refs[k]=hashlib.sha256(raw).hexdigest()
            data=json.loads(lzma.decompress(raw) if path.suffix=='.xz' else raw)
            assert data['unresolved']=={},(path,data['unresolved'])
            if k=='VRR':
                coverage={}
                for prefix in (['O'] if c=='FFf' else ['O','OG']):
                    src=sectors/f'{prefix}{c}.json.xz'
                    buf=lzma.decompress(src.read_bytes())
                    body=json.loads(buf)
                    coverage[src.name]=dict(sha256=hashlib.sha256(buf).hexdigest(),
                        groups=len(body),terms=sum(len(g['terms']) for g in body))
                assert data['coverage']==coverage,(path,data['coverage'])
            rows[k]=data['evaluated_part']
            # Individual reduction weights can start before the physical cut.
            for j in list(rows[k]):
                if int(j)<-6:
                    assert rows[k][j] in ("0",0),(c,k,j,rows[k][j])
                    del rows[k][j]
            if 'f' not in c:
                # The inclusive VRR masters use z5_3. Match the tagged Euler basis before assembly.
                rows[k]={j:str(normalize(v)) for j,v in rows[k].items()}
        for k,row in rows.items():
            powers=sorted(map(int,row))
            assert powers[0]>=-6 and powers==list(range(powers[0],2)),(c,k,powers)
        out[c]=dict(real=rows,sha256=refs)
    return out

if __name__=='__main__':
    assert __debug__
    res=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))/'results/lean/n4lo_x31/charge'
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('vvr',type=Path)
    p.add_argument('vrr',type=Path)
    p.add_argument('--rrr',type=Path,default=res/'rrr')
    p.add_argument('--sectors',type=Path,default=res/'vrr_sources')
    p.add_argument('--pure',type=Path,help='directory with pure-color subfolders and series.wl')
    p.add_argument('--square',type=Path,default=Path(__file__).parent/'odd-vvstar/VVstarR.json')
    args=p.parse_args()
    print(json.dumps(collect(args.vvr,args.vrr,args.rrr,args.sectors,args.pure,args.square),indent=1))
