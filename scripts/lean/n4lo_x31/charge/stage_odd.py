"""Assemble the signed odd real cuts from their evaluated records, without changing their coefficients."""
import argparse, hashlib, json, lzma, os
from pathlib import Path

def collect(vvr_path, vrr_dir, rrr_dir, sectors):
    vvr=json.loads(vvr_path.read_bytes())
    out={}
    for c in ('FFf','FAf'):
        assert set(vvr[c])=={'VVR'}
        rows={'VVR':vvr[c]['VVR']}
        refs={'VVR':hashlib.sha256(vvr_path.read_bytes()).hexdigest()}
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
    args=p.parse_args()
    print(json.dumps(collect(args.vvr,args.vrr,args.rrr,args.sectors),indent=1))
