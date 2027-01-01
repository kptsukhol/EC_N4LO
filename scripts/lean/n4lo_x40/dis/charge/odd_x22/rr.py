"""Optional rebuild of the compact RR master ratios from Zenodo 15079434."""
import sys, hashlib, json, subprocess, tempfile
from pathlib import Path
from collections import defaultdict
# Supply the directory with tables and the directory with the existing tagged solver.
tables=Path(sys.argv[1]).resolve()
solver=Path(sys.argv[2]).resolve()
sys.path.insert(0,str(solver))
import moments as m
m.source=tables
depth={12:6,14:3,5:6,6:2,8:1,16:4,18:2,19:2}
def build(path):
    spec=path/'spec'
    spec.write_text(''.join(f'{i} {d}\n' for i,d in depth.items()))
    subprocess.run(['g++','-std=c++20',str(solver/'terms.cpp'),'-lgmpxx','-lgmp','-o',str(path/'terms')],check=True)
    for j,(file,digest) in enumerate([
      ('values-3l.m','83d70d3388232c66e367b81b8344a5f88bf94da836f49319b4e515f07221c281'),
      ('factored-values-3l.m','d5488f2cd0bc39c67e0e15bf42b63ffd5be882f091890653b80849943fa11ead')]):
        with (tables/file).open('rb') as src,(path/str(j)).open('wb') as dst:
            assert hashlib.file_digest(src,'sha256').hexdigest()==digest
            src.seek(0)
            subprocess.run([str(path/'terms'),'3','0',str(j),str(spec)],stdin=src,stdout=dst,check=True)
    bare,fac=m.read(path/'0'),m.read(path/'1')
    out={}
    for h in bare:
        assert h==next(fac)
        i,n,den=h
        assert n==(3 if i in [12,14] else 4)
        b,f=list(next(bare)),list(next(fac))
        for master,order,p in {12:[("P",6,0)],14:[("box",3,0)],5:[('B',6,0)],6:[('Z',2,0)],8:[('C',1,-1)],
                16:[('A',4,0),('E',2,-1)],18:[('X',2,0)],19:[('X_check',2,0)]}[i]:
            terms,bad=m.integrate(b,f,order,p)
            assert not m.reduce_terms(bad)
            result=defaultdict(list)
            for (k,z),v in m.reduce_terms(terms).items():
                result[k].append(f'({v})*{z}')
            out[master]={k:'+'.join(sorted(ls)) for k,ls in sorted(result.items())}
            print(master,den,out[master],flush=True)
    assert out['X']==out['X_check']
    assert out["B"]==out["P"]=={0:'(1)*1'}
    Path('rr.json').write_text(json.dumps(out,indent=2)+'\n')
with tempfile.TemporaryDirectory(dir='.') as t:
    build(Path(t).resolve())
