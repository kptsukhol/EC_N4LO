"""Two-loop current interference with the two independent tagged Born spin tensors."""
import sys, json, subprocess, re, shutil
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31'/'vvr'))
import source as s

def main(original,dest):
    rows=json.loads(original.read_text())
    tree={r['id']:r for r in rows}
    words=sorted({r['id'].split(':')[0] for r in rows})
    assert len(words)==60
    deck=['Off Statistics;', 'Symbols d,x,y,z,h1,h2,h12,a1,a2,b1,b2,c1,c2;',
          'Dimension d;', 'Indices mu,nu,rho;', 'Vectors '+','.join(s.P)+',t1,...,t6;']
    for i,w in enumerate(words):
        for tag in (1,2):
            trace=s.trace(w,'GJ' if tag==1 else 'JG',1)
            if tag==2:
                assert trace.endswith(',p2,mu,t6,p1)')
                trace=trace[:-4]+',p2)'
            deck.append(f'L F{tag}={trace};')
        deck+=['tracen,1;', '.sort']
        for j,v in enumerate(s.route(w),1):
            deck.append(f'id t{j}={s.vector(v)};')
        deck.extend(['if (expression(F1)); id t6=p1+p3; endif;',
                     'if (expression(F2)); id t6=-p2-p3; endif;',
                     'id p1.p1=0; id p2.p2=0; id p3.p3=0;',
                     'id p1.p2=x/2; id p1.p3=y/2; id p2.p3=z/2;',
                     'id k.k=h1; id l.l=h2; id k.l=h12/2;',
                     'id p1.k=a1/2; id p2.k=b1/2; id p3.k=c1/2;',
                     'id p1.l=a2/2; id p2.l=b2/2; id p3.l=c2/2;',
                     '.sort','Format 255;'])
        for j in (1,2):
            deck.append(f'#write <t{i}x{j}> "%E",F{j}')
        deck+=['Drop;', '.sort']
    deck.append('.end')
    (dest/'trace.frm').write_text('\n'.join(deck)+'\n')
    form=shutil.which('form') or str(Path.home()/'programs/form/bin/form')
    subprocess.run([form,'-q','trace.frm'],cwd=dest,check=True)
    out=[]
    for i,w in enumerate(words):
        for j,order in enumerate(['GJ','JG'],1):
            num=re.sub(r'[\s\\]+','',(dest/f't{i}x{j}').read_text())
            assert re.fullmatch(r'(?:[0-9*^+\-/dxyz]|h12?|h2|[abc][12])+',num)
            if j==1:assert tree.get(w+':GJ:1',{'num':'0'})['num']==num
            if num!='0':
                den=s.route(w)+s.route(order)+[(0,0,0,1,0),(0,0,0,0,1)]
                out.append(dict(id=w+':'+order+':1',tag=1,colors={f'T1{j}':8},den=den,num=num))
    print(len(out),Counter(next(iter(row['colors'])) for row in out))
    (dest/'source.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

if __name__=='__main__':main(*map(Path,sys.argv[1:]))
