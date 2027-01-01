"""Direct FORM check on representative products of the two-loop exchange."""
from pathlib import Path
import sys,subprocess,re
from source import groups
from vvrr_gluon.scalar import project,gen

def direct(path,rows):
    vertices=['p1','p2','p3','p4','k','l']
    def name(v):return ''.join(f'{a:+d}*{s}'for a,s in zip(v,vertices)if a)
    symbols=sorted({v for row in rows.values() for word in row for v in word if type(v)==tuple})
    names={v:f'r{i}'for i,v in enumerate(symbols)}
    deck=['Off Statistics;', 'Symbols d,s12,s13,s14,s23,s24,s34,t1,t2,t3,t4,u,v,z,w1,w2,w3,w4;',
          'Dimension d;','Indices a,b,c,h;','Vectors '+','.join(vertices+list(names.values()))+';']
    for i,row in rows.items():
        deck.append(f'L F{i}=0')
        for word,n in row.items():
            deck.append(f'{n:+d}*g_(1,'+','.join(names.get(x,x) for x in word)+')')
        deck.append(';')
    deck+=['tracen,1;','.sort']
    deck+=[f'id {alias}={name(v)};'for v,alias in names.items()]
    for i in range(1,5):
        deck.extend([f'id p{i}.p{i}=0;',f'id k.p{i}=t{i}/2;',f'id l.p{i}=w{i}/2;'])
        for j in range(i+1,5):deck.append(f'id p{i}.p{j}=s{i}{j}/2;')
    deck+=['id k.k=u; id l.l=v; id k.l=z/2;', '.sort']
    for key,poly in project(path,rows):
        deck.append(f'L D{key}=F{key}-({poly});')
    deck+=['Print '+','.join('D'+key for key in rows)+';','.end']
    (path/'direct.frm').write_text('\n'.join(deck)+'\n')
    p=subprocess.run([gen.FORM,'-q','direct.frm'],cwd=path,capture_output=True,text=True)
    if p.returncode:print(p.stdout[:600]);p.check_returncode()
    assert re.sub(r'\s+','',p.stdout)==''.join(f'D{i}=0;'for i in rows),p.stdout[:200]
    print('Exact direct FORM agreement on',list(rows))

if __name__=='__main__':
    rows,ds,routes=groups()
    kinds={r['bridges']:r['group'] for r in routes if 'group'in r}
    direct(Path(sys.argv[1]),{str(i):rows[str(i)]for i in kinds.values()})
