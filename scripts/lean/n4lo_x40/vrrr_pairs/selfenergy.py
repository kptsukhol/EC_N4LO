"""Trace the exchange subset with one bubble and four distinct external invariant masses."""
from pathlib import Path
import json,re,subprocess,sys
from source import sources,diagrams,basis
from project import square,form,invariants


def short(v):
    assert min(square(v))>=0 and not v[-1]
    return 'p'+''.join(str(i+1) for i,a in enumerate(v) if a)


def select():
    trees=[{i:(A,S,den) for i,A,S,den in diagrams(t,False)} for t in basis[:5]]
    for ident,word,den,factor in sources():
        if 'cC' not in ident or len(set(map(square,den)))!=6: continue
        _,_,right,t=ident.split('.')
        j=word.index('c')
        P=word[j-1]
        assert word[j+2]=='c' and word[j+3]==P
        reduced=word[:j]+word[j+4:]
        B,T,ds=trees[int(t)-1][right]
        assert reduced[-len(T):]==T[::-1] and den[-3:]==ds
        rem=[short(v) for v in den if not v[-1]]
        rem.remove(short(P))
        assert len(rem)==6 and rem.count(short(P))==2
        sign=factor
        for v in reduced:
            if type(v)==tuple and v!=square(v):sign=-sign
        yield ident,sign,tuple(short(v) if type(v)==tuple else v for v in reduced),rem,short(P)


def main(work):
    selected=list(select())
    assert len(selected)==50
    names=sorted(set(v for _,_,word,_,_ in selected for v in word if v[0]=='p'))
    lines=['Off Statistics;','Symbols d,'+','.join(invariants[:10])+';','Dimension d;','Indices a,b,h;','Vectors '+','.join(names)+';']
    for i,(_,factor,word,_,_) in enumerate(selected):
        lines.append(f'L F{i}={factor}*g_(1,'+','.join(word)+');')
    lines+=['tracen,1;','.sort']
    for v in names:
        if len(v)>2:lines.append('id '+v+'='+'+'.join('p'+x for x in v[1:])+';')
    lines.extend(f'id p{i}.p{i}=0;' for i in range(1,6))
    lines.extend(f'id p{x[1]}.p{x[2]}={x}/2;' for x in invariants[:10])
    lines+=['.sort','Format 255;']
    for i in range(len(selected)):
        lines.append(f'#write <self.txt> "@%E", F{i}')
    (work/'self.frm').write_text('\n'.join(lines+['.end','']))
    subprocess.run([form,'-q','self.frm'],cwd=work,check=True)
    polynomials=re.sub(r'[\s\\]+','',(work/'self.txt').read_text()).split('@')[1:]
    assert len(polynomials)==50
    rows=[]
    for i,((ident,_,_,den,ins),p) in enumerate(zip(selected,polynomials)):
        assert re.fullmatch(r'(?:s[1-5][1-5]|[0-9d+*/^()-])+',p)
        rows.append(dict(id=ident,den=[s[1:] for s in den],insertion=ins[1:],num=p))
    print([(i,r['id'],len(r['num'])) for i,r in enumerate(rows) if r['num']!='0'])
    (work/'self.json').write_text(json.dumps(rows))

if __name__=='__main__':
    main(Path(sys.argv[1]).resolve())
