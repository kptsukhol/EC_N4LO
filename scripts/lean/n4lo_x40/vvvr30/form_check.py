"""Compare every coefficient of selected words with a FORM tracen calculation."""
from run import *
import tempfile
from fractions import Fraction

VARIABLES=['x','y','z','a1','b1','c1','h1','a2','b2','c2','h12','h2',
           'a3','b3','c3','h13','h23','h3']


def parse(num):
    assert NUM.fullmatch(num)
    result={}
    pairs=[(i,j) for j in range(6) for i in range(j+1) if i!=j or i>=3]
    if num=='0':
        return result
    for term in re.findall('[+-]?[^+-]+',num):
        c = -64 if term.startswith('-') else 64
        ids=[]
        degree=0
        for factor in term.lstrip('+-').split('*'):
            var,_,power=factor.partition('^')
            n=int(power or '1')
            if var[0].isdigit():
                c*=Fraction(var)**n
            elif var=='d':
                degree+=n
            else:
                ids.extend([VARIABLES.index(var)]*n)
        assert len(ids)==6 and int(c)==c
        key=degree
        for i in sorted(ids,reverse=True,key=pairs.__getitem__):
            key=key*18+i
        assert key not in result
        result[key]=int(c)
    return result


def compare(wd,word,folder):
    ref={(t,j):dict(struct.iter_unpack('<Ii',v))
         for t,j,v in rows(word,gzip.decompress((wd/f'{word}.bin.gz').read_bytes()))}
    for i,job in enumerate(JOBS):
        num=re.sub(r'[\s\\]+','',(folder/f'out{i}').read_text())
        got=parse(num)
        assert got==ref.get(job,{}),(word,job,len(got),len(ref.get(job,{})))
        print(word,job,len(got))


if __name__=='__main__':
    wd=Path(sys.argv[1]).resolve()
    for word in sys.argv[2:] or ['ABCJGABC','ABACBGCJ']:
        with tempfile.TemporaryDirectory(dir=wd) as tmp:
            p=Path(tmp)
            (p/'trace.frm').write_text(deck(word))
            subprocess.run([FORM,'-q','trace.frm'],cwd=p,check=True)
            compare(wd,word,p)
