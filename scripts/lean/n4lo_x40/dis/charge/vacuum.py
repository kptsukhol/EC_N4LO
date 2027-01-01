"""Generate the two-current MS-bar polarization through three loops in Feynman gauge."""
from pathlib import Path
import subprocess, tempfile, os
here=Path(__file__).resolve().parent
home=Path.home()/'programs'
form=os.environ.get('FORM',home/'form/bin/form')
forcer=Path(os.environ.get('FORCER',home/'forcer')).resolve()


def term(word):
    """Fix current M, insert N at all positions and enumerate ordered pairings."""
    v, trace = [],[]
    n=len(word)
    for i,b in enumerate(word):
        other={'M':'Q','N':'-Q','a':f'p{n+1}','b':f'p{n+2}','c':f'p{n+3}'}[b]
        if b in word[:i]:
            other='-'+other
        pi=f'p{i+1}'
        v.append(f'vx(-p{i or n},{pi},{other})')
        trace.extend(['i'+b if b in 'abc' else 'im',pi])
    chords=word.replace('M','').replace('N','')
    weight={'':'1', 'aa':'1','aabb':'1','abba':'1','abab':'1-aa/2','abc':'aa/2'}[chords]
    if chords=='abc':
        v.append('vx(-p6,-p7,-p8)')
        v.append('(d_(ia,ib)*(p6(ic)-p7(ic))+d_(ib,ic)*(p7(ia)-p8(ia))+d_(ic,ia)*(p8(ib)-p6(ib)))')
    v.extend([f'1/p{i+1}.p{i+1}' for i in range(n+len(set(chords)))])
    return '+('+weight+')*g_(1,'+','.join(trace)+')*'+'*'.join(v)+'\n'


def total(chords):
    return ''.join(term('M'+w[:j]+'N'+w[j:]) for w in chords for j in range(len(w)+1))


def generate():
    shifted=total(['aa']).replace('*vx(-p4,p1,Q)','*ex(p5)*vx(-p4,p1,Q)')
    assert shifted.count('ex(p5)')==3
    return '''#-
Off Statistics;
#include- forcer.h
S aa,dd;
Dimension dd;
I im,ia,ib,ic;
L JJ0=
'''+total([''])+''';
L JJ1=
'''+total(['aa'])+''';
L JJ2=
'''+total(['aabb','abba','abab','abc'])+''';
L JJb=
'''+shifted+''';
L JJl=
'''+shifted.replace(',ia,',',p5,').replace('*ex(p5)','*ex(p5)/p5.p5')+''';
tracen,1;
contract;
id dd=4-2*ep;
.sort
#call Forcer(msbarexpand=5,polyratfunexpand=off,keepzeta2)
.sort
#do k={0,1,2,b,l}
#write <JJ`k'.txt> "%E",JJ`k'
#enddo
.end
'''


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as path:
        root=Path(path)
        (root/'forcer.h').symlink_to(forcer/'forcer.h')
        (root/'forcer').symlink_to(forcer/'forcer')
        (root/'vacuum.frm').write_text(generate())
        subprocess.run([form,'-q','vacuum.frm'],cwd=root,check=True)
        assert (root/'JJl.txt').read_text().strip() == '0'
        for key in '012b':
            name=f'JJ{key}.txt'
            lines=(root/name).read_text().splitlines()
            (here/name).write_text(''.join(line.rstrip()+'\n' for line in lines))
