"""Accept spin.cpp ISP files with precombined d polynomials and retain exact rational functions."""
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import subprocess
if __package__:
    from .fast import FORM,FORCER,templates,direct_header
else:
    from fast import FORM,FORCER,templates,direct_header


def as_rat(work,topology,source):
    path=Path(source).resolve(strict=True)
    with path.open('rb') as f:
        first=f.readline()
        if first.strip()==b'0' and not f.read(1):
            out=work/f'{topology}.zero.inc'
            out.write_text('+0\n')
            return out.resolve()
        if first.startswith(b'+rat('):
            return path
        if not first.startswith(b'+('):
            raise ValueError(f'expected spin.cpp output, got {first[:80]} in {path}')
        out=work/f'{topology}.packed.inc'
        f.seek(0)
        with out.open('wb') as g:
            for line in f:
                if not line.startswith(b'+(') or b')/128' not in line:
                    raise ValueError(f'invalid coefficient {line[:80]}')
                g.write(line.replace(b'+(',b'+rat(').replace(b')/128',b',128)').replace(b'*d^',b'*(4-2*ep)^'))
    return out.resolve()


def chunks(path,folder,name,limit):
    if path.stat().st_size<=limit:
        yield path
        return
    with path.open('rb') as f:
        number=0
        while data:=f.read(limit):
            if not data.endswith(b'\n'):
                data+=f.readline()
            dest=folder/f'{name}.{number}.inc'
            dest.write_bytes(data)
            yield dest.resolve()
            number+=1


def reduce_isp(work,files,*,scheme='msbar',depth=4,chunk_bytes=16<<20):
    """Return a single Laurent series, adding the mapped input files before IBP."""
    work=Path(work)
    work.mkdir(parents=True,exist_ok=True)
    if scheme not in ('msbar','gscheme') or depth not in range(10) or not files:
        raise ValueError('unsupported FORCER option or empty input')
    if chunk_bytes<=0:
        raise ValueError('chunk_bytes must be positive')
    with TemporaryDirectory(dir=work) as folder:
        return _reduce(work,files,scheme,depth,chunk_bytes,Path(folder))


def _reduce(work,files,scheme,depth,chunk_bytes,folder):
    loops={}
    for family in templates().values():
        for free,_,name,_,_ in family:
            assert loops.setdefault(name,len(free)-1)==len(free)-1
    opts=f'{scheme}expand={depth},polyratfunexpand=off'+(',keepzeta2' if scheme=='msbar' else '')
    lines=['#-','Off Statistics;','#include direct.h','S lab;','PolyRatFun rat;']
    parts=[]
    for name,source in files.items():
        path=as_rat(folder,name,source)
        for piece in chunks(path,folder,name,chunk_bytes):
            tag='Part'+str(len(parts))
            lines.extend([f'L {tag}=0',f'#include {piece}',';','.sort',f'Hide {tag};','.sort'])
            parts.append((tag,name))
    tags=','.join(tag for tag,_ in parts)
    lines.extend([f'Unhide {tags};','.sort',f'Drop {tags};','L DIS=0'])
    for tag,name in parts:
        lines.append(f'+order^{loops[name]}*{name}*{tag}')
    lines.extend([';','.sort','PolyRatFun;','.sort',f'#call Forcer({opts})','.sort',
                  '#write <answer.txt> "%E",DIS','.end'])
    (work/'reduce.frm').write_text('\n'.join(lines)+'\n')
    (work/'direct.h').write_text(direct_header())
    (work/'answer.txt').unlink(missing_ok=True)
    with (work/'reduce.log').open('w') as log:
        ret=subprocess.run([FORM,'-p',f'{FORCER}:{FORCER}/forcer','-t','.','reduce.frm'],cwd=work,stdout=log,stderr=subprocess.STDOUT)
    if ret.returncode or 'WARNING:' in (work/'reduce.log').read_text():
        raise RuntimeError(f'FORCER failed, see {work}/reduce.log')
    ans=re.sub(r'[\s\\]+','',(work/'answer.txt').read_text())
    if not re.fullmatch(r'(?:[0-9+*/^()-]|ep|lab|z)+',ans):
        raise RuntimeError(f'incomplete reduction, see {work}/answer.txt')
    return ans
