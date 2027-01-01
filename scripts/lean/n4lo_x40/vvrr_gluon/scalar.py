"""FORM Dirac ordering and Wick contractions for four real cuts, two virtual loops."""
from pathlib import Path
import importlib.util
import re
import subprocess
import sys

here=Path(__file__).resolve().parent
# The six-body generator resolves its own gluon/source.py relative to six/.
sys.path.insert(0,str(here.parent/'six'))
spec=importlib.util.spec_from_file_location('trace_generate',here.parent/'six/trace/generate.py')
gen=importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)
sys.path.remove(str(here.parent/'six'))


def project(work,groups):
    """Yield key, polynomial for each key -> Counter(word -> integer weight)."""
    work=work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    patterns={}
    with (work/'source').open('w') as f:
        for key,terms in groups.items():
            assert re.fullmatch(r'\S+',key)
            print(key,len(terms),file=f)
            for word,n in terms.items():
                assert len(word)==20 and all(word.count(a)==2 for a in 'abch')
                it=iter('t'+str(i) for i in range(12))
                pattern=tuple(v if isinstance(v,str) else next(it) for v in word)
                vectors=[x for v in word if not isinstance(v,str) for x in v]
                assert len(vectors)==72 and all(type(x)==int for x in vectors)
                print(patterns.setdefault(pattern,len(patterns)),n,*vectors,file=f)
    if not patterns:
        for key in groups:
            yield key,'0'
        return
    with (work/'trace.frm').open('w') as f:
        gen.generate(f,patterns)
    subprocess.run([gen.FORM,'-q','trace.frm'],cwd=work,check=True)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wno-return-type',
                    '-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',
                    here/'contract.cpp','-o',work/'contract'],check=True,cwd=work)
    with subprocess.Popen([work/'contract'],cwd=work,stdout=subprocess.PIPE,text=True) as proc:
        for key in groups:
            idx,poly=proc.stdout.readline().strip().split()
            assert idx==key and re.fullmatch(r'[0-9dsvtuwz*+^/\-]+',poly)
            yield key,poly
        assert not proc.stdout.read(1) and proc.wait()==0
