"""Get MPL values from the same Nikhef tables used by the tagged moments."""
import sys,os,re
from pathlib import Path
sys.path.insert(0,str(Path(os.environ["EC_HOME"])/'scripts/lean/n4lo_x31/tagged'))
import moments as m
m.source=Path(os.environ.get("X31_TAGGED","/tmp/x31-tagged"))
out=Path(sys.argv[1])
words=set(re.findall(r'G\[([012,]+)\]',re.sub(r'\s+','',''.join((out/(c+'.result')).read_text() for c in ['FFF','FFA','FAA']))))
assert max(len(w.split(',')) for w in words)==7
vars=set()
def val(w):
    a=''.join('cde'[int(i)] for i in w.split(','))
    parts=[]
    for xs,c in m.endpoint(a):
        vars.update(xs)
        parts.append('*'.join(['('+str(c)+')',*xs]))
    return '+'.join(parts) or '0'
rules=['G['+w+']->('+val(w)+')' for w in sorted(words)]
print(len(rules),vars)
assert not any(x.startswith('g') for x in vars)
(out/'constants.wl').write_text('{'+',\n'.join(rules)+'}\n')
