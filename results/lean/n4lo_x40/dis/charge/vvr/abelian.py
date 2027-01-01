"""Recover all 60 abelian words, including both endpoint current placements and the Ward test."""
from pathlib import Path
import json, os,sys
base=Path(os.environ.get('BASE','/tmp/x31-vvr'))
v=Path(os.environ.get('EC_COLOR','/tmp/x31-vvrcolor'))
home=Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))
sys.path.insert(0,str(home/'scripts/lean/n4lo_x31/vvr_color'))
import gluons
from map import reduce_map,prepare
gluons.chords=lambda word:{'FFF':8}
work=Path('abelian').resolve()
work.mkdir()
source=work/'source.json'
source.symlink_to(base/'source.json')
rows=[r for ward in [False,True] for r in gluons.double_chord(source,ward)]
assert len(rows)==len({r['id'] for r in rows})
print('FFF',len(rows),'including Ward',flush=True)
mapped=reduce_map(rows,work)
(work/'fixed.json').write_text(json.dumps(mapped,separators=(',',':'))+'\n')
prepare(work,mapped,[base/k for k in ['fixed','close1','basis']]+[v/k for k in ['fs','fsclose','gl','glclose']])
