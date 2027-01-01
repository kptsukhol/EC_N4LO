"""List checkout-relative Python, scalar-master and verified route inputs for MIT."""
from pathlib import Path
import sys
from source import jt, plans
from charge import graphs
import child4, child4_test, route3, homogeneous
from slope_columns import verify
from slope_long import depth
import restore

root = jt.ROOT
files = {Path(module.__file__).resolve() for module in sys.modules.values()
         if getattr(module,'__file__',None) and Path(module.__file__).resolve().is_relative_to(root/'scripts')}
for name in ('check','reduce','mit_sources','tasks'):
    files.add(Path(__file__).resolve().with_name(name+'.py'))
for plan, manifest in plans():
    files.add(manifest)
    files.update(plan/k for k in jt.read(manifest)['tables'])
    for row in jt.read(manifest)['parents']:
        files.update(plan/(str(row['gid'])+'.'+ext) for ext in ('route','cuts'))
data = root/'results/lean/n4lo_cf4'
files.update(data/'families'/f for f in ('registry.json','masters.json','sectors.json.gz',
                                       'series.json.gz','depths.json','int156.json','int161.json'))
files.update(data/'reuse'/f for f in ('slope_repeated.json','all_chords.json','adjoint.json.gz','adjoint_color.json'))
files.add(Path(__file__).resolve().with_name("mit_reduce.sh"))
files.add(root/'results/lean/n4lo_x40/dis/weighted/controls.json')
files.add(root/'results/lean/n4lo_x40/dis/colors/interaction.json.gz')
files.add(root/'results/lean/n4lo_x40/dis/colors/flavor.json.gz')
files.add(graphs.DATA/"4.json.gz")
for path in sorted(files):
    assert path.is_file(),path
    print(path.relative_to(root))
