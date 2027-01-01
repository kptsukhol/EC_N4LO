"""Check routing, or replay exact reductions from scratch or a compact archive."""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import sys

from source import jt, jobs, chart, graph, maps, projection, interaction, sea
from restore import compare, restore
from slope_columns import verify


def coverage(glue=None):
    tables = list(glue.inputs().values()) if glue else [jobs('4q'),jobs('4g')]
    total = reused = 0
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for top in sorted(set().union(*tables)):
            dest = root/top
            dest.mkdir()
            vx, = {t[top]['vx'] if glue else graph(t[top]) for t in tables if top in t}
            folder, gid, item, r, _ = chart(top, vx, dest/'routes')
            maps(folder,gid,item,r,dest)
            count = sum(top in table for table in tables)
            total += count
            if folder != dest/'routes':
                reused += count
    print('families',total,'cached',reused,'generated',total-reused)
    assert total == {None:99,interaction:144,sea:97}[glue]


def check(folder, family, rows):
    *colors, key, top = family.split('/')
    src = jt.read(folder/'source.json')
    assert src['topology'] == top and src['scale'] == 1024 and src['rows'] > 0
    _,expected,_ = projection(rows,key,top,colors[0] if colors else None)
    assert all(src[k] == v for k,v in expected.items())
    result = jt.read(folder/'result.json')
    verify(family,folder,result,folder/'source.json')
    for field in folder.glob('*_*_*.json'):
        assert jt.read(field)['sources'] == {family:jt.sha(folder/'inputs.json')}
    ans = jt.read(folder/'answer.json')
    assert ans == dict(ids=src['ids'], source=src['source'], raw=restore(result,expected.get('divisor',1)))
    ref = jt.ROOT/'local/cache/n4lo_x40/dis/fast'/key/(top+'.json')
    matched = False
    if not colors and ref.exists():
        old = jt.read(ref)
        assert (ans['source'],ans['ids']) == (old['source'],old['ids'])
        matched = compare(ans['raw'],old['raw'])
    if colors:
        controls = jt.read(jt.ROOT/'results/lean/n4lo_x40/dis/weighted/controls.json')
        if family in controls:
            record = controls[family]
            assert (record['source'],record['divisor']) == (src['source'],src['divisor'])
            matched = compare(ans['raw'],f"({record['raw']})/{record['divisor']}")
    print(family,src['rows'],'rows,',len(result['terms']),'masters, replay OK',
          'FORCER agrees' if matched else '')
    return ans


def pack(roots):
    bundle = {}
    for root in roots:
        for answer in sorted(root.glob('4[qg]/M*/answer.json')):
            color = jt.read(answer.with_name('source.json')).get('color')
            family = (color+'/' if color else '')+str(answer.parent.relative_to(root))
            assert family not in bundle
            files = [answer, *(answer.parent/k for k in ('source.json','inputs.json','result.json')),
                     *answer.parent.glob('*_*_*.json')]
            bundle[family] = {p.name:jt.read(p) for p in files}
    if not bundle:
        raise ValueError('no completed weighted reductions')
    return gzip.compress(json.dumps(bundle,sort_keys=True,separators=(',',':')).encode(),mtime=0)


def replay(raw):
    tables = {k:jobs(k) for k in ('4q','4g')}
    out = {}
    for family, files in json.loads(gzip.decompress(raw)).items():
        key, top = family.split('/')[-2:]
        with TemporaryDirectory() as tmp:
            for name, value in files.items():
                assert Path(name).name == name and name.endswith('.json')
                jt.seal(Path(tmp)/name,value)
            out[family] = check(Path(tmp),family,tables[key].get(top,[]))
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    if len(sys.argv) == 1:
        coverage()
    elif len(sys.argv)==2:
        coverage({'--interaction':interaction,'--flavor':sea}[sys.argv[1]])
    else:
        archive, output, *roots = map(Path,sys.argv[1:])
        raw = pack(roots) if roots else archive.read_bytes()
        checked = replay(raw)
        if roots:
            archive.write_bytes(raw)
        jt.seal(output,checked)
