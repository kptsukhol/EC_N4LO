"""Generate an unshifted DIS parent using a verified four-loop JTJ routing."""
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import os
import subprocess
import sys

DIS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DIS))
from batch import jobs
from colors.exchange import identity
from colors import adjoint, interaction, sea
from compact import source, sectors
from forcer.backend import route, templates
sys.path.insert(0, str(DIS/'forcer'))
from maps import check
sys.path.insert(0, str(DIS.parents[1]/'n4lo_cf4/reuse'))
import slope_batch as jt
import bubble



def plans():
    if (jt.ROUTE/'parents.json').is_file():
        yield jt.ROUTE, jt.MANIFEST
    base = jt.WORK.parent/'slope_compare'
    for name, digest in jt.read(jt.MANIFEST.with_name('slope_repeated.json')).items():
        for root in (base, base/'geometry', jt.WORK/'repeated'):
            mf = root/name/'manifest.json'
            if mf.exists() and jt.sha(mf) == digest:
                yield mf.parent/'routes', mf
                break


def edges(top, vx):
    out, = {v for group in templates().values() for free,v,name,graph,_ in group
            if name == top and graph == vx and len(free) == 5}
    return out


def new_chart(top, vx, dest):
    """Ordinary four-loop family with a virtual unit bubble on Q."""
    import child4, child4_test, route3
    rows = tuple(dict.fromkeys(edges(top, vx)))[1:]
    physical = tuple((*v[1:], v[0]) for v in rows)
    basis, _, _ = bubble._reduced_basis(physical)
    r = route(rows)
    assert r.topology == top and r.vx == vx
    item = dict(name=top, basis=basis, shifts=[0]*len(rows), history=[[0,0]])
    dest.mkdir(exist_ok=True)
    jt.seal(dest/'parents.json', [item])
    if not (dest/'lower.route').exists():
        child4.run(dest/'parents.json',dest)
        lower = jt.read(dest/'registry.json')
        with (dest/'lower.route').open('x') as out:
            print(len(lower),file=out)
            for gid, child in enumerate(lower):
                route3.chart_config(child,gid,out)
            print('END',file=out)
    child4_test.run(dest/'parents.json', dest, [])
    counts = Counter(jt.read(dest/'0.cuts')['routes'].values())
    return dest, 0, item, r, dict(route_sha256=jt.sha(dest/'0.route'), sectors=dict(counts))


def chart(top, vx, dest):
    for folder, mf in plans():
        manifest = jt.read(mf)
        assert jt.sha(folder/'parents.json') == manifest['tables']['parents.json']
        for gid, item in enumerate(jt.read(folder/'parents.json')):
            physical = tuple(map(tuple, item['basis']['physical']))
            r = route([(v[-1], *v[:-1]) for v in physical])
            if r.topology != top or r.vx != vx:
                continue
            entry = manifest['parents'][gid]
            assert item['history'] == [[0, 0]] and not any(item['shifts'])
            assert entry['gid'] == gid and entry['name'] == item['name']
            for file, digest in manifest['tables'].items():
                assert jt.sha(folder/file) == digest
            for ext in ('route', 'cuts'):
                assert jt.sha(folder/f'{gid}.{ext}') == entry[ext+'_sha256']
            return folder, gid, item, r, entry
    return new_chart(top, vx, dest)


def maps(folder, gid, item, r, dest):
    physical = tuple(map(tuple, item['basis']['physical']))
    basis, coords, inv = bubble._reduced_basis(physical)
    assert basis == item['basis']
    # p_i in the Clifford words are directed. Only denominators lose their sign.
    v = {0: (0, 0, 0, 0, 1)}
    for name, row in zip(r.p, physical, strict=True):
        v[int(name.lstrip('-p'))] = tuple(-x for x in row) if name.startswith('-') else row
    assert len(v) == len(physical)+1
    aliases = edges(r.topology, r.vx)
    for i, row in enumerate(aliases):
        # The incidence graph can have repeated momenta. The first alias
        # carries every occurrence in both the trace and its denominator.
        first = v[aliases.index(row)]
        assert v.setdefault(i, first) == first
    matrix = basis['matrix'] + [[0]*14+[1]]
    dot = {}
    with (dest/'dots').open('w') as out:
        for i, j in combinations_with_replacement(range(len(v)), 2):
            pair = bubble._pair(v[i], v[j], coords)
            a = bubble._project(pair, inv)
            assert all(type(t) is int for t in a) and bubble._project(a, matrix) == pair
            dot[i,j] = [a[-1], *a[:-1]]
            print(i, j, *dot[i,j], file=out)
    check(dot, r.vx)
    active = set(map(int, jt.read(folder/f'{gid}.cuts')['routes']))
    assert active == set(sectors(r.vx, dest/'dots'))
    (dest/'masks').write_text(''.join(str(int(i in active)) for i in range(1<<len(physical))))


def graph(rows):
    vx, = {route(list(dict.fromkeys(lines))+photons).vx for _,_,lines,photons in rows}
    return vx


def projection(rows,key,top,color):
    if color and color.startswith(("cB","cV")):
        from charge import graphs
        return graphs.projection(key,top,color)
    if color and color.startswith('sea'):
        return sea.projection(key,top,color)
    if color in ('intFFAA','intFAAA','intQFA'):
        return interaction.projection(key,top,color)
    if color == 'adjoint':
        vx = set(adjoint.vertices(adjoint.groups(key)[top]))
        if rows:
            vx.add(graph(rows))
        vertex, = vx
        return vertex, *adjoint.identity(rows,key,top)
    return graph(rows), *identity(rows,key,color)


def prepare(root, key, top, color=None):
    assert __debug__ and key in ('4q','4g')
    dest = (root/color if color else root)/key/top
    dest.mkdir(parents=True, exist_ok=True)
    glue = color in ('intFFAA','intFAAA','intQFA') or bool(color and color.startswith(('sea','cB','cV')))
    rows = [] if glue else jobs(key).get(top,[])
    vx, meta, weights = projection(rows,key,top,color)
    folder, gid, item, r, entry = chart(top, vx, dest/'routes')
    prefix = dest/str(gid)
    trace = Path(os.environ.get('DIS_TRACE', root/'trace'))
    if glue:
        kernel = Path(os.environ.get('DIS_GLUE', trace.with_name('glue')))
        meta['kernel']=jt.sha(kernel)
    record = dest/'source.json'
    if not record.exists():
        maps(folder, gid, item, r, dest)
        with (dest/'words').open('w') as out:
            if glue:
                out.write(weights.decode())
            elif color == 'adjoint':
                adjoint.emit(rows,key,top,weights,out)
            else:
                source(rows, key, out, weights)
        plan = folder/f'{gid}.route'
        prefix.with_suffix('.route').symlink_to(plan)
        cmd = [trace, dest/'dots', dest/'masks', prefix]
        with (dest/'words').open() as inp:
            if glue:
                # Stream the expanded words. Some gluon families exceed 6 million terms.
                with subprocess.Popen([kernel,meta['mode']] if 'mode' in meta else [kernel],stdin=inp,stdout=subprocess.PIPE) as pipe:
                    with pipe.stdout:
                        count=int(subprocess.check_output(cmd,stdin=pipe.stdout))
                    if pipe.wait():
                        raise RuntimeError('Yang-Mills tensor contraction failed')
            else:
                count = int(subprocess.check_output(cmd, stdin=inp))
        assert count > 0
        jt.seal(record, dict(meta, topology=top, chart=item['name'], signed=r.p,
                            trace=jt.sha(trace), rows=count, scale=1024,
                            hashes={f:jt.sha(dest/f) for f in ('words','dots','masks',f'{gid}.zst')}))
    saved = jt.read(record)
    assert all(saved[k] == v for k,v in meta.items())
    assert saved['chart'] == item['name'] and saved['topology'] == top and saved['trace'] == jt.sha(trace)
    assert jt.sha(prefix.with_suffix('.route')) == entry['route_sha256']
    assert all(jt.sha(dest/f) == h for f,h in saved['hashes'].items())
    print('source', key, top, saved['rows'], entry['sectors'], flush=True)
    return folder, gid, prefix, saved


if __name__ == '__main__':
    prepare(Path(sys.argv[1]).resolve(), *sys.argv[2].split('/'))
