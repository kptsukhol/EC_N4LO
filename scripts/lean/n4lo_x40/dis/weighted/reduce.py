"""Reduce one four-loop DIS family with the JTJ series backend and verify its raw sum."""
from pathlib import Path
import os
import resource
import shutil
import subprocess
import sys
import time

from source import prepare, jt
from slope_long import depth
from slope_columns import verify
from restore import restore, compare


def reduce(root, key, top, color=None):
    start = time.monotonic()
    folder, gid, prefix, source = prepare(root, key, top, color)
    dest = prefix.parent
    four = Path(os.environ.get('DIS_JET4', jt.WORK/'jet4')).resolve(strict=True)
    three = Path(os.environ.get('DIS_SERIES2', jt.ROOT/'local/cache/n4lo_qff/full48/tools/series2')).resolve(strict=True)
    os.environ.setdefault('CF4_SHIFT', '/tmp/cf4_compiled/jet')
    os.environ.setdefault('CF4_PREPARE', '/tmp/cf4_compiled/jet.py')
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    assert 1 <= workers <= 4
    os.environ['LOWER3_BYTES'] = str(min(v for v in (soft,hard,3500000000 if workers==1 else 1800000000) if v != resource.RLIM_INFINITY))
    signature = {str(f):jt.sha(f) for f in (four, three, Path(os.environ['CF4_SHIFT']),
                 Path(os.environ['CF4_PREPARE']), dest/'source.json', prefix.with_suffix('.route'),
                 folder/f'{gid}.cuts', folder/'registry.json', folder/'lower.route')}
    jt.seal(dest/'inputs.json', signature)
    family = (color+'/' if color else '')+key+'/'+top
    before = time.monotonic()

    def field(p, n):
        d = 734 if p == jt.CONTROL else 819781
        tag = f'{p}_{d}_{n}'
        upper = dest/tag
        receipt = dest/(tag+'.json')
        if receipt.exists():
            saved = jt.read(receipt)
            assert (saved['p'], saved['d'], saved['N']) == (p,d,n)
            assert saved['sources'] == {family:jt.sha(dest/'inputs.json')}
            return receipt
        if shutil.disk_usage(dest).free < 6 * 2**30:
            raise OSError('low scratch space')
        if not upper.exists():
            with (dest/(tag+'.log')).open('w') as log:
                subprocess.run([four, prefix, str(p), str(d), str(n), upper],
                               stdout=log, stderr=subprocess.STDOUT, check=True)
        stats = jt.inspect(upper,p,d,n)
        assert stats['path'] == str(prefix) and stats['raw'] == stats['kept'] == source['rows']
        lower = dest/'lower'
        jt.lower3(folder/'registry.json', folder/'lower.route', three, workers, lower, [upper])
        normalized = lower/tag/'normalized.json'
        data = jt.read(normalized)
        inputs = normalized.parent/'inputs.json'
        assert data['input_sha256'] == jt.sha(inputs) and data['registry'] == jt.sha(folder/'registry.json')
        stages = jt.read(inputs)
        assert stages['parents'] == {str(prefix):stats} and set(stages['results']) == set(stats['lower'])
        direct = list(jt.contributions(folder, jt.read(folder/'parents.json'), gid,
                                       (upper/'master').read_bytes(), p, d, n))
        assert len(direct) == stats['master']
        img = dict(p=p, d=d, N=n, sources={family:jt.sha(dest/'inputs.json')}, summary=jt.sha(dest/'source.json'),
                   lower=jt.sha(normalized), master=jt.sha(upper/'master'), normalized=data['normalized']+direct)
        img['normalized'] = jt.merge(img)
        assert img['normalized'] and all(not k for m,k,v in img['normalized'])
        for k, v in stages['results'].items():
            output = lower/tag/(k+'.out')
            assert jt.sha(output) == v['output'] == data['files'][str(output)]
            assert v['sources'] == {str(upper/k):jt.sha(upper/k)}
        jt.seal(receipt, img)
        # Only drop consumed per-field transfers, retaining their hashes and both reduced outputs.
        for k in stats['lower']:
            assert k.isdecimal() and (upper/k).resolve(strict=True) == upper/k
            (upper/k).unlink()
        print('field', tag, len(img['normalized']), round(time.monotonic()-before,2), flush=True)
        return receipt

    control = field(jt.CONTROL,1)
    saved = dest/f'{jt.PRIMES[0]}_819781_80.json'
    initial = 96 if top in ('Mno2','Mno1') and not saved.exists() else 80
    first = field(jt.PRIMES[0], initial)
    image = jt.read(first)
    pairs = jt.fit(dict(image,normalized=jt.normalize(image)))
    if all(pair and sum(map(len,pair))+5 <= initial for _,_,pair in pairs):
        short = depth(image)
        files = [first]+[field(p,short) for p in jt.PRIMES[1:]]
    else:
        # Keep the short first field as a replay against a longer second field.
        second = field(jt.PRIMES[1],initial+16)
        short = depth(jt.read(second))
        assert short <= initial
        files = [second,first,field(jt.PRIMES[2],short)]
    # depth() has already left >=6 surplus coefficients in every short field.
    # Enable the alternative numerator basis for large CRT coefficients. Keep
    # the independent scalar control and replay every term of every field.
    assert min(jt.read(f)['N'] for f in files[1:]) >= short
    result = jt.record(files,control,reserve=1)
    hashes = dict(zip(result['primes'], result['inputs'], strict=True))
    result['primes'] = list(jt.PRIMES)
    result['inputs'] = [hashes[p] for p in jt.PRIMES]
    assert result['shapes'] == [family]
    result['J_G'] = {str(int(k)+1):v for k,v in result['J_G'].items()}
    result['convention'] = 'DIS G4 after removing spectator B(1,1), master coefficients in d-4'
    jt.seal(dest/'result.json',result)
    verify(family, dest, jt.read(dest/'result.json'), dest/'source.json')
    raw = restore(result,source.get('divisor',1))
    answer = dict(ids=source['ids'],source=source['source'],raw=raw)
    print('reduced', family, len(result['terms']), 'masters', round(time.monotonic()-before,2),
          's, total', round(time.monotonic()-start,2), 's', flush=True)
    reference = jt.ROOT/'local/cache/n4lo_x40/dis/fast'/key/(top+'.json')
    if color is None and reference.is_file():
        ref = jt.read(reference)
        assert (ref['ids'],ref['source']) == (answer['ids'],answer['source'])
        compare(raw,ref['raw'])
        print('exact FORCER agreement',family,flush=True)
    jt.seal(dest/'answer.json',answer)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    reduce(Path(sys.argv[1]).resolve(), *sys.argv[2].split('/'), *sys.argv[3:])
