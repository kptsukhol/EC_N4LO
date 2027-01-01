"""Reduce one staged spin.cpp polynomial in a private Slurm scratch directory."""
from pathlib import Path
import hashlib
import json
import re
import sys

from forcer import backend, fast, packed


def main(manifest, family, work, wrapper, forcer):
    key, top = family.split('/')
    record = json.loads(Path(manifest).read_text())[family]
    work = Path(work).resolve(strict=True)
    poly = work / 'poly'
    answer = work / 'answer.json'
    if answer.exists():
        raise FileExistsError(answer)
    if not re.fullmatch(r'[1-4][qg]', key) or not re.fullmatch(r'M[a-zA-Z0-9]+', top):
        raise ValueError(f'invalid family {family}')
    ids = record['ids']
    if (not ids or any(type(i) is not int or i < 0 for i in ids)
            or len(set(ids)) != len(ids) or not re.fullmatch('[0-9a-f]{64}', record['source'])):
        raise ValueError(f'invalid source for {family}')
    if not 0 < poly.stat().st_size == record['bytes']:
        raise ValueError(f'wrong length for {family}')
    digest = hashlib.sha256()
    with poly.open('rb') as stream:
        while chunk := stream.read(1 << 20):
            digest.update(chunk)
    if digest.hexdigest() != record['sha256']:
        raise ValueError(f'wrong checksum for {family}')

    backend.FORCER = fast.FORCER = packed.FORCER = Path(forcer).resolve(strict=True)
    packed.FORM = Path(wrapper).resolve(strict=True)
    loops = {len(free) - 1 for group in backend.templates().values()
             for free, _, name, _, _ in group if name == top}
    if loops != {int(key[0])}:
        raise ValueError(f'inconsistent order for {family}')
    (work / 'form.set').write_text('ScratchSize 400M\nLargeSize 800M\nSmallSize 48M\n'
                                   'SmallExtension 132M\nSortIOSize 1M\n')
    raw = packed.reduce_isp(work, {top: poly}, scheme='msbar', depth=4)
    log = (work / 'reduce.log').read_text()
    if 'sec out of' not in log or 'warning' in log.lower():
        raise RuntimeError(f'check {work}/reduce.log')
    if key[0] == '4' and (raw == '0' or 'lab' in raw):
        raise ValueError(f'unexpected four-loop result for {family}')
    result = dict(ids=ids, source=record['source'], raw=raw)
    tmp = answer.with_suffix('.new')
    tmp.write_text(json.dumps(result) + '\n')
    tmp.replace(answer)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('FORCER consistency checks require Python assertions')
    main(*sys.argv[1:])
