"""Publish checked Slurm family records into the existing DIS batch cache."""
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile

from batch import jobs


def collect(stage, fast, array, completed):
    names = (stage / 'remote.list').read_text().splitlines()
    manifest = json.loads((stage / 'manifest.json').read_text())
    if len(set(names)) != len(names) or not completed <= set(range(len(names))):
        raise ValueError('duplicate family or unexpected Slurm index')
    tables = {}
    for index in sorted(completed):
        name = names[index]
        key, top = name.split('/')
        if key not in ('4q', '4g'):
            raise ValueError(name)
        if key not in tables:
            tables[key] = jobs(key)
        rows = tables[key][top]
        data = dict(ids=[r[0] for r in rows], source=sha256(json.dumps(rows).encode()).hexdigest())
        if any(manifest[name][k] != v for k, v in data.items()):
            raise ValueError(f'changed source for {name}')
        folder = stage / 'results' / f'{key}-{top}'
        if (folder / 'job').read_text().strip() != f'{array}_{index}':
            raise ValueError(f'wrong Slurm receipt for {name}')
        log = (folder / 'reduce.log').read_text()
        raw = re.sub(r'[\s\\]+', '', (folder / 'answer.txt').read_text())
        if 'sec out of' not in log or 'warning' in log.lower() or raw == '0' or not re.fullmatch(r'(?:[0-9+*/^()\-]|ep|z)+', raw):
            raise ValueError(f'incomplete reduction for {name}')
        data['raw'] = raw
        if data != json.loads((folder / 'answer.json').read_text()):
            raise ValueError(f'FORM and JSON disagree for {name}')
        out = fast / key / f'{top}.json'
        if not out.exists():
            with NamedTemporaryFile('w', dir=out.parent) as tmp:
                tmp.write(json.dumps(data) + '\n')
                tmp.flush()
                os.link(tmp.name, out)
        if data != json.loads(out.read_text()):
            raise ValueError(f'conflicting local record for {name}')
        print('verified', name, f'{array}_{index}', flush=True)


if __name__ == '__main__':
    collect(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), set(map(int, sys.argv[4:])))
