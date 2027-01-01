"""Export completed topology tables from a read-only Kira snapshot."""
import sqlite3
from ibp import *
from contextlib import closing


def copy(wd,dest):
    assert wd.resolve()!=dest.resolve()
    db=wd/'results/kira.db'
    if not db.is_file():return
    dest.mkdir(exist_ok=True,parents=True)
    (dest/'results').mkdir(exist_ok=True)
    for item in ['config','sectormappings']:
        if not (dest/item).exists():
            shutil.copytree(wd/item,dest/item)
    shutil.copyfile(wd/'graphs.json',dest/'graphs.json')
    graphs=json.loads((wd/'graphs.json').read_text())
    active=[]
    for name in graphs:
        if ((wd/'results'/name/'masters.final').is_file() and
                not (dest/'results'/name/'verified').exists()):
            shutil.copyfile(wd/name,dest/name)
            shutil.copytree(wd/"results"/name,dest/"results"/name,dirs_exist_ok=True)
            active.append(name)
    if not active:return
    # sqlite3_backup reads a consistent snapshot, leaving production untouched.
    with closing(sqlite3.connect(f'file:{db}?mode=ro',uri=True)) as src,closing(sqlite3.connect(dest/'results/kira.db')) as dst:
        # Only this disposable backup uses an in-memory rollback journal.
        dst.execute('PRAGMA journal_mode=MEMORY')
        src.backup(dst,pages=256,sleep=0.1)
        assert dst.execute('PRAGMA quick_check').fetchone()==('ok',)
    jobs='jobs:\n  - kira2math:\n      target:\n'+''.join(f'          - [{f},{f}]\n' for f in active)
    (dest/'jobs.yaml').write_text(jobs)
    run(dest)
    text=(dest/'reduce.log').read_text()
    if 'unreduced integrals:' in text:
        assert not any(int(k) for k in __import__('re').findall(r'unreduced integrals: (\d+)',text))
    for name in active:
        d=dest/'results'/name
        assert (d/f'kira_{name}.m').exists()
        (d/'verified').write_text('ok\n')
    print(active)


if __name__=='__main__':
    copy(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
