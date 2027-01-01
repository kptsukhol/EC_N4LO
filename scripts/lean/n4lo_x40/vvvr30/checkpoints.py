"""Export incremental SQLite snapshots and cache finished auxiliary reductions."""
from ibp import *
from snapshot import copy
import time


def finished(wd):
    return 'Total time:' in (wd/'reduce.log').read_text()


def checkpoint(wd,snap,eight):
    base=Path(__file__).resolve().parent
    copy(wd,snap)
    out=snap/'integrated.json'
    subprocess.run(['bash',str(base/'collect.sh'),str(snap),str(out)],check=True)
    data=json.loads(out.read_text())
    count=len(data['words'])
    assert count==len(list(snap.glob('results/*/verified')))
    for word in data['words']:
        assert word not in data['missing'],(word,data['missing'].get(word))
    check=subprocess.check_output([sys.executable,'-B',str(base/'combine.py'),str(eight),str(out)])
    assert json.loads(check)['orderings']==94+2*count
    (snap/f'combined-{count}.json').write_bytes(check)
    shutil.copyfile(out,snap/f'integrated-{count}.json')
    print('Verified',count,'families',flush=True)
    # This separate cache is only read by close.py after Kira finishes.
    # Leave all production SQLite databases and Kira files untouched.
    for aux in sorted((snap/'close').iterdir()):
        cache=wd/'close'/aux.name
        if cache.exists() or finished(wd):
            continue
        tmp=snap/('copy-'+aux.name)
        for path in [aux/'graphs.sha256',aux/'close',aux/'reduce.log',
                     *aux.glob('results/*/kira_close.m'),*aux.glob('results/*/masters.final')]:
            dest=tmp/path.relative_to(aux)
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(path,dest)
        if not finished(wd):
            cache.parent.mkdir(exist_ok=True)
            tmp.rename(cache)


def monitor(wd,snap,eight,limits):
    os.environ['VV_SCRATCH']=str(snap.parent)
    for n in limits:
        for _ in range(240):
            if finished(wd):
                return
            if len(list(wd.glob('results/*/masters.final')))>=n:
                # Bound the space of the second copy before backup.
                db=wd/'results/kira.db'
                used=sum(f.stat().st_size for f in snap.parent.rglob('*') if f.is_file() and f!=snap/'results/kira.db')
                if db.stat().st_size+used>325*2**20:
                    return
                checkpoint(wd,snap,eight)
                break
            time.sleep(60)
        else:
            raise TimeoutError(n)


if __name__=='__main__':
    monitor(*(Path(x).resolve() for x in sys.argv[1:4]),list(map(int,sys.argv[4:])))
