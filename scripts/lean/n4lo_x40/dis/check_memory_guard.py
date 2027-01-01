"""Exercise the launcher with tiny children and synthetic memory readings."""
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch

import memory_guard as guard


def worker(task):
    marker, key, name = task
    assert os.getpgrp() == os.getpid()
    assert resource.getrlimit(resource.RLIMIT_AS)[0] <= guard.WORKER
    if name == 'short':
        marker.write_text(key)
        return True
    child = subprocess.Popen([sys.executable, '-c', """
from pathlib import Path
import signal, sys, time
marker = Path(sys.argv[1])
def finish(*args):
    marker.write_text('stopped')
    sys.exit(0)
signal.signal(signal.SIGTERM, finish)
marker.write_text('ready')
time.sleep(10)
""", str(marker)])
    if name == 'lost':
        while not marker.exists() and child.poll() is None:
            time.sleep(.01)
        os.kill(os.getpid(), signal.SIGTERM)
    return child.wait() == 0


if __name__ == '__main__':
    assert __debug__
    # An unlimited session and ample host RAM can hide an almost full account.
    files = {
        '/proc/meminfo': f'MemAvailable: {150 << 20} kB',
        '/proc/self/cgroup': '0::/account/session',
        '/sys/fs/cgroup/account/session/memory.max': 'max',
        '/sys/fs/cgroup/account/memory.max': str(100 * guard.GIB),
        '/sys/fs/cgroup/account/memory.current': str(96 * guard.GIB),
        '/sys/fs/cgroup/account/memory.stat': 'inactive_file 0\nfile_dirty 0\nfile_writeback 0\nshmem 0',
    }
    with patch.object(Path, 'read_text', lambda p: files[str(p)]), patch.object(Path, 'exists', lambda p: str(p) in files):
        assert guard.headroom() == 4 * guard.GIB
        files['/sys/fs/cgroup/account/memory.stat'] = (
            f'inactive_file {60 * guard.GIB}\nfile_dirty {5 * guard.GIB}\n'
            f'file_writeback {guard.GIB}\nshmem {14 * guard.GIB}')
        assert guard.headroom() == 24 * guard.GIB
    with tempfile.TemporaryDirectory() as folder:
        first = Path(folder) / 'first'
        values = iter([20 * guard.GIB - 1, 20 * guard.GIB - 1, 20 * guard.GIB])

        def available():
            assert not first.exists()
            return next(values)

        with patch.object(guard, 'headroom', available):
            assert guard.run(worker, [(first, '4q', 'short')], 1)
        assert first.read_text() == '4q'
        for case in ('pressure', 'lost', 'shutdown'):
            second = Path(folder) / case
            pressure = iter([5 * guard.GIB, 5 * guard.GIB - 1])

            def headroom():
                if second.exists():
                    if case == 'pressure':
                        return next(pressure)
                    if case == 'shutdown':
                        os.kill(os.getpid(), signal.SIGTERM)
                return 60 * guard.GIB

            with patch.object(guard, 'headroom', headroom):
                assert not guard.run(worker, [(second, '4g', case)], 1)
            if case == 'pressure':
                assert next(pressure, None) is None
            assert second.read_text() == 'stopped' and first.read_text() == '4q'
    print('memory guard checks passed')
