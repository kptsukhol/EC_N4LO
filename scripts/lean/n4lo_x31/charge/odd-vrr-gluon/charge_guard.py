"""Account guard for charge VRR. Same cgroup checks as X40, with a batch-specific launcher lock."""
import fcntl
import os
from pathlib import Path
import resource
import signal
import time


GIB = 1 << 30
WORKER = 8 * GIB  # The largest observed FORM address space was 6.1 GiB.
START = 20 * GIB
RESERVE = 5 * GIB


def headroom():
    """Include all processes, tmpfs and charged cache at each cgroup level."""
    available = next(int(line.split()[1]) * 1024 for line in Path('/proc/meminfo').read_text().splitlines()
                     if line.startswith('MemAvailable:'))
    root = Path('/sys/fs/cgroup')
    group = next(s[3:] for s in Path('/proc/self/cgroup').read_text().splitlines() if s.startswith('0::'))
    path = root / group.lstrip('/')
    while path != root or (path / 'memory.max').exists():
        limit = (path / 'memory.max').read_text().strip()
        if limit != 'max':
            if int(limit) < START:
                raise MemoryError(f'cgroup too small to start a family at {path}')
            free = int(limit) - int((path / 'memory.current').read_text())
            stat = dict(line.split() for line in (path / 'memory.stat').read_text().splitlines())
            # Large reads can fill the slice with reclaimable cache even after all solvers exit.
            excluded = sum(int(stat[k]) for k in ('file_dirty', 'file_writeback', 'shmem'))
            clean = max(0, int(stat['inactive_file']) - excluded)
            available = min(available, free + clean // 2)
        if path == root:
            break
        path = path.parent
    return available


def stop(pid):
    # The family leader stays unreaped until both signals, so its group ID cannot be reused.
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(pid, sig)
        except ProcessLookupError:
            break
        if sig == signal.SIGTERM:
            time.sleep(1)
    os.waitpid(pid, 0)


def run(process, tasks, workers):
    """One process group per family. Keep completed records on an interrupted run."""
    if workers < 1:
        raise ValueError('positive worker count required')
    if not tasks:
        return True
    # Serialize launchers in this batch so two batches cannot reserve the same bytes.
    with open(__file__, 'rb') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _run(process, tasks, workers)


def _run(process, tasks, workers):
    todo = list(reversed(tasks))
    live = {}
    ok = True
    waiting = False
    interrupted = False

    def shutdown(signum, frame):
        nonlocal interrupted
        interrupted = True

    handlers = {sig: signal.signal(sig, shutdown) for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP)}
    try:
        while (todo or live) and not interrupted:
            for pid in list(live):
                done = os.waitid(os.P_PID, pid, os.WEXITED | os.WNOHANG | os.WNOWAIT)
                if done is None:
                    continue
                if done.si_code != os.CLD_EXITED:
                    # A killed Python worker can leave FORM running in its group.
                    stop(pid)
                    ok = False
                else:
                    os.waitpid(pid, 0)
                    ok &= done.si_status == 0
                del live[pid]
            if not todo and not live:
                break
            free = headroom()
            if live and free < RESERVE:
                pid, task = live.popitem()
                print('memory guard stopping', task[1:3], 'spare GiB', round(free / GIB, 2), flush=True)
                stop(pid)
                ok = False
                continue
            if todo and len(live) < min(7, workers):
                # Reserve a full allocation for each sibling even while its RSS is still small.
                if free >= max(START, RESERVE + (len(live) + 1) * WORKER):
                    task = todo.pop()
                    pid = os.fork()
                    if pid == 0:
                        try:
                            os.setpgrp()
                            for sig in handlers:
                                signal.signal(sig, signal.SIG_DFL)
                            soft, hard = resource.getrlimit(resource.RLIMIT_AS)
                            cap = min(v for v in (soft, hard, WORKER) if v != resource.RLIM_INFINITY)
                            resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
                            os._exit(0 if process(task) else 1)
                        finally:
                            os._exit(1)
                    os.setpgid(pid, pid)
                    live[pid] = task
                    waiting = False
                elif not waiting:
                    print('memory guard waiting, spare GiB', round(free / GIB, 2), flush=True)
                    waiting = True
            time.sleep(0.5)
    finally:
        for pid in live:
            stop(pid)
        for sig, handler in handlers.items():
            signal.signal(sig, handler)
    return ok and not interrupted
