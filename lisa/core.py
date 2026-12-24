"""Input validation, run integrity and pinned native workers."""
import hashlib
import json
import os
from pathlib import Path
import queue
import re
import selectors
import shutil
import subprocess
import sys
import threading
import time

ROOT = Path(__file__).resolve().parents[1]
INF = 100_000_000
EXE = '.exe' if os.name == 'nt' else ''
# Linux pins each worker to one core and reaps it through a pidfd. Other
# systems leave placement to the scheduler and wait on a reader thread.
PIN = sys.platform.startswith('linux') and shutil.which('taskset') is not None
PIDFD = hasattr(os, 'pidfd_open')


def available_cores():
    if hasattr(os, 'sched_getaffinity'):
        return sorted(os.sched_getaffinity(0))
    return list(range(os.cpu_count() or 1))


def check(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def detect(dat):
    with dat.open('rb') as stream:
        first = next((line.split()[0] for line in stream if line.strip()),b'')
    check(re.fullmatch(rb'[+-]?[0-9]+', first), 'integer DAT required')
    n = int(first)
    check(1 <= n <= 1024, 'n outside 1..1024')
    if n > 100:
        check(n & (n-1) == 0, 'only hypercubes supported beyond 100')
        return dict(n=n, shape=[2]*(n.bit_length()-1), route='cube')
    tokens = dat.read_bytes().split()
    check(tokens and all(re.fullmatch(rb'[+-]?[0-9]+', x) for x in tokens), 'integer DAT required')
    size = n*n
    check(len(tokens) == 1 + 2*size, 'expected n followed by exactly two square matrices')
    a = list(map(int, tokens[1:]))
    matrices = (a[:size], a[size:])
    grids = []
    for r in range(1, n+1):
        if n % r == 0:
            c = n//r
            metric = [abs(i//c-j//c) + abs(i%c-j%c) for i in range(n) for j in range(n)]
            grids.extend((t, r, c) for t in (0, 1) if matrices[t] == metric)
    # Harper flow itself is a path metric. It may match a 1 by n grid
    # outside the reader limits, in either of the two matrix positions.
    if n >= 8 and n & (n-1) == 0 and (not grids or max(min(grids)[1:]) > 11):
        return dict(n=n, shape=[2]*(n.bit_length()-1), route='cube')
    check(grids, 'unsupported distance: this version accepts unit Manhattan grids and Harper hypercubes')
    # Break ties like read_dat, then prefer the smaller row count.
    t, r, c = min(grids)
    wide = n > 64
    check(max(r,c) <= (10 if wide else 11) and 2 < r+c <= (20 if wide else 16),
          f'{r}x{c} outside reader limits')
    d, f = matrices[t], matrices[1-t]
    extended = not wide and (max(r,c) > 10 or max(f) > 1000)
    limit = 3345 if extended else 1000
    check(min(f) >= 0 and max(f) <= limit, f'flow outside range 0..{limit}')
    for i in range(n):
        check(f[i*n+i] == 0, 'nonzero flow diagonal')
        for j in range(i):
            check(f[i*n+j] == f[j*n+i], 'asymmetric flow')
    # Every ordered pair has an equal reverse term for any permutation.
    even = (all(d[i*n+i] == f[i*n+i] == 0 for i in range(n)) and
            all(d[i*n+j] == d[j*n+i] and f[i*n+j] == f[j*n+i]
                for i in range(n) for j in range(i)))
    check(even, 'cannot justify the half-budget search')
    return dict(n=n, shape=[r,c], metric_matrix=t+1, extended=extended,
                route='wide' if wide else 'grid')


def reprice(dat, metric_matrix, z):
    """Use the raw ordered entries and no cut prices or distance formula."""
    n, *entries = map(int, dat.read_bytes().split())
    check(len(entries) == 2*n*n, 'DAT changed')
    d, f = entries[:n*n], entries[n*n:]
    if metric_matrix == 2:
        d, f = f, d
    p = z['layout']
    check(isinstance(p, list) and all(type(x) is int for x in p)
          and sorted(p) == list(range(n)), 'bad permutation')
    cost = sum(d[i*n+j] * f[p[i]*n+p[j]] for i in range(n) for j in range(n))
    check(type(z['price']) is int and cost == z['price'] and cost <= z['cutoff'],
          f'wrong witness price or cutoff (raw {cost})')
    return cost


def stamp(p):
    st = p.stat()
    return (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)


class Inputs:
    """Bind even short-lived changes to the identity of this run."""
    def add(self, p):
        initial = stamp(p)
        digest = sha(p)
        check(initial == stamp(p), f'changed during hashing: {p}')
        self.files[p] = (initial, digest)
        return digest

    def audit(self):
        for p, (initial, digest) in self.files.items():
            check(initial == stamp(p) and sha(p) == digest and stamp(p) == initial,
                  f'input changed: {p}')

    def __init__(self, dat):
        self.files = {}
        self.dat = dat
        self.digest = self.add(dat)
        self.add(Path(__file__).resolve())
        manifest = ROOT/'bin'/'SHA256SUMS'
        self.add(manifest)
        self.hashes = {name: digest for digest, name in
                       (row.split() for row in manifest.read_text().splitlines())}

    def tool(self, name):
        path = ROOT/'bin'/('lisa_' + name + EXE)
        check(self.add(path) == self.hashes[path.name], f'changed binary {path.name}')
        return path

    def reference(self, name):
        path = ROOT/'reproduce'/(name+'.json')
        self.add(path)
        return json.loads(path.read_text())


class Workers:
    """Keep at most one single-threaded job per core."""
    def __init__(self, cores, out, deadline):
        self.cores = cores
        self.out = out
        self.deadline = deadline
        self.free = list(reversed(cores))
        self.live = {}
        self.ready = selectors.DefaultSelector() if PIDFD else None
        self.done = queue.Queue()
        self.serial = 0

    def remaining(self):
        if self.deadline is None:
            return None
        left = self.deadline - time.monotonic()
        if left <= 0:
            raise TimeoutError
        return left

    def run(self, cmd, env=None):
        try:
            return subprocess.run(list(map(str, cmd)), cwd=self.out, env=env,
                                  stdout=subprocess.PIPE, check=True,
                                  timeout=self.remaining()).stdout
        except subprocess.TimeoutExpired as exc:
            raise TimeoutError from exc

    def launch(self, job, cmd, cap=None):
        self.remaining()
        core = self.free.pop()
        env = os.environ.copy()
        if cap is not None:
            env['CAT_CAP'] = str(cap)
        pin = ['taskset','-c',str(core)] if PIN else []
        proc = subprocess.Popen([*pin,*map(str,cmd)],
                                cwd=self.out, env=env, stdout=subprocess.PIPE)
        if not PIDFD:
            key = self.serial = self.serial + 1
            def read():
                data, _ = proc.communicate()
                self.done.put((key, data))
            threading.Thread(target=read, daemon=True).start()
            self.live[key] = proc, core, job
            return
        try:
            fd = os.pidfd_open(proc.pid)
            self.ready.register(fd, selectors.EVENT_READ)
        except BaseException:
            proc.kill()
            proc.wait()
            raise
        self.live[fd] = proc, core, job

    def finish(self):
        if not PIDFD:
            try:
                key, data = self.done.get(timeout=self.remaining())
            except queue.Empty:
                raise TimeoutError from None
            proc, core, job = self.live.pop(key)
            proc.wait()
        else:
            events = self.ready.select(self.remaining())
            if not events:
                raise TimeoutError
            fd = events[0][0].fd
            self.ready.unregister(fd)
            os.close(fd)
            proc, core, job = self.live.pop(fd)
            data, _ = proc.communicate()
        self.free.append(core)
        check(proc.returncode == 0, f'worker {job} exited with {proc.returncode}')
        return job, data

    def close(self):
        for key, (proc, *_) in self.live.items():
            proc.kill()
            proc.wait()
            if PIDFD:
                proc.communicate()
                os.close(key)
        self.live.clear()
        if self.ready:
            self.ready.close()
