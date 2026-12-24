"""Automatic exclusive thresholds, list construction and pack verification."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import struct

from core import INF as SENTINEL, check

INF = SENTINEL - 1
PARTS = 16
MAX_BYTES = 18_000_000_000


def normalize(folder, k, cap):
    # Common exclusive threshold. Check counts even in discarded tails.
    headers = {}
    for i in range(PARTS):
        p = folder / f'part{i}.{k}'
        with p.open('rb') as f:
            key, limit, part, count, length = map(int, f.readline().split())
        check((key,part,count) == (k,i,PARTS) and 0 <= limit < SENTINEL and 0 <= length < 2*cap,
              f'bad list header {p}')
        headers[p] = (limit, length)
    threshold = min(t for t, _ in headers.values())
    total = 0
    for i, (p, (t, length)) in enumerate(headers.items()):
        with p.open('rb') as f:
            f.readline()
            body = f.read()
        check(body.count(b'\n') == length and (not body or body.endswith(b'\n')), f'truncated {p}')
        if t != threshold:
            # The builder sorts by (price, mask). Find the first excluded record.
            lo, hi = 0, len(body)
            while lo < hi:
                mid = (lo+hi)//2
                pos = body.rfind(b'\n',lo,mid)+1 if mid > lo else lo
                pos = max(pos,lo)
                if int(body[pos:body.index(b' ',pos)]) < threshold:
                    lo = body.index(b'\n',pos)+1
                else:
                    hi = pos
            length = body.count(b'\n',0,lo)
            with p.open('wb') as f:
                f.write(f'{k} {threshold} {i} {PARTS} {length}\n'.encode())
                f.write(memoryview(body)[:lo])
        total += length
    return dict(threshold=threshold, count=total)


def plan(r, c, h):
    n = r*c
    a, b = ({j*(n//d) for j in range(1, d//2+1)} for d in (r, c))
    keys = sorted(a | b)
    if r+c-2 <= 2*h or not a & b:
        return keys, 16, min(500000, max(256, n**7//3200000)), {}
    return rank_plan(r, c, h, keys, a & b)

def rank_plan(r, c, h, keys, shared):
    n = r*c
    m = 302500*max(r, c)
    ranks = {}
    for k in keys:
        block = 100000*h*(n-k)
        q = m if k in shared else 100000*((m*n+block-1)//block)
        ranks[k] = min(q, math.comb(n, k))
    return keys, h, 1800000, ranks

def select(hist, u, q, cap):
    for p in sorted(hist):
        q -= hist[p]
        if q <= 0:
            return p+1
    check(u < INF and q + sum(hist.values()) <= cap, 'uncertified rank')
    return u+1

def read_part(job):
    directory, k, i, parts, B = job
    with (directory/f'part{i}.{k}').open('rb') as f:
        x,t,b,w,length = map(int, f.readline().split())
        check((x,b,w) == (k,i,parts) and 0 <= t <= INF and
              0 <= length < 2*B, 'pilot header')
        rows = Counter(int(line.split()[0]) for line in f)
        check(sum(rows.values()) == length and max(rows,default=-1) < t,
              'pilot body')
    return k, i, t, rows

def reduce_rank(job):
    k, hist, u, q, B = job
    return k, select({p:v for p,v in hist.items() if p < u}, u, q, B)

def pilot_limits(directory, ranks, parts, workers, B):
    check(B >= max(ranks.values()), 'pilot rank cap')
    jobs = [(directory,k,i,parts,B) for i in range(parts) for k in ranks]
    counts = {k: Counter() for k in ranks}
    upper = dict.fromkeys(ranks, INF)
    # Parse in processes (CPU-bound Python). Reduce only integer histograms,
    # in job order, after checking the complete set of partition identities.
    with ProcessPoolExecutor(workers) as pool:
        for job, (k,i,t,rows) in zip(jobs, pool.map(read_part, jobs), strict=True):
            check((k,i) == job[1:3], 'pilot result order')
            upper[k] = min(upper[k], t)
            counts[k].update(rows)
        work = [(k,counts[k],upper[k],q,B) for k,q in ranks.items()]
        return dict(pool.map(reduce_rank, work))

def packed(path, ranks):
    sizes = {}
    with path.open('rb') as f:
        while header := f.read(12):
            k, t, count = struct.unpack('<iii', header)
            check(k not in sizes and count >= 0 and 0 <= t <= INF, 'packed header')
            start = f.tell()
            sizes[k] = dict(threshold=t, count=count)
            if ranks:
                q = ranks[k]
                check(q <= count, 'prefix too short')
                def price(i):
                    f.seek(start + 16*i)
                    return struct.unpack('<i', f.read(4))[0]
                p = price(q-1)
                lo, hi = 0, q-1
                while lo < hi:
                    mid = (lo+hi)//2
                    if price(mid) < p:
                        lo = mid+1
                    else:
                        hi = mid
                sizes[k].update(rank=q, below=lo, selected=p+1)
            f.seek(start + 16*count)
        check(f.tell() == path.stat().st_size, 'packed length')
    return sizes


def ranked_limits(w, inputs, base, ranks, parts):
    # Keep the same logical partitions at every execution width.
    cores = w.cores[:parts]
    cap = max(ranks.values())
    batch = MAX_BYTES // (parts*2*cap*32)
    check(0 < cap <= 5_000_000 and batch > 0, 'pilot cap')
    pilot = inputs.tool('pilot')
    env = dict(os.environ, CAT_CAP=str(cap), OMP_NUM_THREADS=str(len(cores)),
               OMP_PLACES=','.join('{%d}' % i for i in cores), OMP_PROC_BIND='close')
    limits = {}
    for offset in range(0,len(ranks),batch):
        directory = w.out/f'pilot{offset}'
        directory.mkdir()
        group = list(ranks)[offset:offset+batch]
        args = [v for k in group for v in (k, INF)]
        w.run([pilot,*base,len(cores),parts,directory,*args], env)
        limits.update(pilot_limits(directory, {k:ranks[k] for k in group},
                                   parts, len(cores), cap))
    return limits


def grid(w, inputs, info):
    r,c = info['shape']
    keys, parts, cap, ranks = plan(r,c,6)
    suffix = '_extended' if info['extended'] else ''
    catalog = inputs.tool('lists'+suffix)
    search = inputs.tool('search'+suffix)
    base = [inputs.dat,r,c]
    if ranks:
        parts = 24
        limits = ranked_limits(w,inputs,base,ranks,parts)
    else:
        limits = dict.fromkeys(keys,INF)
    check(0 < cap <= 5_000_000 and len(keys)*parts*2*cap*32 <= MAX_BYTES, 'list cap')
    folder = w.out/'lists'
    folder.mkdir()
    args = [x for k in keys for x in (k, limits[k])]
    for i in range(parts):
        if not w.free:
            w.finish()
        w.launch(i,[catalog,*base,i,parts,folder/f'part{i}',*args],cap)
    while w.live:
        w.finish()
    counts = {}
    for k in keys:
        if not ranks:
            limits[k] = normalize(folder,k,cap)['threshold']
        counts[k] = 0
        for i in range(parts):
            path = folder/f'part{i}.{k}'
            with path.open('rb') as f:
                x,t,b,q,length = map(int, f.readline().split())
                check((x,t,b,q) == (k,limits[k],i,parts) and 0 <= length < 2*cap, 'header')
                if ranks:
                    check(f.read().count(b'\n') == length, 'trim or truncation')
            counts[k] += length
            inputs.add(path)

    pack = folder/'records.bin'
    command = [search,*base,folder,parts]
    w.run([*command,'--pack',pack])
    total = sum(counts.values())
    check(pack.stat().st_size == 12*len(keys)+16*total, 'packed size mismatch')
    digest = inputs.add(pack)
    if ranks:
        expected = inputs.reference('rank').get(inputs.digest)
        if expected:
            check(digest == expected, 'ranked pack digest')
        sizes = packed(pack,ranks)
        check(sorted(sizes) == keys, 'packed keys')
        for k,z in sizes.items():
            check(z['threshold'] == limits[k] == z['selected'] and
                  z['below'] < ranks[k] <= z['count'] == counts[k], 'rank boundary')
        z = json.loads(w.run([inputs.tool('check'),*base,folder,parts,pack]))
        check(z['nonzero_padding'] == 0 and z['entries'] == total and
              z['mismatch_or_bad'] == z['trailing_bytes'] == 0, 'pack check')
    return command, [pack], 8*len(w.cores)


def wide(w, inputs, info):
    r,c = info['shape']
    keys = list(dict.fromkeys(j*(r*c//d) for d in (r,c) for j in range(1,d//2+1)))
    reference = inputs.reference('wide')
    profile = next((v for v in reference.values() if v['dat'] == inputs.digest),None)
    if profile:
        weights = w.out/'prices'
        weights.write_text('\n'.join(profile['prices'])+'\n')
        check(inputs.add(weights) == profile['prices_sha256'], 'price digest')
        limits = profile['limits']
    else:
        # No fitted prices for other inputs: use the zero-weight list builder.
        weights = '-'
        limits = [x for k in keys for x in (k,INF)]
    check(limits[::2] == keys, 'price order')
    exe = inputs.tool('wide')
    pack = w.out/'records.bin'
    base = [inputs.dat,r,c,weights,pack]
    w.run([exe,'build',*base,*limits],dict(os.environ,CAT_CAP='5000000'))
    with pack.open('rb') as f:
        for i,k in enumerate(keys):
            key,t,count = struct.unpack('<iii',f.read(12))
            check(key == k and 0 <= t <= limits[2*i+1] and 0 <= count <= 5_000_000,
                  'wide header')
            start = f.tell()
            if profile:
                first = struct.unpack('<i',f.read(4))[0]
                check([k,t,count,first] == profile['headers'][i], 'wide list mismatch')
            f.seek(start+32*count)
        check(f.tell() == pack.stat().st_size, 'wide pack length')
    inputs.add(pack)
    return [exe,'search',*base], [], 2048
