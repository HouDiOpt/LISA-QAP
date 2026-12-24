"""LISA for Manhattan grids and Harper hypercubes."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
try:
    import resource
except ImportError:
    resource = None

from core import INF, Inputs, Workers, available_cores, check, detect, reprice
import lists


def arguments():
    parser = argparse.ArgumentParser(prog='lisa', description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    for name in ('solve','bound'):
        sub = modes.add_parser(name)
        sub.add_argument('dat',type=Path,metavar='INSTANCE.dat')
        if name == 'solve':
            sub.add_argument('--upper-bound',type=int,required=True,metavar='U',
                             help='search for cost strictly below U; best known value + 1 finds and proves an optimum')
        else:
            sub.add_argument('--cutoff',type=int,required=True,metavar='P',
                             help='prove that no layout costs at most P')
        sub.add_argument('--time-limit',type=float,required=name=='bound',metavar='S',
                         help='wall seconds including list construction')
        sub.add_argument('--cores',type=int,default=1,required=name=='bound',metavar='K')
        sub.add_argument('--out',type=Path,metavar='DIR',help='write DIR/result.json')
    args = parser.parse_args()
    if args.time_limit is not None and (not math.isfinite(args.time_limit) or args.time_limit<=0):
        parser.error('time limit must be finite and positive')
    if not 1 <= args.cores <= len(available_cores()):
        parser.error('core count outside current CPU affinity')
    return args


def cube(w,inputs,info,ub):
    data = w.run([inputs.tool('cube'),inputs.dat])
    z = json.loads(data)
    n,d,lb = z['n'],z['axes'],z['root_bound']
    check(n == info['n'] == 1 << d and 3 <= d <= 10 and z['metric_matrix'] in (1,2),
          'bad cube')
    check(z['branches'] == 0 and 2*d*z['line_minimum'] == lb and
          3*lb == d*n*(n*n//2+1), 'bad root bound')
    path = w.out/'root'
    path.write_bytes(data)
    check(inputs.add(path) == hashlib.sha256(data).hexdigest(), 'changed receipt')
    z['cutoff'] = max(ub-1,lb)
    cost = reprice(inputs.dat,z['metric_matrix'],z)
    check(cost == lb and z['root_gap'] == 0 and
          z['line_prices'] == [z['line_minimum']]*d, 'unclosed root gap')
    return (cost,z['layout'],lb) if cost < ub else (None,None,lb)


def validate(data, cutoff, i, h):
    z = json.loads(data)
    for field, value in [('cutoff',cutoff), ('shard',i), ('shards',h)]:
        check(type(z[field]) is int and z[field] == value, f'wrong {field} in shard {i}')
    if z['verdict'] == 'TIMEOUT':
        raise TimeoutError
    check(z['verdict'] in ('EXHAUSTED','WITNESS'), f"shard {i}: {z['verdict']}")
    check(type(z['roots']) is int and z['roots'] >= 0, 'bad root count')
    check((z['verdict'] == 'WITNESS') == ('layout' in z or 'price' in z), 'inconsistent verdict')
    return z


def search(w,inputs,info,start_cutoff,base,post,h):
    """Drain earlier rounds and independently recheck all dispatched shards."""
    check(1 <= h <= INF,'shard count out of range')
    rounds = []
    receipts = {}
    incumbent = layout = None

    def new_round(cutoff):
        rounds.append(dict(cutoff=cutoff,dispatched=0,exhausted=0,witnesses=0))

    new_round(start_cutoff)
    while True:
        current = rounds[-1]
        while w.free and current['dispatched'] < h:
            i = current['dispatched']
            w.launch((len(rounds)-1,i), [*base,current['cutoff'],i,h,14400,*post])
            current['dispatched'] += 1
        if not w.live:
            break
        (j,i), data = w.finish()
        rec = rounds[j]
        z = validate(data,rec['cutoff'],i,h)
        path = w.out/f'round{j}-{i}'
        check(path not in receipts, 'duplicate result')
        with path.open('xb') as f:
            f.write(data)
        receipts[path] = hashlib.sha256(data).hexdigest()
        if z['verdict'] == 'WITNESS':
            cost = reprice(inputs.dat,info['metric_matrix'],z)
            rec['witnesses'] += 1
            if incumbent is None or cost < incumbent:
                incumbent, layout = cost, z['layout']
                new_round(cost-2)
        else:
            rec['exhausted'] += 1
    check(current['exhausted'] == h and current['witnesses'] == 0, 'incomplete final round')
    for j,rec in enumerate(rounds):
        roots = set()
        for i in range(rec['dispatched']):
            path = w.out/f'round{j}-{i}'
            data = path.read_bytes()
            check(hashlib.sha256(data).hexdigest() == receipts[path], 'changed receipt')
            z = validate(data,rec['cutoff'],i,h)
            if z['verdict'] == 'WITNESS':
                reprice(inputs.dat,info['metric_matrix'],z)
            else:
                roots.add(z['roots'])
        check(len(roots) <= 1, f'inconsistent roots in round {j}')
    lower = 2*(current['cutoff']//2 + 1)
    check(incumbent is None or incumbent == lower,'wrong proof cutoff')
    return incumbent,layout,lower


def solve(args,out):
    start = time.monotonic()
    cores = available_cores()[:args.cores]
    if hasattr(os,'sched_setaffinity'):
        os.sched_setaffinity(0,cores)
    if hasattr(os,'nice'):
        os.nice(19-os.nice(0))
    if resource:
        resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
        os.environ[key] = '1'
    inputs = Inputs(args.dat.resolve(strict=True))
    for path in (__file__,lists.__file__):
        inputs.add(Path(path))
    info = detect(inputs.dat)
    bound = args.mode == 'bound'
    cutoff = args.cutoff if bound else args.upper_bound-1
    large_cube = info['route']=='cube' and info['n']>128
    check(-2147483648 <= cutoff < (2**63-1 if large_cube else INF),'cutoff outside range')
    if info['route'] != 'wide' and resource and sys.platform.startswith('linux'):
        soft,hard = resource.getrlimit(resource.RLIMIT_AS)
        limit = min(x for x in (7_900_000_000,soft,hard) if x != resource.RLIM_INFINITY)
        resource.setrlimit(resource.RLIMIT_AS,(limit,hard))
    result = dict(instance=args.dat.stem,status='time_limit',objective=None,lower_bound=None,
                  permutation=None,n=info['n'],shape=info['shape'],route=info['route'],
                  upper_bound=None if bound else args.upper_bound,cutoff=cutoff,
                  cores=args.cores,version='1.0')
    w = Workers(cores,out,start+args.time_limit if args.time_limit else None)
    before = time.monotonic()
    split = None
    try:
        w.remaining()
        if info['route'] == 'cube':
            split = before
            cost,layout,lower = cube(w,inputs,info,cutoff+1)
        else:
            prepare = lists.wide if info['route']=='wide' else lists.grid
            base,post,h = prepare(w,inputs,info)
            split = time.monotonic()
            cost,layout,lower = search(w,inputs,info,cutoff,base,post,h)
        inputs.audit()
        w.remaining()
        result['lower_bound'] = lower
        if layout is None:
            result['status'] = 'lower_bound' if bound else 'infeasible_below_ub'
        else:
            permutation = [0]*len(layout)
            for location,facility in enumerate(layout,1):
                permutation[facility] = location
            result.update(status='optimal',objective=cost,permutation=permutation)
    except TimeoutError:
        pass
    finally:
        w.close()
    end = time.monotonic()
    result.update(lists_time=round((split or end)-before,3),
                  search_time=round(end-(split or end),3),total_time=round(end-start,3))
    return result


def main():
    args = arguments()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=True)
        check(not (args.out/'result.json').exists(),'output already exists')
    with tempfile.TemporaryDirectory(prefix='lisa-',dir=args.out) as folder:
        result = solve(args,Path(folder).resolve())
    # One field per line keeps the result readable and valid JSON.
    payload = '{\n' + ',\n'.join(f'  {json.dumps(key)}: {json.dumps(value,allow_nan=False)}'
                                   for key,value in result.items()) + '\n}'

    if args.out:
        with (args.out/'result.json').open('x') as f:
            print(payload,file=f)
    else:
        print(payload)
    summary = [result['status']]
    for key in ('objective','lower_bound'):
        if result[key] is not None:
            summary.append(f"{key.replace('_',' ')} {result[key]}")
    summary.append(f"{result['total_time']:.3f} s")
    print(f"{result['instance']}: " + ', '.join(summary),file=sys.stderr)


if __name__ == '__main__':
    try:
        main()
    except (OSError,ValueError,subprocess.CalledProcessError) as exc:
        sys.exit(f'lisa: {exc}')
