"""Check the installation by independent ordered-pair costs of returned permutations.

Usage: python3 tests/check.py [--cores K]
"""
import argparse
from itertools import permutations
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reproduce'))
from harper import generate

LISA = [sys.executable,'-IB',ROOT/'lisa']
TABLES = json.loads((ROOT/'reproduce/tables.json').read_text())


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def run(path, cores, mode, *args):
    cmd = [*LISA,mode,path,'--cores',str(cores),*map(str,args)]
    return json.loads(subprocess.check_output(cmd))


def matrices(path, metric):
    n,*data = map(int,path.read_bytes().split())
    a,b = data[:n*n],data[n*n:]
    require(len(b)==n*n,'matrix dimensions')
    return (n,a,b) if metric==1 else (n,b,a)


def cost(n,d,f,p):
    return sum(f[i*n+j]*d[p[i]*n+p[j]] for i in range(n) for j in range(n))


def optimal(path, cores, metric, optimum):
    z = run(path,cores,'solve','--upper-bound',optimum+1)
    require(z['status']=='optimal' and z['lower_bound']==z['objective']==optimum,z)
    n,d,f = matrices(path,metric)
    p = [i-1 for i in z['permutation']]
    require(n==z['n'] and sorted(p)==list(range(n)) and cost(n,d,f,p)==optimum,z)


def random_grid(path, rows, cols, metric):
    n = rows*cols
    rng = random.Random(100*rows+cols)
    d = [abs(i//cols-j//cols)+abs(i%cols-j%cols) for i in range(n) for j in range(n)]
    f = [0]*(n*n)
    for i in range(n):
        for j in range(i):
            f[i*n+j] = f[j*n+i] = rng.randrange(10)
    with path.open('x') as out:
        print(n,file=out)
        for a in ((d,f) if metric==1 else (f,d)):
            for i in range(n):
                print(*a[i*n:i*n+n],file=out)
    return n,d,f


def main(data, cores, tmp):
    checked = []
    for n,reordered in ((16,False),(32,False),(64,False),(64,True)):
        name = f'harper{n}' + ('-reordered' if reordered else '')
        path = tmp/(name+'.dat')
        generate(path,n,reordered)
        optimal(path,cores,2 if reordered else 1,TABLES[name]['optimum'])
    checked.append('4 Harper cubes')
    for rows,cols,metric in ((3,3,1),(2,4,2)):
        path = tmp/f'{rows}x{cols}.dat'
        n,d,f = random_grid(path,rows,cols,metric)
        optimum = min(cost(n,d,f,p) for p in permutations(range(n)))
        optimal(path,cores,metric,optimum)
    path = ROOT/'examples/grid8.dat'
    n,d,f = matrices(path,2)
    optimum = min(cost(n,d,f,p) for p in permutations(range(n)))
    optimal(path,cores,2,optimum)
    checked.append('3 grids against enumeration')
    for ub in (optimum-2,optimum):
        z = run(path,cores,'solve','--upper-bound',ub)
        require(z['status']=='infeasible_below_ub' and z['lower_bound']==ub
                and z['objective'] is None and z['permutation'] is None,z)
    z = run(path,cores,'bound','--cutoff',optimum-2,'--time-limit',60)
    require(z['status']=='lower_bound' and z['lower_bound']==optimum,z)
    z = run(path,cores,'solve','--upper-bound',optimum+1,'--time-limit','0.000001')
    require(z['status']=='time_limit' and z['lower_bound'] is None,z)
    checked.append('strict bounds and time limit')
    if data:
        for name in ('nug12','nug15','nug20','nug30','tho30','scr12','scr20'):
            metric = 2 if name in ('scr12','scr20') else 1
            optimal(data/(name+'.dat'),cores,metric,TABLES[name]['optimum'])
        checked.append('7 QAPLIB instances')
    print('PASS: ' + ', '.join(checked))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--qapdata',type=Path,default=ROOT/'data'/'qaplib',help='QAPLIB directory')
    parser.add_argument('--cores',type=int,default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        main(args.qapdata,args.cores,Path(tmp))
