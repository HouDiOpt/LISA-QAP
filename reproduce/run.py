"""Replay one row using the paper's strict upper bound or final cutoff."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reproduce'))
from harper import generate


def main():
    rows = json.loads((ROOT/'reproduce/tables.json').read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', choices=list(rows))
    parser.add_argument('out',type=Path)
    parser.add_argument('--qapdata',type=Path,default=ROOT/'data'/'qaplib',
                        help='QAPLIB directory (default: the bundled data/qaplib)')
    parser.add_argument('--cores',type=int,default=1)
    parser.add_argument('--time-limit',type=float,help='seconds including list construction')
    args = parser.parse_args()
    name = args.name
    row = rows[name]
    cube = name.startswith('harper')
    args.out.mkdir(parents=True,exist_ok=True)
    if cube:
        dat = args.out/(name+'.dat')
        generate(dat,int(name.split('-')[0][6:]),name.endswith('-reordered'))
    else:
        dat = args.qapdata/(name+'.dat')
    if 'cutoff' in row:
        target = row['lower_bound']
        options = ['bound',dat,'--cutoff',str(row['cutoff'])]
        status = 'lower_bound'
    else:
        target = row['optimum']
        options = ['solve',dat,'--upper-bound',str(row['upper_bound'])]
        status = 'optimal'
    seconds = args.time_limit
    if seconds is None:
        seconds = 1800 if options[0]=='solve' else 86400
    subprocess.run([sys.executable,'-IB',ROOT/'lisa',*options,'--cores',str(args.cores),
                    '--time-limit',str(seconds),'--out',args.out],check=True)
    result = json.loads((args.out/'result.json').read_text())
    if (result['status'] != status or result['lower_bound'] != target or
            (status == 'optimal' and result['objective'] != target)):
        sys.exit(f'Expected {status} with lower bound {target}, see {args.out}/result.json')


if __name__ == '__main__':
    main()
