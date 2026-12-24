"""Write a Harper instance in the two-matrix integer format."""
import argparse
from pathlib import Path


def generate(path, n, reordered=False):
    if not (16 <= n <= 1024 and n & (n-1) == 0):
        raise ValueError('expected a power of two between 16 and 1024')
    words = [(5*i+3) % n for i in range(n)] if reordered else range(n)
    distance = lambda i,j: (words[i] ^ words[j]).bit_count()
    flow = lambda i,j: abs(i-j)
    with path.open('x') as f:
        print(n,file=f)
        for entry in ((flow,distance) if reordered else (distance,flow)):
            for i in range(n):
                print(*(entry(i,j) for j in range(n)),file=f)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',type=int)
    parser.add_argument('file',type=Path)
    parser.add_argument('--reordered',action='store_true')
    args = parser.parse_args()
    generate(args.file,args.n,args.reordered)
