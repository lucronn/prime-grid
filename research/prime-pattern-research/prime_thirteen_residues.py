"""Construct one increasing prime progression for each square-pattern code."""
import csv
import subprocess
from collections import Counter, defaultdict
from contextlib import contextmanager
from hashlib import sha256
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz
from gmpy2 import jacobi

HERE = Path(__file__).resolve().parent
ORIGINAL = (14_933_623, 30_030)
WIDTH = 510_510
GAPS = (2, 3, 5, 7, 11)
READS = ((0, 1), (0, 2), (0, 3), (0, 5), (0, 7), (0, 11), (2, 0), (2, 3), (1, 3))
PAIRS = tuple((i, j) for i in range(13) for j in range(13) if i != j)


def nonsquare(n, p):
    sign = jacobi(n, p)
    assert sign
    return int(sign < 0)


def pack(bits):
    return sum(bit << i for i, bit in enumerate(bits))


def parameters(start, step, c):
    half = step // 2
    a = (start - 1) // 2 % 2
    b = half * (start + half) // 2 % 2
    return (a, half % 2, b, c, *(nonsquare(p, start) for p in GAPS))


def from_line(start, step):
    assert step % 2310 == 0
    return parameters(start, step, nonsquare(step, start))


def factors(k):
    return tuple(n for n, p in enumerate(GAPS) if any(
        k % p**j == 0 and k % p**(j+1) != 0 for j in (1, 3)))


FACTORS = {k: factors(k) for k in range(1, 13)}


def symbol(params, i, j):
    a, t, b, c, *values = params
    answer = c + t*(i*a + i*(i+1)//2)
    if j < i:
        answer += a + i*t
    for n in FACTORS[abs(i-j)]:
        answer += values[n]
        if n == 0:
            answer += i*b + t*i*(i-1)//2
        else:
            answer += i*t*((GAPS[n]-1)//2)
    return answer % 2


def code(params):
    return pack(symbol(params, i, j) for i, j in READS)


def matrix(params):
    return pack(symbol(params, i, j) for i, j in PAIRS)


def grid():
    with (HERE/'prime_thirteen.csv').open() as stream:
        for row in csv.DictReader(stream):
            start, step = int(row['first']), int(row['step'])
            for offset in range(int(row['length']) - 12):
                yield start + offset*step, step


def groups():
    # All columns in a group agree modulo 8 and on all four odd signs.
    by_sign = defaultdict(list)
    for n in range(1, WIDTH, 2):
        if gcd(n, WIDTH) != 1:
            continue
        first = next(n + i*WIDTH for i in range(4) if (n+i*WIDTH) % 8 == 1)
        if first <= 4093:
            first += 4*WIDTH
        by_sign[tuple(nonsquare(p, first) for p in GAPS[1:])].append(first)
    assert len(by_sign) == 16 and {len(group) for group in by_sign.values()} == {5760}
    return by_sign


def slots(first):
    return [{code(parameters(first + r*WIDTH, m*WIDTH, c)) for c in (0, 1)}
            for r in range(4) for m in range(4)]


@contextmanager
def scanner():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'scan'
        subprocess.run(['clang++', '-O3', '-std=c++17', '-Wall', '-Wextra', '-Werror',
                        Path(__file__).with_suffix('.cpp'), '-o', binary], check=True, timeout=45)
        with subprocess.Popen([binary], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              text=True) as proc:
            def read(size, needed, columns, terms=13):
                print(size, needed, terms, *columns, file=proc.stdin, flush=True)
                for line in proc.stdout:
                    if line.strip() == 'done':
                        return
                    yield tuple(map(int, line.split()))
                raise RuntimeError('Missing response from column scan')
            try:
                yield read
            finally:
                proc.stdin.close()
            assert proc.wait(timeout=10) == 0


def search(witnesses, columns, scan, size):
    totals = Counter()
    for group in columns.values():
        table = slots(group[0])
        for offset in range(0, len(group), 64):
            needed = pack(bool(pair - witnesses.keys()) for pair in table)
            if not needed:
                break
            totals['requests'] += 1
            totals['slots'] += needed.bit_count()
            for start, step in scan(size, needed, group[offset:offset+64]):
                totals['survivors'] += 1
                if all(fmpz(start + i*step).is_prime() for i in range(13)):
                    totals['prime'] += 1
                    key = code(from_line(start, step))
                    # Starts are 1 modulo 8, width is -2 modulo 8.
                    row_class = ((1-start)//2) % 4
                    assert key in table[4*row_class + step//WIDTH % 4]
                    witnesses.setdefault(key, (start, step))
    print('Rows, scan totals, represented', size, totals, len(witnesses))


def main():
    ctx.threads = 1
    begin = perf_counter()
    windows = sorted(grid())
    assert len(windows) == len(set(windows)) == 596
    seen = defaultdict(list)
    for line in windows:
        seen[code(from_line(*line))].append(line)
    assert len(seen) == 345 and seen[code(from_line(*ORIGINAL))] == [ORIGINAL]
    print('Original parameters and code', from_line(*ORIGINAL), code(from_line(*ORIGINAL)))
    witnesses = {key: lines[0] for key, lines in seen.items()}
    columns = groups()
    assert sorted(key for group in columns.values() for pair in slots(group[0])
                  for key in pair) == list(range(512))
    with scanner() as scan:
        for size in (16384, 32768, 65536):
            search(witnesses, columns, scan, size)
            if len(witnesses) == 512:
                break
    assert len(witnesses) == 512
    out = ['code,first,step']
    for key, (start, step) in sorted(witnesses.items()):
        params = from_line(start, step)
        assert code(params) == key
        terms = [start + i*step for i in range(13)]
        assert all(fmpz(n).is_prime() for n in terms)
        assert matrix(params) == pack(nonsquare(terms[j], terms[i]) for i, j in PAIRS)
        out.append(f'{key},{start},{step}')
    raw = ('\n'.join(out) + '\n').encode()
    print('Maximum end', max(a+12*d for a, d in witnesses.values()))
    print('SHA256, elapsed seconds', sha256(raw).hexdigest(), perf_counter()-begin)
    (HERE/'prime_thirteen_residues.csv').write_bytes(raw)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable the witness checks')
    main()
