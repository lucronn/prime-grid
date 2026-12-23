"""Interval root census, direct controls and unweighted descent paths."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from subprocess import PIPE, run
from sys import argv
from tempfile import TemporaryDirectory
from time import perf_counter

from gfn_theta_lattice import width
from structure import progression_primes


FIRST = 631914000005
COUNT = 5510000
STEP = 150
L = 2**22


def endpoints():
    last = FIRST+STEP*(COUNT-1)
    assert FIRST % STEP == 5 and last < 2**40
    assert (last-FIRST)*700 < FIRST
    assert (90*700)**3 > last//5 and (8*700)**4 > last//5
    for d in (FIRST, last):
        bits, digits = (width(d << 40, radix, L) for radix in (2, 10))
        assert digits >= 100000000 and bits <= 333192839
        print("D, bits, digits, mixed and plain", d, bits, digits, bits-40*L-1, 40*L-1)


def descend(live, marks):
    visits = queries = 0
    odd_group = False
    while len(live) > 1:
        mid = len(live)//2
        a, b = live[:mid], live[mid:]
        if a[-1]-a[0] > b[-1]-b[0]:
            a, b = b, a
        visits += a[-1]-a[0]+1
        queries += 1
        queried = sum(1 << i for i in range(a[0], a[-1]+1))
        if (queried & marks).bit_count() % 2:
            odd_group = True
            live = a
        else:
            live = b
    return bool(marks & (1 << live[0])), visits, queries, odd_group


def controls():
    tested = hits = misses = full = 0
    for depth, width in ((1, 6), (2, 10), (3, 11)):
        for positions in combinations(range(width), 2**depth):
            for mask in range(2**len(positions)):
                marks = sum(1 << i for j, i in enumerate(positions) if (mask >> j) & 1)
                hit, visits, queries, odd_group = descend(positions, marks)
                assert queries == depth and visits <= positions[-1]-positions[0]
                assert not odd_group or hit
                assert not marks.bit_count() % 2 or hit
                tested += 1
                hits += hit
                misses += not hit and bool(mask)
                full += visits == positions[-1]-positions[0]
    assert hits and misses and full
    print("Path controls, hits, missed nonempty, tight costs", tested, hits, misses, full)


def census(bits):
    guards = progression_primes(2*L, 2**bits-1)
    assert len(guards) == {32: 44, 37: 1264}[bits]
    inputs = " ".join(map(str, guards)).encode()
    with TemporaryDirectory() as work:
        binary = Path(work)/"line"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             "-isystem", "/opt/homebrew/include", "gfn_theta_line.cpp", "-o", binary], check=True)
        start = perf_counter()
        cells = run([binary], input=inputs, stdout=PIPE, check=True, timeout=12).stdout
        print("Census incl. visit recurrence", perf_counter()-start)
    assert len(cells) == COUNT and cells.count(0)+cells.count(1) == COUNT
    digest = sha256(cells).hexdigest()
    print("M, digest", cells.count(1), digest)
    if bits == 37:
        assert cells.count(1) == 4203106
        assert digest == "77681e3c590392aedf1caaf66d59bac821eb74535c1b9a7b890b33563c087819"
    for i in [0, 1, COUNT-1, COUNT-2]+[j*COUNT//37 for j in range(1, 37)]:
        base = (FIRST+STEP*i) << 40
        assert cells[i] == all(pow(base, L, q) != q-1 for q in guards)
    assert cells.count(1) >= 2**22
    return cells


if __name__ == "__main__":
    endpoints()
    controls()
    census(int(argv[1]) if len(argv) > 1 else 37)
