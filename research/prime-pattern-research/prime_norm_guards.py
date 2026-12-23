"""Extra inert CRT rows and the last possible upper diagonal of the norm tree."""

from collections import Counter, defaultdict
from math import isqrt, prod

from prime_cache_edges import actual_points
from prime_norm_tree import moments, operands, panels, read_tree, reductions
from prime_row_origin import crt
from structure import primes_through


def witness_table(size):
    witnesses = [0]*size
    for prime in primes_through(isqrt(96*size+31)):
        if prime % 3 != 2 or prime == 2:
            continue
        first = -31*pow(96, -1, prime) % prime
        for t in range(first, size, prime):
            if (31+96*t) % (prime*prime) and not witnesses[t]:
                witnesses[t] = prime
    return witnesses


def guard_panel():
    size = 15
    witnesses = witness_table(2*size*8192)
    stats = Counter()
    cases = []
    for stride in range(8, 8193, 8):
        for r in range(stride):
            if not all(witnesses[r+i*stride] for i in range(size, 2*size)):
                continue
            points = actual_points([31+96*(r+i*stride) for i in range(size)])
            if not points:
                continue
            assert not actual_points([31+96*(r+i*stride) for i in range(size, 2*size)])
            residues = {96: 31}
            for i in range(size, 2*size):
                p = witnesses[r+i*stride]
                rem = -i*96*stride % p
                assert residues.setdefault(p, rem) == rem
                assert (31+96*(r+i*stride)) % (p*p) != 0
            assert (31+96*r-crt(residues)) % prod(residues) == 0
            stats["reused assignments"] += size+1-len(residues)
            low, high = operands(stride, size)
            scale = 1
            while stride % scale == 0:
                bins = reductions(stride, r, size, low, high, scale, stats)
                target = defaultdict(list)
                for i, x, _ in points:
                    target[((x*x-1)//24) % scale].append(i)
                assert all(value == moments(target[a]) for a, value in bins.items())
                stats["levels"] += 1
                scale *= 2
            cases.append((stride, r))
            if len(cases) == 8:
                print("extra guard rows", cases, dict(stats))
                return
    raise AssertionError(cases)


def last_corner():
    length = 3
    for stride in range(2, 513):
        left, right = operands(stride, length)
        bins = defaultdict(list)
        for e in left:
            for f in right:
                turn, address = divmod(e+f, stride)
                bins[address].append(turn)
        for address in sorted(bins):
            slots = bins[address]
            if set(i for i in slots if i >= length) != {2*length-1}:
                continue
            label = 31+96*address
            points = actual_points([label+i*96*stride for i in range(length)])
            expected = moments([i for i, x, y in points])
            got = reductions(stride, address, length, left, right, 1, Counter())[0]
            assert got != expected and got == moments(slots)
            print("last diagonal only inside clips", stride, address, expected, got)
            return
    raise AssertionError("missing upper-diagonal example")


def depth32():
    stats = [Counter(), Counter()]
    for length, step, anchor in panels():
        points = actual_points([anchor+i*step for i in range(length)])
        word = 0
        for i, x, y in points:
            word ^= 1 << i
        for mode in (0, 1):
            assert word == read_tree(points, 32, mode, stats[mode])
    print("depth 32", [dict(row) for row in stats])


def second_axis():
    stats = [Counter(), Counter()]
    for length, step, anchor in panels():
        points = actual_points([anchor+i*step for i in range(length)])
        expected = 0
        for i, x, y in points:
            expected ^= 1 << i
        for mode in (0, 1):
            assert expected == read_tree(points, 24, mode, stats[mode], second_axis=12)
            stats[mode]["complete rows"] += 1
    assert all(not row["unresolved terminal"] for row in stats)
    print("second axis", [dict(row) for row in stats])


if __name__ == "__main__":
    guard_panel()
    last_corner()
    depth32()
    second_axis()
