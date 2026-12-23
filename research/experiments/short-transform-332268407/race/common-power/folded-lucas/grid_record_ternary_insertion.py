"""Lift visible Prime Grid pixels by inserting a long run in the sphere tree."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, arb_mat, ctx, fmpz, fmpz_mod_ctx

from grid_record_ternary_period import HEIGHT, SHIFT
from grid_record_ternary_words import exact_block
from grid_sphere_tree import child, tree, viewer
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH

DEPTH = 12
SOURCE = 2*DEPTH+3
K = SHIFT//2
TARGET = SOURCE+2*K
LIMIT = 65535
WORDS = tuple(product((-1, 1), repeat=DEPTH))


def point(word):
    v = (1, 1, 1)
    for sign in word:
        v = child(v, sign)
    u, y, z = v
    return 2*u, y, z


def source_grid(e=SOURCE):
    traces = [t for t in range(1, isqrt(1 << e)+1, 2) if t % 3 and (1 << e)-t*t <= LAST]
    pixels = viewer(e, traces)
    assert all(bool(mark) == bool(fmpz((1 << e)-t*t).is_prime())
               for mark, t in zip(pixels, traces, strict=True))
    marked = {t for t, bit in zip(traces, pixels, strict=True) if bit}
    points = [(2*u, y, z) for u, y, z in tree((e-3)//2)]
    flags = np.array([abs(z) in marked for x, y, z in points])
    assert len(marked) == int(flags.sum())
    return points, flags


def check_period():
    ring = fmpz_mod_ctx(3**HEIGHT)
    assert exact_block((1,), ring)**K == exact_block((), ring)
    assert pow(4, K, 3**HEIGHT) == 1


def seven_cycle(points):
    """Predict the forbidden extensions before computing any large power."""
    blocked = []
    for x, y, z in points:
        axis = (x+y+z) % 7
        slope = (4*(3*x+5*y)) % 7
        assert (slope*slope+4*axis*z-2*axis*axis-2) % 7 == 0
        row = []
        v = (x//2, y, z)
        for i in range(7):
            t = (z+slope*i-axis*i*i) % 7
            assert (v[2]-t*2**i) % 7 == 0
            row.append(t*t % 7 == 1)
            v = child(v, 1)
        assert sum(row) == (2 if axis == 0 else 3 if axis in (1, 6) else 4)
        blocked.append(row)
    return np.array(blocked)


def insertion_point(index, position, length):
    word = WORDS[index]
    return point(word[:position]+(1,)*length+word[position:])


def group_insertions():
    # A canonical slot is at the end or immediately before a minus.
    groups = defaultdict(list)
    for index, word in enumerate(WORDS):
        for position in range(DEPTH+1):
            if position < DEPTH and word[position] == 1:
                continue
            key = tuple(insertion_point(index, position, i)[2] for i in range(3))
            groups[key].append((index, position))
    sizes = Counter(map(len, groups.values()))
    assert sizes == {1: 26848, 2: 912}
    print("Distinct words, values, multiplicities", sum(map(len, groups.values())),
          len(groups), dict(sizes))
    return groups


def plane_map(pair):
    """Compute the fixed plane isometry and check it on a recurrence basis."""
    left, right = pair
    assert left[0] != right[0] and left[1] == right[1]
    samples = [(insertion_point(*left, i), insertion_point(*right, i)) for i in range(3)]
    (x, y, _), (X, Y, _) = samples[0]
    norm = x*x+3*y*y
    for sign in (1, -1):
        g = X*x+3*sign*Y*y
        h = Y*x-X*sign*y
        if all((X*norm, Y*norm) == (x*g-3*sign*y*h, x*h+sign*y*g)
               for (x, y, _), (X, Y, _) in samples):
            divisor = gcd(norm, g, h)
            return g//divisor, h//divisor, norm//divisor, sign
    raise AssertionError("Missing plane isometry")


def size_check(keys, e=SOURCE, k=K):
    """Bound N and separate |z| rigorously using the recurrence for z_i / 2^i."""
    ctx.prec = 160
    half = arb(1)/2
    transition = arb_mat([[0, 1, 0], [0, 0, 1], [1, half, -half]])**k
    a, b, c = transition[0, 0], transition[0, 1]/2, transition[0, 2]/4
    ordered = sorted(abs(a*x+b*y+c*z) for x, y, z in keys)
    gap = min(y-x for x, y in zip(ordered, ordered[1:]))
    ratio = 1-ordered[-1]**2/(1 << e)
    assert gap > 0 and ratio > 0
    digits = ((e+2*k)*arb(2).log()+ratio.log())/arb(10).log()
    assert digits > 100_000_000
    return gap, ratio, digits


def rows_mod(primes, power):
    """First row of the integer trace companion raised to a power, for each prime."""
    matrix = np.array([[0, 1, 0], [0, 0, 1], [8, 2, -1]], np.int64)
    matrix = np.broadcast_to(matrix, (len(primes), 3, 3))
    row = np.zeros((len(primes), 1, 3), np.int64)
    row[:, 0, 0] = 1
    moduli = primes[:, None, None]
    while power:
        if power % 2:
            row = row @ matrix % moduli
        matrix = matrix @ matrix % moduli
        power //= 2
    return row[:, 0]


def trial(keys, e=SOURCE, k=K, low=3, high=LIMIT):
    # For odd E, a prime divisor requires 2 to be a quadratic residue.
    primes = np.array([p for p in small_primes(high) if p >= low and p % 8 in (1, 7)], np.int64)
    base = np.array([pow(2, e+2*k, int(p)) for p in primes])
    rows = rows_mod(primes, k)
    values = np.array(keys, np.int64)
    assert 3*high*max(high, int(abs(values).max())) < 2**63
    factors = np.zeros(len(values), np.int64)
    for start in range(0, len(primes), 48):
        batch = slice(start, start+48)
        keep = np.flatnonzero(factors == 0)
        moduli = primes[batch, None]
        t = rows[batch] @ values[keep].T % moduli
        hits = (t*t-base[batch, None]) % moduli == 0
        any_hit = hits.any(axis=0)
        factors[keep[any_hit]] = primes[start+hits[:, any_hit].argmax(axis=0)]
    return factors


def check_witnesses(groups, factors):
    """Recompute every reported divisor with the original signed branch matrix."""
    powers = {}
    for paths, p in zip(groups.values(), factors.tolist(), strict=True):
        if not p:
            continue
        if p not in powers:
            assert fmpz(p).is_prime()
            matrix = exact_block((1,), fmpz_mod_ctx(p))**K
            powers[p] = [[int(matrix[i, j]) for j in range(3)] for i in range(3)]
        for index, slot in paths:
            word = WORDS[index]
            v = point(word[:slot])
            x, y, z = [sum(a*b for a, b in zip(row, v, strict=True)) for row in powers[p]]
            for s in word[slot:]:
                x, y, z = 2*z, s*x-y, s*x+3*y
            assert (pow(2, TARGET, p)-z*z) % p == 0
    print("Verified distinct prime divisors", len(powers))


def example(points):
    x, y, z = points[3832]
    n = (1 << SOURCE)-z*z
    row, column = divmod(LAST-n, WIDTH)
    assert n == 129042103 and (column, row) == (10727, 12445)
    matrix = exact_block((1,), fmpz_mod_ctx(49))**K
    residue = sum(int(matrix[2, j])*w for j, w in enumerate((x, y, z))) % 49
    assert residue == 36 and (pow(2, TARGET, 49)-residue**2) % 49 == 35
    print("Example pixel, x, y, lifted z and N modulo 49", n, column, row, residue, 35)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    points, flags = source_grid()
    assert points == [point(word) for word in WORDS]
    assert flags.sum() == 803
    check_period()
    grid = seven_cycle(points)
    by_step = grid[flags].sum(axis=0).tolist()
    assert by_step == [0, 481, 503, 265, 272, 482, 492]
    print("Divisible by 7 for each step from 0 through 6, all and prime sources",
          grid.sum(axis=0).tolist(), by_step)
    groups = group_insertions()
    keys = list(groups)
    print("Minimum normalized spacing, N / 2^E, minimum log10(N)", *size_check(keys))
    factors = trial(keys)
    check_witnesses(groups, factors)
    assert (factors == 0).sum() == 5117
    print("All distinct values, survivors", len(keys), int((factors == 0).sum()))
    maps = Counter()
    first = Counter()
    appended = np.full(len(points), -1, np.int64)
    for paths, p in zip(groups.values(), factors.tolist(), strict=True):
        if len(paths) == 2:
            maps[plane_map(paths)] += 1
            first[p] += 1
            assert not any(flags[index] for index, slot in paths)
        for index, slot in paths:
            if slot == DEPTH:
                assert len(paths) == 1
                appended[index] = p
    print("Pair maps and first factors", dict(maps), dict(first))
    assert maps == {(1, 4, 7, -1): 534, (1, -4, 7, -1): 370, (-71, 20, 79, -1): 8}
    assert first == {7: 907, 79: 5}
    assert np.all(appended >= 0) and np.array_equal(grid[:, K % 7], appended == 7)
    assert (appended == 0).sum() == 727 and (appended[flags] == 0).sum() == 97
    print("Append survivors from prime and composite sources",
          int((appended[flags] == 0).sum()), int((appended[~flags] == 0).sum()))
    example(points)
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
