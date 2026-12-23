"""Use aligned Prime Grid pixels to screen the two signed seven-grid progressions."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_seven_search import label_root
from grid_sphere_tree import viewer
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST, WIDTH
from principal_factorial_screen import remainder_tree

EXPONENTS = (536_870_793, 805_306_249)
PERIOD = 5*11*13
CUTOFF = (1 << 20)-1
TABLE = Path(__file__).with_suffix(".npz")
EXPECTED = (
    ((112_385_425, 39_196_625, 29_440_186),
     "e9e947e2b685b7a4fc06d99414dfa8e8e2618dd922149ccb484aeef1733a9608"),
    ((112_385_424, 39_194_896, 29_436_801),
     "f94d4a0608c075a6fcaff636d913292430d9e8cdc4fb1b836e990dbe68ab0c25"),
)


def pixels(e):
    """Use both halves of the actual viewer and an independent primality check."""
    x = np.arange(3, isqrt((1 << e)//7)+1, 6)
    x = x[(1 << e)-7*x*x <= LAST]
    n = (1 << e)-7*x*x
    prime = viewer(e, x, 7).astype(bool)
    assert np.array_equal(prime, [bool(fmpz(int(v)).is_prime()) for v in n])
    return x, n, prime


def overlay(e, sign):
    x, n, p = pixels(e)
    y, values, flags = pixels(e+2)
    mapped = abs(2*x+sign*3*PERIOD)
    inside = (mapped >= y[0]) & (mapped <= y[-1])
    indexes = (mapped[inside]-y[0])//6
    assert np.array_equal(y[indexes], mapped[inside])
    assert len(np.unique(indexes)) == len(indexes)
    n, p = n[inside], p[inside]
    other, q = values[indexes], flags[indexes]
    assert np.all((other-4*n) % PERIOD == 0)
    eligible = np.gcd(n, PERIOD) == 1
    assert np.all(eligible | ~(p | q))
    pairs = np.flatnonzero(p & q)
    print("Viewer powers, eligible/total, prime counts and pairs",
          e, e+2, int(eligible.sum()), len(n), int(p.sum()), int(q.sum()), len(pairs))
    print("Independent placement before and after shared exclusions",
          *(round(p.sum()*q.sum()/size, 3) for size in (len(n), eligible.sum())))
    return n, other, p, q, eligible


def lifted(r):
    """Newton's update using only the high half of the error."""
    if r < 3:
        raise ValueError("The lifting branch starts at three bits")
    if r == 3:
        return fmpz(1)
    k = (r+3)//2
    x = lifted(k)
    error = (7*(x*x)+1) >> k
    correction = (x*error) & ((fmpz(1) << (r-k))-1)
    return x+(correction << (k-1))


def central(x0, r):
    """Enclose x0/(3U) and sqrt(2^60/63) to 64 fractional bits."""
    scale = 1 << 64
    shift = int(x0 >> (r-1-64))//3
    radius = isqrt((scale**2 << 60)//63)
    # Both endpoints have the same floor throughout their enclosing intervals.
    lo = (radius+shift)//scale
    hi = (radius-shift)//scale
    assert lo == (radius+shift+2)//scale
    assert hi == (radius-shift-1)//scale == (radius-shift+1)//scale
    return range(-lo, hi+1)


def positions(exponent, root, primes, half_gaps):
    r = (exponent-3)//2-28
    unit = fmpz(1) << (r-1)
    x = root & (unit-1)
    assert x % 4 == 1 and ((7*(x*x)+1) & (2*unit-1)) == 0
    x0 = x+unit*int((-x*pow(2, 1-r, 3)) % 3)
    assert x0 % 3 == 0 and 0 < x0 < 3*unit
    labels = central(x0, r)
    offset = int(x0 % PERIOD)*pow(3*pow(2, r-1, PERIOD), -1, PERIOD) % PERIOD
    print("Exponent, precision, x0 and T mod 715, inclusive bounds",
          exponent, r, int(x0 % PERIOD), offset, labels[0], labels[-1])

    # Reduce the huge x0 once for all primes, then verify both zeros in the original n.
    residues = remainder_tree(primes, x0)
    centers = np.empty(len(primes), dtype=np.int64)
    for i, (p, gap, residue) in enumerate(zip(primes, half_gaps, residues, strict=True)):
        step = 3*pow(2, r-1, p) % p
        center = int(residue)*pow(step, -1, p) % p
        centers[i] = center
        power = pow(2, exponent, p)
        for j in (gap-center, -gap-center):
            assert (power-7*((int(residue)+step*j) % p)**2) % p == 0
    for p in (5, 11, 13, 31, 43, primes[-1]):
        assert int(x0 % p) == residues[primes.index(p)]

    # Check a window independently by taking gcds with the full primorial.
    modulus = fmpz.primorial_ui(CUTOFF)
    reduced = x0 % modulus
    increment = (3*unit) % modulus
    power = pow(fmpz(2), exponent, modulus)
    data = np.column_stack((primes, half_gaps, centers))
    for j in (-1, 0, 1, 2, 3, labels[0], labels[-1]):
        n = (power-7*((reduced+j*increment) % modulus)**2) % modulus
        actual = n.gcd(modulus)
        expected = fmpz(1)
        for p in divisors(data, j):
            expected *= int(p)
        assert actual == expected
    return labels, centers


def divisors(data, j):
    """Read every trial factor at a single signed label from a three-column table."""
    p, gap, center = data.astype(np.int64, copy=False).T
    return p[((j+center)**2-gap**2) % p == 0]


def scan(data, labels):
    """Strike two progressions per prime in memory-bounded segments."""
    primes, gaps, centers = data.T
    left, right = (gaps-centers) % primes, (-gaps-centers) % primes
    digest = sha256()
    passed = [0, 0, 0]
    block = 1 << 24
    for start in range(labels.start, labels.stop, block):
        flags = np.ones(min(block, labels.stop-start), np.uint8)
        lower = 0
        for k, limit in enumerate((13, WIDTH, CUTOFF)):
            upper = int(np.searchsorted(primes, limit, side="right"))
            for i in range(lower, upper):
                p = int(primes[i])
                flags[(int(left[i])-start) % p::p] = 0
                flags[(int(right[i])-start) % p::p] = 0
            passed[k] += np.count_nonzero(flags)
            lower = upper
        digest.update(np.packbits(flags, bitorder="little").tobytes())
    print("Total, survivors through 13, 32767 and 1048575", len(labels), *passed)
    print("SHA256", digest.hexdigest())
    return tuple(passed), digest.hexdigest()


def screen():
    for r in (3, 4, 5, 63, 109, 512, 4099):
        assert lifted(r) == label_root(r)
    primes = [p for p in small_primes(CUTOFF) if p > 3 and pow(14, p//2, p) == 1]
    assert len(primes) == 41_011
    # Every prime coprime to 14 has two roots or none, according to its class mod 56.
    split = {p % 56 for p in primes}
    assert len(split) == 12
    assert primes == [p for p in range(5, CUTOFF+1, 2)
                      if p % 56 in split and fmpz(p).is_prime()]
    gaps = []
    for p in primes:
        b = int(fmpz((1 << 61)*pow(63, -1, p) % p).sqrtmod(p))
        assert b and (63*b*b-(1 << 61)) % p == 0
        gaps.append(min(b, p-b))
    root = lifted((max(EXPONENTS)-3)//2-28)
    rows, bounds = [primes, gaps], []
    for e in EXPONENTS:
        labels, centers = positions(e, root, primes, gaps)
        rows.append(centers)
        bounds.append((labels.start, labels.stop))
    table = np.column_stack(rows)
    for i, (begin, end) in enumerate(bounds):
        data = table[:, [0, 1, i+2]]
        print("Factors at j from -3 to 3", [divisors(data, j).tolist() for j in range(-3, 4)])
        result = scan(data, range(begin, end))
        assert result == EXPECTED[i]
    np.savez_compressed(TABLE, exponents=EXPONENTS, bounds=bounds,
                        columns=table.astype(np.int32))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    for e, sign in ((27, 1), (23, -1)):
        n, other, p, q, eligible = overlay(e, sign)
        for row in (n, other):
            hit = int(row[np.flatnonzero(p & q)[0]])
            y, x = divmod(LAST-hit, WIDTH)
            print("First overlap, viewer x and y", hit, x, y)
    screen()
    print("CPU seconds", round(process_time()-started, 3))
