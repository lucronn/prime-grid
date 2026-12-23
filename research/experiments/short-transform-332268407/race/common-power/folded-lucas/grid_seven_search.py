"""Verify the rotation period, jump to large exponents, and certify scaled selections."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_cube_control import forms
from grid_run_theta import odd_pairs
from grid_seven_rotation import bins, histograms, rotation
from grid_sphere_sections import packed, transform

PAIRS = ((28, 61, 1), (29, 53, 2))


def coordinates(d):
    delta, gamma = rotation(d)
    scale = -pow(delta, -1, 4*d)
    cols = np.array([(pow(5, i, 4*d)*scale % (4*d))//4 for i in range(d)])
    rotated = ((4*cols+1)*pow(gamma, -4, 4*d) % (4*d))//4
    return cols, rotated


def period_checks():
    cols, _ = coordinates(16)
    for m, value in ((7, 0xce59), (11, 0x1fd9), (15, 0xded9)):
        power = 8 << (2*m)
        hits = [x if x % 4 == 1 else -x for x in range(3, isqrt(power//7)+1, 6)
                if odd_pairs(power-7*x*x)]
        assert packed(transform(bins(np.array(hits), 16)[cols] % 2)) == value

    cols, rotated = coordinates(128)
    rows = dict(histograms(128, 131))
    terms = {}
    for m in range(min(rows), 128):
        raw = packed(transform(rows[m+4][cols] ^ rows[m][rotated]))
        assert raw & -raw == 1 << m
        terms[m] = raw >> m
    checked = 0
    for n in range(1, 16):
        for m in range(2*n+3, 128-7*n):
            value = 0
            for j in range(n+1):
                if j & ~n == 0:
                    value ^= terms[m+6*j]
            assert value & -value == 1 << n
            checked += 1
    print("Exact orders of finite differences checked", checked)


def reduce_pair(d, gap):
    """Reduce m=d-gap to a congruent depth small enough for the residue transfer."""
    width = 1 << (gap-1).bit_length()
    m = d-gap
    threshold = 2*width+3
    assert m >= threshold
    small = threshold+(m-threshold) % (6*width)
    size = 1 << (small+gap-1).bit_length()
    assert small+gap == size
    return small, size, width


def read_pair(bits, gap, spacing):
    d = 1 << bits
    m = d-gap
    e, other = 2*m+3, 2*m+3+spacing*d
    assert all(fmpz(power-2).is_prime() for power in (e, other))
    delta, gamma = rotation(d)
    k = (other-e)//2
    assert pow(gamma, k, 4*d) == 1
    small, size, width = reduce_pair(d, gap)
    assert k >= width and k % width == 0
    assert size//2 >= width and size//2 % width == 0
    # Compare two spacings. The first uses no rotation.
    last = small+size//2
    rows = {i: row for i, row in histograms(size, last)
            if i == last or (small <= i <= small+width and (i-small) % 4 == 0)}
    result = rows[small] ^ rows[last]
    assert np.all(result.reshape(-1, width) == result[:width])
    _, unit = rotation(size)
    turn = (4*np.arange(size)+1)*pow(unit, -width, 4*size) % (4*size)//4
    assert np.array_equal(result, rows[small][turn] ^ rows[small+width])

    # Read the target separately as a sum of normalized four-step differences.
    cols, rotated = coordinates(size)
    needed = range(small, small+gap, 4)
    coefficient = 0
    for i in needed:
        exponent = small+width-i-4
        multiply = pow(unit, -exponent, 4*size)
        positions = (4*cols+1)*multiply % (4*size)//4
        former = (4*rotated+1)*multiply % (4*size)//4
        raw = packed(transform(rows[i+4][positions] ^ rows[i][former]))
        assert raw & -raw == 1 << i
        coefficient ^= raw
    assert packed(transform(result[cols])) == coefficient
    label = -pow(delta, -1, 4*d) % (4*d)
    assert (7*label*label+1) % (8*d) == 0
    target = int(result[label//4 % width])
    assert target == coefficient.bit_count() % 2
    different = int(result[:width].sum())*(d//width)
    print("Pair, reduced depths, table, different, target residue, target bit",
          e, other, small, last, size, different, label, target)
    print("Opposite offsets", np.flatnonzero(result[:width]).tolist())
    return result[:width], different, target


def divisor_bound(bits, small_primes):
    """Upper bound sum 2^omega by allowing all divisors avoiding a few squares."""
    limit = isqrt((7 << bits)//3)

    def count(top, primes):
        if not primes:
            r = isqrt(top)
            return 2*sum(top//i for i in range(1, r+1))-r*r
        p = primes[0]
        return count(top, primes[1:])-count(top//(p*p), primes[1:])

    return limit, count(limit, small_primes)


def check_prime(n, r):
    """A deterministic base-three certificate for the dyadic progression."""
    factor = 1 << r
    if n <= 1 or n % 24 != 17 or n % factor != 1 or n >= factor**3:
        raise ValueError("Require n = 17 mod 24, n = 1 mod 2^r and n < 2^(3r)")
    if pow(3, (n-1)//2, n) != n-1:
        return False
    product, total = divmod((n-1)//factor, factor)
    disc = total*total-4*product
    return not (product > 0 and total > 0 and disc >= 0 and isqrt(disc)**2 == disc)


def label_root(r):
    """Lift 1+7x² = 0 by doubling the precision of the reciprocal square root."""
    x = fmpz(1)
    bits = 3
    while bits < r:
        bits = min(2*bits-2, r)
        x = ((x*(3+7*x*x)) >> 1) & ((fmpz(1) << (bits-1))-1)
    return int(x)


def progression(e, r):
    """Use signed x = 1 mod 4 and divisible by three."""
    modulus = 1 << (r-1)
    residue = label_root(r)
    x0 = residue+modulus*((-residue*pow(modulus, -1, 3)) % 3)
    bound = int(((fmpz(1) << e)//7).isqrt())
    first = x0-((bound+x0)//(3*modulus))*3*modulus
    return range(first, bound+1, 3*modulus)


def locate(e, r, read):
    """Choose a marked signed label from odd child sums, then test it."""
    if e % 2 == 0 or r < 4 or not e < 3*r:
        raise ValueError("Expected odd e < 3r with r >= 4")
    labels = progression(e, r)
    if not labels:
        return None
    half = 1 << (r-1)
    stride = half*2
    for start in (labels.start % half, labels.start % half + half):
        if not read(start, stride):
            continue
        x = start + stride*((-start*pow(stride, -1, 3)) % 3)
        x = labels.start + (x-labels.start) % (3*stride)
        while x+3*stride <= labels[-1]:
            if not read(x % (2*stride), 2*stride):
                x += 3*stride
            stride *= 2
        assert x in labels
        n = (1 << e)-7*x*x
        return x, n, check_prime(n, r)
    return None


def select_visible():
    row = dict(histograms(256, 11))[11]
    queries = []

    def read(x, stride):
        assert x % 4 == 1 and stride <= 1024
        parity = int(row[x//4::stride//4].sum()) % 2
        queries.append((x, stride, parity))
        return parity

    result = locate(25, 9, read)
    assert result == (-867, 28_292_609, True)
    print("Viewer selection, queries", result, queries)


def certification():
    cases = primes = 0
    for e in range(13, 76, 2):
        r = e//3+1
        labels = progression(e, r)
        if e <= 31:
            direct = [t for t in range(3, isqrt((1 << e)//7)+1, 6)
                      if (1+7*t*t) % (1 << r) == 0]
            assert sorted(map(abs, labels)) == direct
        for x in labels:
            n = (1 << e)-7*x*x
            prime = bool(fmpz(n).is_prime())
            assert check_prime(n, r) == prime
            cases += 1
            primes += prime
    for bits in (31, 32, 63, 127, 1024, 8192):
        x = label_root(bits)
        assert 0 < x < 1 << (bits-1) and x % 4 == 1
        assert (1+7*x*x) % (1 << bits) == 0
    # Two children of the same viewer column have opposite primality.
    for x, prime in ((-867, True), (-99, False)):
        n = (1 << 25)-7*x*x
        assert x % 32 == 29 and odd_pairs(n)
        assert check_prime(n, 9) == prime
    print("Scaled certificates, primes", cases, primes)


def bounds():
    for bits, primes, limit, expected, e in (
            (53, (2,), 144_971_715, 2_110_271_066, 536_870_793),
            (55, (2, 3, 5, 7, 11, 13, 17), 289_943_430, 3_693_506_317, 1_073_741_721)):
        assert divisor_bound(bits, primes) == (limit, expected)
        assert expected < 4*(e-2)
    ctx.prec = 125
    log2 = arb(2).log()
    assert 100_000_000*arb(10).log() < 332_192_810*log2
    assert isqrt((1 << 62)//63) == 270_557_508
    # One step at the very end of the positive x interval already exceeds the cutoff.
    assert (1_073_741_721-1)//2 > 332_192_810


def class_check():
    # For squarefree 7p the reduced-form count equals the fundamental class number.
    counts = forms(7 << 19)
    kernels = set()
    for e in (7, 9, 13, 15, 19):
        for x in range(3, isqrt((1 << e)//7)+1, 6):
            n = (1 << e)-7*x*x
            odd = [int(p) for p, v in fmpz(n).factor() if v % 2]
            if len(odd) == 1:
                p = odd[0]
                assert p % 24 == 17 and p not in kernels and counts[7*p] % (4*(e-2)) == 0
                kernels.add(p)
    assert len(kernels) == 18
    print("Small class numbers checked", len(kernels))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    period_checks()
    select_visible()
    certification()
    bounds()
    class_check()
    assert read_pair(*PAIRS[0])[1:] == (117_440_512, 1)
    assert read_pair(*PAIRS[1])[1:] == (285_212_672, 0)
    print("CPU seconds", round(process_time()-start, 3))
