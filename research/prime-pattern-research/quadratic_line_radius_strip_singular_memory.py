"""Finite bounds on two-sided recurrence shortcuts for a complete singular row."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod

from flint import fmpz

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_anchored import marker, symbol
from quadratic_line_radius_strip_cofactor import combine
from quadratic_line_radius_strip_singular_budget import N, Y, triangular
from structure import primes_through


LAST = triangular(N - 1)
LEVEL = 110_200_000
SCALE = 10**24
WHEEL = F(2354, 100)
RATE = WHEEL / (LEVEL * F(693147, 10**6))
MARGINAL = 1023 * SCALE // 10**10
MAX_D = 2**22
SHORT = ((2, 257), (3, 373))
WIDE = SHORT + ((4, 733), (5, 1009), (6, 1699), (7, 3001))
STRETCHES = (32, 128, 512, 2048)


def round_up(value):
    return -(-value.numerator // value.denominator)


def magnitudes():
    counts, _ = prime_quotients(26)
    available = counts[2**26] - counts[2**24]
    assert available > 2**21 and LAST < 2**24 * 2**24
    bits = 111_505_902 + 26 * 2**21
    main = 332_192_809 - bits - 28
    assert main > 166_160_000 and 166_096_416 + 29 + 22 < main - 100
    assert N - 1 + 2 * 900_000 <= 2**21
    assert 900_000 < triangular(N // 2) < LAST - 900_000
    assert LAST < Y**2 and 9 * MAX_D < Y**2
    assert 2 * LEVEL + 18 * 27 + 48_000 + 40 < 220_686_900 - 200
    assert 43_388 - 48_000 + 40 < -200
    assert 166_096_416 + 40 < 220_686_900 - 200
    assert 332_192_809 - 96_000 > LEVEL and 48_000 // 19 + 1 <= 2530
    assert F(355, 113)**2 / 6 * F(3, 4) * F(8, 9) * F(48, 49) < F(1075, 1000)
    assert WHEEL * (1 + F(2, Y)) / F(7, 2) < F(674, 100)
    eligible = sum(gcd(s, 42) == 1 for s in range(2, 4097))
    assert eligible == 1169
    print("Last, available primes, CRT bits, log2 main floor, small s",
          LAST, available, bits, main, eligible)


def sieve_line(primes, prefix):
    """Upper line for every translate, independent of its prescribed residues."""
    density = prod(F(q - 1, q) for q in primes[:prefix])
    tail = primes[prefix:]
    sigma = sum(F(1, q) for q in tail)
    pairs = (sigma**2 - sum(F(1, q*q) for q in tail)) / 2
    error = 2**prefix * (1 + len(tail) + comb(len(tail), 2))
    return density * (1 - sigma + pairs), error


@cache
def lines(wide):
    grid = WIDE if wide else SHORT
    primes = [q for q in primes_through(max(limit for _, limit in grid)) if 42 % q]
    return [(round_up(slope * SCALE), error) for prefix, limit in grid
            for slope, error in [sieve_line([q for q in primes if q <= limit], prefix)]]


def block_mass(d, blocks, mode):
    prime = d * SCALE
    if mode != "none":
        for slope, error in lines(mode == "average"):
            prime = min(prime, slope*d + (error*SCALE + blocks - 1)//blocks)
    return prime + 75*d*(SCALE//1000) + 1170*SCALE


@cache
def joint(k):
    h = k + 1
    w = RATE * F(Y, Y - 1)**comb(h, 2)
    return factorial(h) * w**h


# Bernoulli gives (1-1/Y)^(-2530) <= (1-2530/Y)^(-1).
LARGE = 2 * (RATE * F(Y, Y - 2530))**2


def interior(d, k, blocks, mode):
    mass = block_mass(d, blocks, mode)
    small = joint(k) * F(mass, SCALE)**k
    # The k original blocks form one interval. Selected blocks can be disjoint.
    allowance = F(2401, 100) if blocks == k else k * F(674, 100)
    medium = LARGE * (F(k*d, 4096) + allowance)
    return min(MARGINAL, 2 * round_up(SCALE * (small + medium + F(1, 2**100))))


def indices_through(t):
    return (isqrt(8*t + 1) + 1) // 2


def edges(width):
    assert 2 * width <= LAST
    return indices_through(width - 1) + N - indices_through(LAST - width)


def row_cap(d, k, positions, mode):
    # Assign the available positions to the worst bands first.
    count = min(positions, edges(k*d))
    cap = count * MARGINAL
    best = interior(d, k, k, mode)
    if mode == "average":
        for blocks in STRETCHES:
            new = min(positions, edges(blocks*d))
            cap += (new - count) * best
            count = new
            if count == positions:
                break
            best = min(best, interior(d, k, blocks, mode))
    return cap + (positions - count) * best


def optimize(d, positions, mode):
    return min((row_cap(d, k, positions, mode), k) for k in range(1, 10))


def success_upper(p, trials):
    # Binary powering with failure rounded down.
    survival, step = SCALE, SCALE - p
    while trials:
        if trials % 2:
            survival = survival * step // SCALE
        step = step * step // SCALE
        trials //= 2
    return SCALE - survival


def budgets():
    for positions, trials in ((N, 50), (57_170, 302)):
        for mode in ("none", "local", "average"):
            def price(d):
                p, k = optimize(d, positions, mode)
                return success_upper(p, trials), k

            low, high = 1, MAX_D
            assert price(low)[0] < SCALE//2 <= price(high)[0]
            while high - low > 1:
                middle = (low + high)//2
                if price(middle)[0] < SCALE//2:
                    low = middle
                else:
                    high = middle
            print("Rows, mode, (d, k, cap)", trials, mode, end=" ")
            for d in (N, 4*N, low, high):
                upper, k = price(d)
                print((d, k, f"{upper/SCALE:.12f}"), end=" ")
            print()


def complexity(bits):
    """Shortest homogeneous linear recurrence over the binary field."""
    length, current, prior, gap = 0, 1, 1, 1
    history = 0
    for index, bit in enumerate(bits):
        history = 2 * history + bit
        if (current & history).bit_count() % 2:
            old = current
            current ^= prior << gap
            if 2 * length <= index:
                length, prior, gap = index + 1 - length, old, 0
        gap += 1
    return length


def consistent(bits, d):
    """Solve the finite linear equations by row elimination, with RHS at bit 0."""
    basis = {}
    for i in range(d, len(bits)):
        row = sum(bits[i-j] << j for j in range(d+1))
        while row > 1:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
        if row == 1:
            return False
    return True


def check_bits(bits):
    for seq in (bits, bits[::-1]):
        length = complexity(seq)
        assert consistent(seq, length)
        assert not length or not consistent(seq, length-1)
        last = -1
        for i, bit in enumerate(seq):
            if bit:
                assert i - last <= length
                last = i
    return min(complexity(bits), complexity(bits[::-1]))


def miniatures():
    stats = Counter()
    for width in range(1, 9):
        for bits in product(range(2), repeat=width):
            check_bits(bits)
            stats["patterns"] += 1
    for h, n in ((5, 2), (6, 4), (7, 4), (8, 8), (9, 8)):
        X, B = 3**(3*h-1), 147
        while 8*n*B < X:
            B *= 9
        left = B * (2*n-1)**2
        D = 3
        while D**3 <= left + X:
            D *= 3
        assert B % D == 0
        r, m = combine(8, 16, 1, D), 16*D
        for q in primes_through(max(7, 2*n))[2:]:
            value = 2 if q == 7 else next(a for a in range(1, q) if symbol(3*a, q) == -1)
            r, m = combine(r, m, value, q), m*q
        start = left + X//2 + 1
        centers = range(start + (r-start) % m, left + X, m)
        assert centers
        for center in centers:
            stats["rows"] += 1
            labels = [center - B*(1+8*j) for j in range(triangular(n-1)+1)]
            bits = [marker(label) for label in labels]
            primes = [int(fmpz(label).is_prime()) for label in labels]
            span = check_bits(bits)
            stats["labels"] += len(bits)
            stats["primes"] += sum(primes)
            stats["false"] += sum(bits) - sum(primes)
            stats["above width"] += span > n
            assert all(bit >= p and value % 24 == 13 and value % 7 == 2
                       for bit, p, value in zip(bits, primes, labels))
            for i in range(n):
                j = triangular(i)
                assert labels[j] == center - B*(2*i+1)**2
                stats["target primes"] += primes[j]
                if sum(bits) == 1 and primes[j]:
                    assert span == 1 + min(j, len(bits)-1-j)
                    stats["singleton"] += 1
    assert stats["singleton"] and stats["above width"]
    print("Miniature rows and independent binary tests", dict(stats))


def reduced_sieve():
    primes = [5, 11, 13, 17]
    period = prod(primes)
    # The prescribed residues at distinct primes combine into one translate.
    flags = [int(gcd(i, period) == 1) for i in range(period)]
    count = 0
    for d in (1, 7, 32, 127, 511, period):
        bound = min(slope*d + error for slope, error in
                    (sieve_line(primes, prefix) for prefix in (0, 1, 2)))
        current = sum(flags[:d])
        high = current
        for j, bit in enumerate(flags):
            current += flags[(j+d) % period] - bit
            high = max(high, current)
        assert high <= bound
        count += period
    print("Reduced translated windows", count)


if __name__ == "__main__":
    magnitudes()
    budgets()
    miniatures()
    reduced_sieve()
