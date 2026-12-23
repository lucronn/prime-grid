"""Check one scalar Lucas product for the archived plus and minus bands."""

from math import gcd, isqrt, lcm, log10, prod
from statistics import median
from time import process_time_ns

from flint import ctx, fmpz, fmpz_mod_poly_ctx
from gmpy2 import legendre

from product import progression, trace


def bands(log_length):
    length = 1 << log_length
    first = (1 << (log_length + 3 + (log_length % 2 == 0))) + 1
    assert first % 3 == 2
    plus = [(2 + 3 * i, length // 2, 1) for i in range(4)]
    minus = [(2 * first, length, -1)]
    return plus, minus


def labels(m, rows):
    for first, count, sign in rows:
        for j in range(count):
            d = first + 12 * j
            n = (d << m) + sign
            assert n % 24 == (17 if sign == 1 else 7)
            assert 1 < n < ((1 << m) - 1)**2
            yield n, d, sign


def blocks(rows):
    """Allow the separate positive control to use its single stride-3 row."""
    if len(rows) == 4 and all(sign == 1 for _, _, sign in rows):
        return 3, [(2, sum(length for _, length, _ in rows))]
    return 12, [(start, length) for start, length, _ in rows]


def paired(x, rows, width, modulus):
    """Use one offset polynomial for all padded progressions."""
    step, runs = blocks(rows)
    offsets = progression(x, step, 2*step, width, modulus)
    centers = []
    for start, length in runs:
        count = (length + 2 * width - 1) // (2 * width)
        double_center = 2*start + step * (2 * width - 1)
        centers.extend(progression(x, double_center, 4 * step * width, count, modulus))
    ring = fmpz_mod_poly_ctx(modulus)
    layer = [ring([v, 1]) for v in offsets]
    while len(layer) > 1:
        pairs = [layer[i] * layer[i+1] for i in range(0, len(layer)-1, 2)]
        if len(layer) % 2:
            pairs.append(layer[-1])
        layer = pairs
    result = fmpz(1)
    for value in layer[0].multipoint_evaluate(centers):
        result = (result * fmpz(int(value))) % modulus
    return result


def pooled(m, rows, width, modulus, compare=False):
    modulus = fmpz(modulus)
    x = -2 * pow(fmpz(3), -1, modulus) % modulus
    for _ in range(m - 2):
        x = (x*x - 2) % modulus
    tail = paired(x, rows, width, modulus)
    if compare:
        direct = fmpz(1)
        step, runs = blocks(rows)
        for start, length in runs:
            padded = length + (-length) % (2 * width)
            for j in range(padded):
                direct = direct * trace(x, start + step*j, modulus) % modulus
        assert tail == direct
    return int(modulus.gcd(tail))


def independent(m, n, d, sign):
    if sign == 1:
        return pow(3, (n-1)//2, n) == n-1
    # The negative band uses an odd multiplier d/2 at exponent m+1.
    value = trace(4, d//2, n)
    for _ in range(m - 1):
        value = (value * value - 2) % n
    return value == 0


def readout(g, m, bits):
    square = g*g
    delta = (square - 1)*(square - 3)
    hit = (-delta >> (3*m - 1)) & 1
    moment = ((delta + (1 << (2*m))) >> (2*m + 1)) % (1 << bits)
    return hit, moment


def best(rows):
    _, runs = blocks(rows)
    def slots(width):
        return width + sum((size + 2*width - 1)//(2*width) for _, size in runs)
    bound = 2 * isqrt(sum(size for _, size in runs)) + 4
    return min((slots(width), width) for width in range(1, bound))


def small_controls():
    plus_hits = minus_hits = count = shared = tests = 0
    for m, log_length in [(11, 4), (13, 5), (17, 6), (19, 7), (29, 6),
                          (37, 5), (47, 5), (61, 5), (79, 5), (127, 4)]:
        plus, minus = bands(log_length)
        rows = plus + minus
        entries = list(labels(m, rows))
        primes = set()
        for n, d, sign in entries:
            is_prime = bool(fmpz(n).is_prime())
            assert is_prime == independent(m, n, d, sign)
            if is_prime:
                primes.add(n)
                plus_hits += sign == 1
                minus_hits += sign == -1
        count += len(entries)
        for selected in (entries, entries[2::5], [e for e in entries if e[0] not in primes]):
            numbers = [n for n, _, _ in selected]
            expected = prod(primes.intersection(numbers))
            full = prod(numbers)
            reduced = lcm(*numbers)
            shared += reduced < full
            for h, width in [(full, best(rows)[1]), (reduced, 7)]:
                value = pooled(m, rows, width, h, compare=m <= 13)
                assert value == expected
                assert (value % 3 == 2) == (sum(n in primes and s == 1 for n, _, s in selected) % 2)
                assert (value % 8 == 7) == (sum(n in primes and s == -1 for n, _, s in selected) % 2)
                if m >= 37:
                    moment = sum(d*d for n, d, _ in selected if n in primes)
                    assert readout(value, m, m-3) == (expected > 1, moment)
                tests += 1
    print("labels, plus/minus primes, pooled checks, shared-factor subsets",
          count, plus_hits, minus_hits, tests, shared)


def square_class(c, r):
    return c > 0 and isqrt(c*r)**2 == c*r


def classified(a, b):
    return any(square_class((2*b+a)*b, r) and square_class((2*b-a)*b, s)
               for r, s in [(3, 6), (6, 3)])


def seed_controls():
    # Filter at good primes only. A bad reduction at a tiny prime may occur
    # for an otherwise valid trace with a large numerator or denominator.
    primes = [p for p in range(5, 10001) if p % 24 in (7, 17) and fmpz(p).is_prime()]
    tested = 0
    valid = []
    for b in range(1, 101):
        for a in range(-100, 101):
            if gcd(a, b) != 1 or abs(a) == 2*b:
                continue
            tested += 1
            det = a*a - 4*b*b
            passes = all(legendre(det, p) == (1 if p % 24 == 17 else -1)
                         and legendre((a + 2*b)*b, p) == -1
                         for p in primes if (b*det) % p)
            assert passes == classified(a, b)
            if passes:
                valid.append((a, b))
                assert b % 3 == 0
    assert [a for a, b in valid if b == 3] == [-2, 2]
    print("rational seeds tested, prime controls, passes", tested, len(primes), len(valid))
    previous, current = 2, -2
    for k in range(1, 66):
        b = 3**k
        if k <= 10:
            magnitudes = [a for a in range(1, 2*b) if a % 3 and classified(a, b)]
            assert magnitudes == ([abs(current)] if k % 2 else [])
        if k % 2:
            for p in primes:
                det = current*current - 4*b*b
                assert legendre(det, p) == (1 if p % 24 == 17 else -1)
                for sign in (-1, 1):
                    assert legendre((sign*current + 2*b)*b, p) == -1
        previous, current = current, -2*current - 9*previous
    print("universal seed magnitudes through denominator 3^10 and signs through k=65 passed")


def timings():
    for m, log_length in [(19, 6), (79, 5), (257, 4)]:
        plus, minus = bands(log_length)
        rows = plus + minus
        entries = list(labels(m, rows))
        expected = prod(n for n, _, _ in entries if fmpz(n).is_prime())
        def setup(part):
            return m, part, best(part)[1], prod(n for n, _, _ in labels(m, part))
        both, p, r = setup(rows), setup(plus), setup(minus)
        methods = [lambda: pooled(*both), lambda: pooled(*p)*pooled(*r),
                   lambda: prod(n for n, d, sign in entries if independent(m, n, d, sign))]
        times = [[], [], []]
        for repeat in range(9):
            for i in range(3):
                index = (i+repeat) % 3
                start = process_time_ns()
                result = methods[index]()
                times[index].append((process_time_ns() - start)/1e6)
                assert result == expected
        print("m, labels, median CPU ms (pooled, separate, individual)",
              m, len(entries), *(round(median(t), 4) for t in times))


def full_parameters():
    m = 332192807
    plus, minus = bands(27)
    assert minus[0][0] == 2*((1 << 30) + 1)
    for d, q in [(2, 97), (5, 7)]:
        assert (d*pow(2, m, q)+1) % q == 0
        assert m*log10(2) + log10(d) < 100000000
    assert (m+3)*log10(2) > 100000000
    print("best (slots, width) pooled/plus/minus", best(plus+minus), best(plus), best(minus))
    np, nr = 22226881, 10874643
    maximum_p = 2 + 3*((1 << 28) - 1)
    maximum_r = minus[0][0] + 12*((1 << 27)-1)
    print("bounds on absolute first and second power sums",
          np*maximum_p + nr*maximum_r, np*maximum_p**2 + nr*maximum_r**2)
    # Synthetic labels in a sufficiently wide radix. Exercise cancellation
    # of the signed sum in addition to the full range of hit counts 0..16.
    radix = 100
    tests = 0
    for i in range(9):
        for j in range(9):
            indices = [maximum_p - 3*k for k in range(i)]
            indices += [-maximum_r + 12*k for k in range(j)]
            g = abs(prod((k << radix) + 1 for k in indices))
            assert readout(g, radix, 88) == (bool(indices), sum(k*k for k in indices))
            tests += 1
    for first in (minus[0][0], minus[0][0] + 60):
        indices = [first//5 + 3*k for k in range(-2, 3)] + [-first]
        assert sum(indices) == 0
        g = abs(prod((k << radix) + 1 for k in indices))
        assert readout(g, radix, 88) == (True, sum(k*k for k in indices))
        tests += 1
    print("synthetic bit and second moment checks", tests)
    size = (np+nr)*m/8
    print("PB per residue, years of writes at 320 GB/s", size/1e15, size*(m-2)/320e9/31557600)


if __name__ == "__main__":
    ctx.threads = 1
    seed_controls()
    small_controls()
    timings()
    full_parameters()
