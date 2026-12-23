"""Direct controls for the masked triangular congruence over the binary field."""

from fractions import Fraction
from math import isqrt, prod


def f(a):
    return 2 * a * a + a


def index(a):
    return 2 * a if a >= 0 else -2 * a - 1


def low_bit(number):
    return number & -number


def exact_panel(shift, n):
    assert shift % 3 == 1 and shift % 16 == 0
    limit = (1 + (3 * n - 2) * shift) // 8
    bound = isqrt(limit) + 1
    signed = unsigned_only = gaussian = 0
    for a in range(-bound, bound + 1):
        for b in range(-abs(a), abs(a) + 1):
            if index(b) >= index(a):
                continue
            h = 2 * f(a) - f(b)
            slot, rest = divmod(8 * h - shift, 3 * shift)
            if rest == 0 and 0 <= slot < n:
                signed ^= 1 << slot
                if min(a, b) >= 0:
                    unsigned_only ^= 1 << slot
    for slot in range(n):
        target = 1 + (1 + 3 * slot) * shift
        for b in range(1, isqrt(target // 16) + 1):
            square = target - 16 * b * b
            if isqrt(square) ** 2 == square:
                gaussian ^= 1 << slot
    assert gaussian == signed
    return (unsigned_only ^ signed).bit_count()


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length()
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def line_tables(r, odd):
    d = 3
    n, D, M = 1 << d, 1 << r, 4 << r
    shift = odd << (2 * r + 5 - d)
    modulus = 8 * D * D
    targets = [shift * (1 + 3 * i) // 8 for i in range(n)]
    assert low_bit(3 * shift // (16 * D)) == M // (2 * n)
    k = max(j for j in range(r + 1) if j * (1 << j) <= D)
    K = 1 << k
    low = {f(b) % (2 * D): b for b in range(2 * D)}
    assert len(low) == 2 * D
    rows, slopes = [], []
    wrong = checked = 0
    for a in range(D):
        b = low[2 * f(a) % (2 * D)]
        inverse = pow(1 + 4 * b, -1, M)
        slope = ((1 + 4 * a + 2 * D) * inverse) % M
        for j, other in enumerate(slopes):
            assert low_bit(slope - other) == 4 * low_bit(a - j)
        slopes.append(slope)
        # Independent direct lookup gives every v for one fixed low class.
        high = {f(b + 2 * D * v) % modulus: v for v in range(M)}
        assert len(high) == M
        basis = [0] * n
        for u in range(K):
            left = 2 * f(a + D * u)
            for i, target in enumerate(targets):
                direct = high[(left - target) % modulus]
                c = (2 * f(a) - f(b) - target) // (2 * D)
                assert direct == (c * inverse + slope * u) % M
                wrong += direct != ((c + (1 + 4 * a) * u) * inverse) % M
                basis[i] |= 1 << (u * M + direct)
                checked += 1
                assert (target - targets[i ^ (n // 2)]) % (modulus // 4) == 0
        rows.append([0])
        for word in basis:
            rows[-1].extend([prior ^ word for prior in rows[-1]])
    ranks = [binary_rank(columns) for columns in list(zip(*rows))[1:]]
    assert min(ranks) >= K and wrong
    for i in range(K):
        assert sum(low_bit(slopes[i] - slopes[j]) for j in range(K)
                   if j != i) == 2 * k * K
    print("r, odd, entries, missing secant, masks, rank floor/min/max",
          r, odd, checked, wrong, len(ranks), K, min(ranks), max(ranks))


def conic(prime):
    points = [(x, y) for x in range(prime) for y in range(prime)
              if (2 * f(x) - f(y)) % prime == 0]
    assert len(points) in (prime - 1, prime + 1)
    for da in range(prime):
        for db in range(prime):
            if da or db:
                hits = sum((2 * f(x + da) - f(y + db)) % prime == 0
                           for x, y in points)
                assert hits <= 2
    return points


def join(values, moduli):
    x, width = 0, 1
    for value, modulus in zip(values, moduli):
        x += width * ((value - x) * pow(width, -1, modulus) % modulus)
        width *= modulus
    return x


def wheel_checks(r, local):
    D, M = 1 << r, 4 << r
    odd_moduli = [3, *local]
    C = prod(odd_moduli)
    shift = (C // 3) << (2 * r + 2)
    assert shift % 3 == 1
    mod = 8 * D * D
    low = {f(b) % (2 * D): b for b in range(2 * D)}
    b = [low[2 * f(a) % (2 * D)] for a in range(D)]
    wrong = checks = worst = 0
    for pivot in range(D):
        prior = set(range(D))
        chosen = [(2, 0)]
        for p, points in local.items():
            def kept(point):
                x, y = point
                return {a for a in prior
                        if (2 * f(x + a - pivot) - f(y + b[a] - b[pivot])) % p == 0}

            def cost(point):
                return sum(4 * low_bit(a - pivot) for a in kept(point))

            selected = min(points, key=cost)
            chosen.append(selected)
            prior = kept(selected)
        retained = {a for a in prior if (2 * f(2 + a - pivot) -
                                        f(b[a] - b[pivot]) - shift // 8) % 3 == 0}
        assert pivot in retained
        weight = sum(4 * low_bit(a - pivot) for a in retained)
        worst = max(worst, weight)
        assert weight < 2 * D
        us = [(x - pivot) * pow(D, -1, p) % p
              for (x, _), p in zip(chosen, odd_moduli)]
        vs = [(y - b[pivot]) * pow(2 * D, -1, p) % p
              for (_, y), p in zip(chosen, odd_moduli)]
        # Choose v by the binary constraint, then test both congruences at once.
        for a in range(D):
            for i in range(8):
                target = (1 + 3 * i) * shift // 8
                u = (i + a) % M
                v = next(v for v in range(M) if
                         (2 * f(a + D * u) - f(b[a] + 2 * D * v) - target) % mod == 0)
                x = a + D * join([u, *us], [M, *odd_moduli])
                y = b[a] + 2 * D * join([v, *vs], [M, *odd_moduli])
                h = 2 * f(x) - f(y)
                assert ((h - target) % (mod * C) == 0) == (a in retained)
                wrong += ((h - (1 + i) * shift // 8) % C == 0) != (a in retained)
                checks += 1
    assert wrong
    print("wheel r, pivots, CRT checks, wrong multiplier, max weight", r, D,
          checks, wrong, worst)


if __name__ == "__main__":
    for shift in (160, 640, 1792):
        misses = exact_panel(shift, 64)
        assert misses
        print("shift, signed indices omitted errors on 64 slots", shift, misses)
    for r in (3, 4, 5, 6):
        for odd in (1, 7):
            line_tables(r, odd)
    local = {p: conic(p) for p in (5, 7, 11)}
    for r in (3, 4, 5):
        wheel_checks(r, local)
    r = 56_000_009
    assert 2 * r + 5 - 23 == 112_000_000
    assert r - 26 <= 2**26 and r - 25 > 2**25
    primes = (65_537, 131_071)
    assert all(p <= 2**25 and all(p % j for j in range(2, isqrt(p) + 1))
               for p in primes)
    relative = 8 * r * prod(Fraction(2, p - 1) + Fraction(1, p) for p in primes)
    assert relative < Fraction(47, 100)
    print("physical log2 binary and wheel floors, relative pivot cost ceiling",
          r - 26, r, float(relative))
