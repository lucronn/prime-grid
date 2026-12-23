"""Check fractional jumps in the fixed integer base-five test."""

from math import gcd, isqrt
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly


def target(t):
    n = 1 + 3 * t * t
    assert t % 5 in (2, 3) and t % 6 == 0
    sign = 1 if t % 5 == 3 else -1
    w = (1 + sign * 3 * t) * pow(2, -1, n) % n
    assert (w * w - w + 1) % n == 0
    return n, w, (1 - sign * t, 2 * sign * t)


def coefficients(limit):
    """Enumerate the Eisenstein disk |x+y*zeta|^2 <= limit."""
    radius = isqrt(4 * limit // 3)
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            energy = x * x + x * y + y * y
            if energy <= limit:
                yield x, y, energy


def half_step(t):
    """Look for a root of Y^2=w by a balanced relative norm equation."""
    n, w, (real, imag) = target(t)
    limit = isqrt(3 * n // 2)
    squares = {}
    for x, y, energy in coefficients(limit):
        a, b = x * x - y * y, 2 * x * y + y * y
        squares[(a, b)] = (x, y, energy)

    best = None
    for (a, b), (x, y, left) in squares.items():
        for sign in (1, -1):
            # B^2 = (A^2 - sign*pi)/zeta, where 1/zeta = 1-zeta.
            u, v = a - sign * real, b - sign * imag
            other = squares.get((u + v, -u))
            if other is None:
                continue
            r, s, right = other
            total = left + right
            if total > limit or gcd(r + w * s, n) != 1:
                continue
            root = -(x + w * y) * pow(r + w * s, -1, n) % n
            assert root * root % n == w
            assert n <= total**2 <= 3 * n // 2
            hit = total, (x, y), (r, s), root
            if best is None or hit < best:
                best = hit
    return best


def primitive_squares(n):
    """Independent check using x^2+y^2 over ordinary integers."""
    for x in range(1, isqrt(n // 2) + 1):
        y = isqrt(n - x * x)
        if x * x + y * y == n and gcd(x, y) == 1:
            return True
    return False


def panel(values):
    start = process_time()
    hits = [half_step(t) for t in values]
    elapsed = process_time() - start
    prime_count = 0
    for t, hit in zip(values, hits, strict=True):
        n, w, _ = target(t)
        prime = bool(fmpz(n).is_prime())
        assert bool(hit) == primitive_squares(n)
        assert hit or not prime
        prime_count += prime
        if hit and prime:
            assert pow(5, (n - 1) // 12, n) in (hit[-1], n - hit[-1])
        if t == 288:
            assert hit[0] == 506 and not prime
            assert pow(87822, 2, n) == w
            assert pow(5, (n - 1) // 12, n) == 107433
            print("Composite control", n, w, hit)
    start = process_time()
    direct = []
    for t in values:
        n, w, _ = target(t)
        direct.append(pow(5, (n - 1) // 6, n) == w)
    direct_time = process_time() - start
    assert direct == [bool(fmpz(1 + 3 * t * t).is_prime()) for t in values]
    print(
        "Labels, primes, rejected, composite passes, CPU ms (lift / direct)",
        len(values),
        prime_count,
        hits.count(None),
        len(hits) - hits.count(None) - prime_count,
        round(1000 * elapsed, 3),
        round(1000 * direct_time, 3),
    )


def quarter_step():
    """Minimize the energy over all degree < 4 polynomials at a small prime."""
    t = 2**9 * 3**2
    n, w, _ = target(t)
    assert n == 63_700_993 and fmpz(n).is_prime()
    z = pow(5, (n - 1) // 24, n)
    assert pow(z, 4, n) == w

    limit = 128
    disk = [(x, y, e, (x + w * y) % n) for x, y, e in coefficients(limit)]
    histogram = [0] * (limit + 1)
    pairs = {}
    for x, y, left, a in disk:
        for r, s, right, b in disk:
            energy = left + right
            if energy > limit:
                continue
            key = (a + z * b) % n
            histogram[energy] += 1
            pairs[key] = (energy, (x, y), (r, s))
    assert len(pairs) == sum(histogram)
    assert pairs[0] == (0, (0, 0), (0, 0))

    # Each nonzero vanishing input has two nonzero pair residues.
    best = (limit + 1,)
    for key, upper in pairs.items():
        if key == 0:
            continue
        lower = pairs.get(-key * z * z % n)
        if lower:
            best = min(best, (upper[0] + lower[0], *lower[1:], *upper[1:]))
    minimum = best[0]
    assert minimum <= limit
    count = sum(histogram[i] * sum(histogram[: minimum - i]) for i in range(minimum))
    # Independently evaluate and take the norm by a cyclotomic resultant.
    real, imag = zip(*best[1:], strict=True)
    polynomial = fmpz_poly(list(real + imag))
    assert polynomial(z) % n == 0
    assert polynomial.resultant(fmpz_poly.cyclotomic(24)) == n
    assert minimum**4 >= n
    print("Quarter step", z, len(pairs), count - 1, best)


def budget():
    log2 = arb(2).log()
    log5 = arb(5).log() / log2
    log_d = 166096406 + 104795165 * arb(3).log() / log2
    assert log_d > 332192812
    assert log_d - arb(6).log() / log2 > 332192810.1
    for k, bits in ((1, 32), (110592, 32), (2**20, 32), (2**23, 8)):
        radius = (332192812 / arb(k) - arb(k).log() / log2 - 2 * bits) / (2 * log5)
        bound = int(radius.floor().unique_fmpz())
        assert 0 <= bound < radius < bound + 1
        print("k, coefficient bits, width", k, bits, bound)


if __name__ == "__main__":
    ctx.threads = 1
    budget()
    smooth = [
        2 ** (a // 2) * 3 ** ((b - 1) // 2)
        for a in range(6, 30, 4)
        for b in range(5, 19, 4)
        if (3**b << a) < 330_000_000
    ]
    panel(smooth)
    panel([t for t in range(12, 2501, 12) if t % 5 in (2, 3)])
    quarter_step()
