"""Check Mersenne factors using two geometric progressions in the quotient by ±2."""

from collections import Counter
from math import gcd, lcm
from statistics import median
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

from principal_factor_trace import records


def bounds(p):
    # 3^100000 < 2^158497 and 5^100000 < 2^232193.
    return (p - 2) * 50000 // 158497, (p - 2) * 50000 // 232193


def clean_exponent(p, smooth):
    """Drop prime powers that could merge classes if the Mersenne number were prime."""
    assert gcd(p, smooth) == 1
    while True:
        common = gcd(smooth, pow(2, p - 1, smooth) - 1)
        if common == 1:
            return smooth
        smooth //= common


def progression(a, n, modulus):
    result = [1]
    for _ in range(n):
        result.append(result[-1] * a % modulus)
    return result


def product_poly(ring, powers, n, modulus):
    """Build product (1 - A^i X) for 0 <= i < n by interval doubling."""
    if n == 1:
        return ring([1, -1])
    half = n // 2
    low = product_poly(ring, powers, half, modulus)
    scales = progression(powers[half], half, modulus)
    high = ring([int(c) * multiplier % modulus
                 for c, multiplier in zip(low.coeffs(), scales, strict=True)])
    result = low * high
    if n & 1:
        result *= ring([1, -powers[n - 1]])
    return result


def triangular_powers(b, count, modulus):
    terms = [1]
    ratio = 1
    for _ in range(count):
        terms.append(terms[-1] * ratio % modulus)
        ratio = ratio * b % modulus
    return terms


def evaluate_grid(ring, poly, b, k, modulus):
    """Evaluate poly(B^j), -k <= j <= k, by a single convolution."""
    n = poly.degree()
    inverse = pow(b, -1, modulus)
    shift = progression(pow(inverse, k, modulus), n, modulus)
    inverse_chirp = triangular_powers(inverse, max(n, 2 * k), modulus)
    coefficients = [int(c) * shift[i] * inverse_chirp[i] % modulus
                    for i, c in enumerate(poly.coeffs())]
    weights = triangular_powers(b, n + 2 * k, modulus)
    result = ring(coefficients[::-1]) * ring(weights)
    return [int(result[n + j]) * inverse_chirp[j] % modulus for j in range(2 * k + 1)]


def screen(p, h, k, scale=1, verify=False):
    modulus = 2**p - 1
    e = 2 * p * scale
    a, b = pow(3, e, modulus), pow(5, e, modulus)
    powers = progression(a, h, modulus)
    ring = fmpz_mod_poly_ctx(modulus)
    polynomial = product_poly(ring, powers, h + 1, modulus)
    rows = evaluate_grid(ring, polynomial, b, k, modulus)
    assert rows[k] == 0
    rows[k] = -int(polynomial.derivative()(1)) % modulus
    acc = 1
    for j, row in enumerate(rows, -k):
        if verify:
            expected = 1
            y = pow(b, j, modulus)
            for i, x in enumerate(powers):
                if i or j:
                    expected = expected * (1 - x * y) % modulus
            assert expected == row
        acc = acc * row % modulus
    return gcd(acc, modulus)


def direct(p, h, k):
    modulus = 2**p - 1
    a, b = pow(3, 2*p, modulus), pow(5, 2*p, modulus)
    start = pow(b, -k, modulus)
    modulus = fmpz(modulus)
    powers = progression(fmpz(a), h, modulus)
    other = progression(fmpz(b), 2 * k, modulus)
    acc = fmpz(1)
    for j, y in enumerate(other, -k):
        scaled = y * start % modulus
        for i, x in enumerate(powers):
            if i or j:
                acc = acc * (1 - x * scaled) % modulus
    return int(acc.gcd(modulus))


def find_relation(p, q, h, k, scale, single=False):
    """Local control using a known divisor and a hash table, independent of polynomial code."""
    a = pow(3, 2*p*scale, q)
    b = pow(a, 2*h + 1, q) if single else pow(5, 2*p*scale, q)
    where = {}
    x = 1
    for i in range(h + 1):
        if i and x == 1:
            return i, 0
        where[x] = i
        x = x * a % q
    y = 1
    reciprocal = 1
    inverse = pow(b, -1, q)
    first = None
    for j in range(1, k + 1):
        y = y * b % q
        reciprocal = reciprocal * inverse % q
        if y == 1:
            return 0, j
        if first is None:
            if y in where:
                first = where[y], -j
            elif reciprocal in where:
                first = where[reciprocal], j
    return first


def small():
    totals = Counter()
    for p in range(5, 128):
        if not fmpz(p).is_prime():
            continue
        n = 2**p - 1
        factors = [int(q) for q, _ in fmpz(n).factor()]
        for smooth in (1, 12):
            scale = clean_exponent(p, smooth)
            assert gcd(scale, (n - 1) // (2*p)) == 1
            h, k = bounds(p)
            output = screen(p, h, k, scale, verify=True)
            totals["tests"] += 1
            if len(factors) == 1:
                assert output == 1 and fmpz(n).is_prime()
                totals["primes"] += 1
            elif output == n:
                totals["whole composite"] += 1
            elif output > 1:
                totals["proper gcd"] += 1
            else:
                totals["composite miss"] += 1
            for q in factors:
                relation = find_relation(p, q, h, k, scale)
                assert (output % q == 0) == (relation is not None)
                index = (q - 1) // (2*p)
                if index // gcd(index, scale) < (h + 1) * (k + 1):
                    assert output % q == 0
                    totals["forced factors"] += 1
                elif output % q == 0:
                    totals["extra factors"] += 1
    print("Small known factorizations", dict(totals))


def timings():
    for p in (521, 1279, 2203):
        h, k = bounds(p)
        # Bound direct work on a single laptop core.
        h, k = min(h, 192), min(k, 128)
        elapsed = []
        for method in (screen, direct):
            samples = []
            for _ in range(3):
                tic = process_time()
                assert method(p, h, k) == 1
                samples.append(1000 * (process_time() - tic))
            elapsed.append(median(samples))
        tic = process_time()
        n = 2**p - 1
        state = fmpz(4)
        for _ in range(p - 2):
            state = (state * state - 2) % n
        assert state == 0
        lucas = 1000 * (process_time() - tic)
        print("Timing p,h,k, differences, grid ms, direct ms, Lucas ms, grid gain",
              p, h, k, (h + 1) * (2*k + 1) - 1, *(round(x, 3) for x in elapsed),
              round(lucas, 3), round(elapsed[1]/elapsed[0], 2))


def archived():
    rows = [(p, q) for p, qs in records().items() for q in sorted(qs)]
    assert all(fmpz(q).is_prime() and fmpz(p).is_prime() for p, q in rows)
    for cutoff, width in ((1, 512), (256, 512), (1024, 512), (2048, 512), (2048, 2048)):
        smooth = lcm(*range(1, cutoff + 1))
        counts = Counter()
        examples = []
        limit = width + (2*width + 1) * width
        for p, q in rows:
            assert 158497 * limit <= 100000 * (p - 2)
            scale = clean_exponent(p, smooth)
            index = (q - 1) // (2 * p)
            reduced = index // gcd(index, scale)
            hit = find_relation(p, q, width, width, scale)
            single = find_relation(p, q, width, width, scale, single=True)
            if single:
                i, j = single
                d = abs(i + (2*width + 1)*j)
                assert 1 <= d <= limit and pow(3, 2*p*scale*d, q) == 1
                counts["single"] += 1
                counts["both"] += int(hit is not None)
            if reduced <= limit:
                assert single
                counts["single guaranteed"] += 1
            if reduced < (width + 1)**2:
                assert hit
                counts["guaranteed"] += 1
            if hit:
                i, j = hit
                exponent = 2 * p * scale
                assert pow(pow(3, i, q) * pow(5, j, q), exponent, q) == 1
                counts["hits"] += 1
                if i == 0 or j == 0:
                    counts["axis"] += 1
                else:
                    counts["mixed"] += 1
                    if len(examples) < 2:
                        examples.append((p, q, i, j, reduced))
                counts["over 80 bits"] += int(q >= 2**80)
        print("Divisor projections", cutoff, width, dict(counts), examples)
    for p in (332_192_831, 332_268_407, 337_223_773):
        assert fmpz(p).is_prime()
        h, k = bounds(p)
        assert (h * 158497 + k * 232193) <= (p - 2) * 100000
        limit = 2 * p * (h + 1) * (k + 1)
        assert limit > 2**82
        print("p,h,k, guarantee, one packed polynomial bytes",
              p, h, k, limit, ((h + 2) * p + 7) // 8)
    for cutoff in (1, 256, 1024, 2048):
        smooth = lcm(*range(1, cutoff + 1))
        above = []
        for p, q in rows:
            h, k = bounds(p)
            scale = clean_exponent(p, smooth)
            index = (q - 1) // (2*p)
            if index // gcd(index, scale) >= (h + 1) * (k + 1):
                above.append(q.bit_length())
        print("Full grid guaranteed on records", cutoff, len(rows)-len(above),
              "other factor bits", sorted(above))


if __name__ == "__main__":
    assert 3**100000 < 2**158497 and 5**100000 < 2**232193
    small()
    archived()
    timings()
