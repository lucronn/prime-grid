"""Divisor detection by an exact cubic recurrence for inverse residues."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz


def by_cubics(n, step):
    """All d between 2 and sqrt(n) dividing n, no factorization supplied."""
    modulus = n - 1
    stop = isqrt(n)
    assert pow(step, 4, modulus) == 0
    found = set()
    seeds = visited = 0
    for d in range(3, min(3 + step, stop + 1), 2):
        if gcd(d, modulus) > 1:
            continue
        seeds += 1
        value = pow(d, -1, modulus)
        ratio = -step * value % modulus
        linear = value * ratio % modulus
        quadratic = linear * ratio % modulus
        cubic = quadratic * ratio % modulus
        first = (linear + quadratic + cubic) % modulus
        second = (2 * quadratic + 6 * cubic) % modulus
        third = 6 * cubic % modulus
        while d <= stop:
            visited += 1
            if d * value == n:
                found.add(d)
            value = (value + first) % modulus
            first = (first + second) % modulus
            second = (second + third) % modulus
            d += step
    return found, seeds, visited


def compare():
    cases = [(u, 1) for u in range(6, 15)] + [(u, 7) for u in range(6, 12)]
    cases.extend([(7, 13), (9, 19)])
    raw = divisors = primes = seeds = visits = 0
    direct_time = recurrence_time = 0.0
    for u, s in cases:
        m = 2 * u + 1
        n = 1 + (29 * s * s << m)
        step = 29 * s << ((m + 3) // 4)
        start = process_time()
        expected = {d for d in range(3, isqrt(n) + 1, 2) if n % d == 0}
        direct_time += process_time() - start
        start = process_time()
        got, count, scanned = by_cubics(n, step)
        recurrence_time += process_time() - start
        assert got == expected
        assert (not got) == bool(fmpz(n).is_prime())
        primes += not got
        raw += (isqrt(n) - 1) // 2
        divisors += len(got)
        seeds += count
        visits += scanned
    print("inputs, primes, divisors, raw, seeds, visits",
          len(cases), primes, divisors, raw, seeds, visits)
    print("direct %, cubic CPU", direct_time, recurrence_time)


def valuation(x):
    return (x & -x).bit_length() - 1


def check_progression():
    points = triples = cubic_rows = 0
    for u, s in ((15, 1), (19, 7), (23, 3073)):
        m = 2 * u + 1
        modulus = 29 * s * s << m
        n = modulus + 1
        q = 696 * s
        common = gcd(q * q, modulus)
        length = 1 << (u - 8)
        stride = 1 << ((m + 3) // 4 - 3)
        step = stride * q
        denominators = [1 + q * j for j in range(length, 2 * length)]
        residues = [pow(d, -1, modulus) for d in denominators]
        assert 2 * (s << u) < denominators[0] < denominators[-1] < isqrt(n)
        points += length
        for i, d in enumerate(denominators):
            assert (residues[i] <= n // d) == (n % d == 0)
        for a, b in ((1, 1), (1, 2), (3, 4), (4, 5)):
            for i in range(0, length - a - b, 5):
                j, k = i + a, i + a + b
                diff = b * residues[i] - (a + b) * residues[j] + a * residues[k]
                product = denominators[i] * denominators[j] * denominators[k]
                assert (diff * product - q * q * a * b * (a + b)) % modulus == 0
                assert diff % common == 0 and diff % modulus != 0
                triples += 1
        for h in (1, 2, 5):
            for i in range(stride):
                left, right = residues[i], residues[i + h]
                coeffs = [(-step)**k * (right**(k + 1) - left**(k + 1)) % modulus
                          for k in range(4)]
                power = m - 3 * valuation(step) - 6 - valuation(h)
                assert modulus // gcd(6 * coeffs[3], modulus) == 1 << max(power, 0)
                for z, j in enumerate(range(i, length - h, stride)):
                    value = sum(c * z**k for k, c in enumerate(coeffs))
                    assert (value - residues[j + h] + residues[j]) % modulus == 0
                cubic_rows += 1
        print("u, s, points, total variation / N",
              u, s, length, sum(abs(x - y) for x, y in zip(residues, residues[1:])) / modulus)
    print("points, triples, cubic rows", points, triples, cubic_rows)


def scale():
    m = 332_192_807
    u = (m - 1) // 2
    log_length = u - 8
    c = (m + 3) // 4 - 3
    t = log_length - c
    min_power = m - 3 * (c + 3) - 6 - 16 - 35
    assert t == 83_048_196 and min_power == 83_048_144
    assert min_power - 4 - t.bit_length() > 4 * 20_762_000
    assert log_length - 14 > 2**26
    print("log length, stride, T, min Q, monotone and affine lower exponents",
          log_length, c, t, min_power, log_length - 53, log_length - 16)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    scale()
    compare()
    check_progression()
    print("CPU", process_time() - start)
