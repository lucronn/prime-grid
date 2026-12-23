"""Constants and exhaustive small composite controls for shifted rational panels."""

from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz


M = 332_192_807
L = 83_048_193
R = 41_524_096


def check_constants():
    upper_s = 3_073 + 6 * (2**26 - 1)
    upper_k = 29 * upper_s**2
    assert upper_s < 29**6 and upper_k < 2**63
    assert all(gcd(M, a) == 1 for a in range(1, 12, 2))
    assert 6 * upper_k < 2**67
    assert L == 2 * R + 1
    boxes = []
    for i, j in product(range(3), repeat=2):
        u = i * L + (4 - i - j) * R
        v = j * L + (4 - i - j) * R
        assert u + v <= M - 35 and max(u, v) <= 3 * L < M - 1
        # The last r in the first branch, then the first r in the second.
        for h in range(upper_k.bit_length()):
            last = M + h - u - 1
            assert 0 <= last < M - 1
            assert u + last <= M + h - 1 and v < M - 1
            assert v + M - (last + 1) + (h + 1) <= M - 34
        boxes.append((u, v))
    minor = M * 3 * L + 64 * (2 * M + 3 * L)
    assert minor < 2**57
    odd_bound = sum(Fraction(8 * M, 2**(M - u - v)) for u, v in boxes)
    assert odd_bound == Fraction(8 * M * 49, 2**39) < Fraction(237, 1000)
    assert 4 * M < 2**31 and len(boxes) < 2**4
    even_exponent = 31 + 4 + 2 * 67 + 57 + max((u + v) // 2 for u, v in boxes) - M
    assert even_exponent < -100
    print("Upper s and k, largest minor bound", upper_s, upper_k, minor)
    print("Mixed widths", boxes)
    print("Odd failure bound, even failure exponent", odd_bound, float(odd_bound), even_exponent)


def factors(value):
    return {int(p): power for p, power in fmpz(value).factor()}


def control(index, divisor):
    m = 67
    k = 29 * (3073 + 6 * index)**2
    order = 1 << m
    n = 1 + k * order
    assert 1 < divisor < n and n % divisor == 0 and n % 24 == 17
    rng = Random(735_451_963 + index)
    primes = sorted(set(factors(k)) | set(factors(prod(range(1, 32)))))
    assert all(gcd(p, n) == 1 for p in primes)

    def parity(value):
        return int(fmpz(value).jacobi(n) == -1)

    logs = {p: 2 * rng.randrange(order // 2) + parity(p) for p in primes}
    logs[3] = 1

    def log(value):
        return sum(logs[p] * a for p, a in factors(value).items()) % order

    # The coefficient of log 29 is odd, so it can be solved modulo 2^m.
    c = factors(k)[29]
    assert gcd(c, m) == 1
    logs[29] = 0
    logs[29] = (-order // 2 - m * logs[2] - log(k)) * pow(c, -1, order) % order
    assert (order // 2 + m * logs[2] + log(k)) % order == 0
    assert all(logs[p] % 2 == parity(p) for p in primes)
    words = {Fraction(a) for a in range(1, 32)}
    words.update(Fraction(a, b) for a, b in product(range(1, 4), repeat=2))
    values = []
    for word in sorted(words):
        a, b = word.as_integer_ratio()
        residue = a * pow(b, -1, n) % n
        value = (log(a) - log(b)) % order
        assert value % 2 == parity(residue)
        values.append((residue, value))

    # Iterate every possible sum of two shifts once per signed base product.
    by_residue = {}
    by_log = {}
    comparisons = 0
    for (a, x), (b, y) in product(values, repeat=2):
        residue = a * b % n
        value = (x + y) % order
        for _ in range(2 * m - 1):
            for r, t in ((residue, value), (n - residue, value ^ (order // 2))):
                assert by_residue.setdefault(r, t) == t
                assert by_log.setdefault(t, r) == r
                comparisons += 1
            residue = 2 * residue % n
            value = (value + logs[2]) % order
    assert len(by_residue) == len(by_log)
    print("Index, divisor, c29, positive words before shifting, entries, distinct products",
          index, divisor, c, len(words), comparisons, len(by_residue))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_constants()
    control(0, 37)
    control(5, 313)
    print("CPU", process_time() - start)
