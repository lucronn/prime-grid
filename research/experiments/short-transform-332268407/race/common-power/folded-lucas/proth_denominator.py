"""Independent checks for Bernoulli fixed divisors, simultaneous gcds and binary rank."""

from math import factorial, gcd, lcm, prod

from flint import fmpz, fmpz_poly

from proth_divisor_count import M, PRIMES
from proth_divisor_odds import products
from proth_wilson_signal import bernoulli


def fixed_divisors():
    row = [1]
    checks = 0
    for degree in range(1, 130):
        row = [0] + [row[k - 1] + k * row[k] for k in range(1, degree)] + [row[-1]]
        n = degree - 1
        if n < 2 or n % 2:
            continue
        denominator = int(bernoulli(n).denominator)
        values = gcd(*(x**degree - x for x in range(1, n // 2 + 2)))
        differences = gcd(*(factorial(j) * row[j] for j in range(2, degree + 1)))
        assert denominator == values == differences
        checks += 1
    print("fixed divisors", checks)


def pooled(m, factors):
    """One polynomial evaluated at B, one modular powering chain, one gcd."""
    polynomial = fmpz_poly([1, 1])
    for p in factors:
        polynomial *= polynomial(fmpz_poly([0, p]))
    modulus = polynomial(1 << m)
    y = pow(fmpz(3), prod(factors), modulus)
    for _ in range(m - 1):
        y = y * y % modulus
    return int((y + 1).gcd(modulus))


def pooled_checks():
    exact = total = 0
    for m in (6, 8, 10, 12, 16, 24, 32, 48):
        for k in range(7):
            factors = PRIMES[:k]
            w = prod(factors)
            if w >= 1 << m:
                continue
            inputs = [1 + (h << m) for h in products(factors)]
            target = prod(n for n in inputs if fmpz(n).is_prime())
            assert pooled(m, factors) == target
            total += 1
            index = w << m
            if index <= 5000:
                high = bernoulli(index)
                low = bernoulli(index // 2)
                assert high.denominator == target * low.denominator
                parity = ((int((4 * high).floor()) - int((4 * low).floor()) + 2) // 4) % 2
                assert target % 3 == (-1)**parity % 3
                exact += 1
    print("pooled checks, including exact Bernoulli ratios", total, exact)


def overlap_checks():
    tests = 0
    for k in range(1, 7):
        divisors = products(PRIMES[:k])
        ratios = [(a, b) for a in divisors for b in divisors if a > b and gcd(a, b) == 1]
        assert len(ratios) == (3**k - 1) // 2
        penalty = prod(a - b for a, b in ratios)
        for m in (6, 8, 16, 24, 40):
            for start in (0, 1, 2):
                inputs = [1 + (h << m) for h in divisors[start:]]
                loss = prod(inputs) // lcm(*inputs)
                assert penalty % loss == 0
                tests += 1
    print("product to lcm divisibility checks", tests)


def rank(rows):
    pivots = {}
    for value in rows:
        while value:
            bit = value.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = value
                break
            value ^= pivots[bit]
    return len(pivots)


def finite_rank():
    """Each binary column mask identifies one divisor of the first nine factors."""
    values = products(PRIMES[:9])
    assert max(values) < 2**48
    hits = []
    counts = []
    for m in range(48, 304, 2):
        row = []
        for h in values:
            n = fmpz(1 + (h << m))
            row.append(int(pow(fmpz(3), h << (m - 1), n) == n - 1))
        hits.append(sum(x << i for i, x in enumerate(row)))
        for bit in range(9):
            for i in range(len(row)):
                if i & (1 << bit):
                    row[i] ^= row[i ^ (1 << bit)]
        counts.append(sum(x << i for i, x in enumerate(row)))
    assert rank(hits) == rank(counts) == len(hits) == 128
    print("rows, columns, prime entries, count rank", len(hits), len(values),
          sum(row.bit_count() for row in hits), rank(counts))


def budget():
    assert len(PRIMES) == 27 and prod(PRIMES) < 2**178 and max(PRIMES) < 2**9
    # (2/3)*178 + sqrt((2/3)*9*178) < 4*38.
    assert (12 * 38 - 2 * 178)**2 > 6 * 9 * 178
    penalty_bits = 38 * 3**27
    print("overlap bit bound", penalty_bits)
    for size in (2**27, 42_475_524):
        minimum = (M * size - penalty_bits) // 8 + 1
        streamed = 2 * minimum * (M - 1)
        print("inputs, minimum bytes, bytes/s floor", size, minimum, streamed // 27_022_998)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    fixed_divisors()
    pooled_checks()
    overlap_checks()
    finite_rank()
    budget()
