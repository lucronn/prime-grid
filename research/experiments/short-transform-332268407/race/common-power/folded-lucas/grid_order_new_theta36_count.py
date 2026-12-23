"""Check the unweighted quartic filter and time three ways to screen a small batch."""
from fractions import Fraction
from math import gcd, isqrt, prod
from statistics import median
from time import process_time_ns

from flint import ctx, fmpz, nmod_poly

from grid_order_new_theta36 import candidate, partitions, repeated


def exponent_patterns():
    first = {}
    passes = []
    for total in range(2, 20):
        for powers in partitions(total):
            if all(e % 2 == 0 for e in powers):
                continue
            count = prod(e+1 for e in powers)//2
            for modulus in range(2, 31):
                if count % modulus == 1:
                    first.setdefault(modulus, (total, powers))
            if count % 30 == 1:
                passes.append((powers, count))
    assert passes == [((1, 6, 12), 91)]
    assert max(first[m][0] for m in range(2, 30)) == 15
    assert first[18] == (15, (1, 4, 10))
    print("First mod-30 pattern and count", passes[0])


def window_bound():
    wheel, offset, width = 1 << 25, 28_000_000, 26
    k, small, medium = 83_048_205, 10_000_000, 27_682_736
    assert 12*medium > 4*(k+1)
    # Bound the medium-prime tail and every rounding term by powers of two.
    assert 2*small < medium
    assert max(width-5*small, width+4+medium-offset) < -257

    def tail(e):
        return Fraction(1, wheel**e) + Fraction(1, 12*(e-1)*wheel**(e-1))

    bound = (1 << width)*(4*tail(10) + 8*tail(6)**2) + Fraction(1, 1 << 256)
    assert bound < Fraction(461, 10**64) < Fraction(1, 1 << 203)
    print("Upper probability, any composite pass", float(bound))

    # h = z^4 (1-z^-2)/24 > Z^4/32 for z >= 7.
    assert Fraction(1, 32) < Fraction(48, 49*24)
    h_lower = 4*k-5
    terms = (h_lower-1)//2
    assert terms == 166_096_407 and 1+2*terms == h_lower
    # Signed divisor pairs of 2*delta, summed over every other label.
    assert 4*(width+1+12)+4*k+1 < 4*83_048_245
    assert 83_048_245 < terms-1


def examples():
    older = 11**36 * 1113764709820390112400711691650367
    newer = 245785696377532918086812711078471555712444355694855425806459067
    assert 11**64 > newer+1 and newer % 11**32 == 0
    assert candidate(newer).bit_length() == 830
    cases = [
        (348727, (13,), (2,), 3),
        (1214462331857546707, (73, 97), (4, 4), 25),
        (868842131585327853925028287, (73, 97), (6, 6), 49),
        (older, (13, 73, 97, 193), (4, 4, 4, 4), 625),
        (newer, (13, 73), (12, 6), 91),
    ]
    for z, primes, powers, expected in cases:
        points = repeated(z, primes, powers, z == older)
        assert points == expected == prod(e+1 for e in powers)
        assert (points % 30 == 1) == (z == newer)
        # Independently sum the Lambert weights on the supplied prime powers.
        core = candidate(z)//prod(p**e for p, e in zip(primes, powers, strict=True))
        divisors = [1, core]
        for p, e in zip(primes, powers, strict=True):
            divisors = [d*p**i for d in divisors for i in range(e+1)]
        assert sum(pow(d, 4, 60) for d in divisors) % 60 == 2*points % 60
        assert sum(d*d for d in divisors if d % 5 in (1, 4)) % 30 == points % 30


def square_count(n):
    total = 0
    for j in range(1, isqrt(n//48)+1):
        value = n-48*j*j
        total += isqrt(value)**2 == value
    return total


def gaussian_count(n):
    total = 0
    for x in range(1, isqrt(n)+1, 2):
        value = n-x*x
        total += isqrt(value)**2 == value
    return total


def series(height):
    """Positive x coprime to 6 and positive y divisible by 4."""
    pentagons = nmod_poly([], 30)
    squares = nmod_poly([], 30)
    for x in range(1, isqrt(24*height+1)+1, 2):
        if x % 3:
            pentagons[(x*x-1)//24] = 1
    for j in range(1, isqrt(height//2)+1):
        squares[2*j*j] = 1
    return pentagons, squares


def coefficient_values(numbers):
    indices = [(n-1)//24 for n in numbers]
    height = max(indices)
    left, right = series(height)
    result = left.mul_low(right, height+1)
    return [int(result[i]) for i in indices]


def batch(numbers):
    return [value == 1 for value in coefficient_values(numbers)]


def aggregate(numbers, counts):
    indices = [(n-1)//24 for n in numbers]
    height = max(indices)
    left, right = series(height)
    weights = list(range(1, len(numbers)+1))
    mask = nmod_poly([], 30)
    for i, weight in zip(indices, weights, strict=True):
        mask[height-i] = weight
    expected = sum(w*c for w, c in zip(weights, counts, strict=True)) % 30
    for first, second in ((left, right), (right, left)):
        result = mask.mul_low(first, height+1).mul_low(second, height+1)
        assert int(result[height]) == expected
    print("Masked positions, weighted sum mod 30", len(numbers), expected)


def benchmark(operation, numbers, expected, repetitions):
    samples = []
    for _ in range(5):
        start = process_time_ns()
        for _ in range(repetitions):
            result = operation(numbers)
        samples.append((process_time_ns()-start)/repetitions)
        assert result == expected
    return median(samples)/1000


def reduced():
    numbers = [candidate(z) for z in range(7, 510) if gcd(z, 6) == 1]
    counts = [square_count(n) for n in numbers]
    assert counts == [gaussian_count(n) for n in numbers]

    def direct(values):
        return [bool(fmpz(n).is_prime()) for n in values]

    def sparse(values):
        return [square_count(n) % 30 == 1 for n in values]

    primes = direct(numbers)
    assert (len(numbers), sum(primes)) == (168, 32)
    assert [c % 30 == 1 for c in counts] == primes
    print("Small quartics, primes, largest count", len(numbers), sum(primes), max(counts))
    print("Max z, positions, height, batch / square loop / FLINT CPU microseconds")
    for last in (31, 47, 67):
        size = numbers.index(candidate(last))+1
        values = numbers[:size]
        assert coefficient_values(values) == [c % 30 for c in counts[:size]]
        times = [benchmark(method, values, primes[:size], repeats)
                 for method, repeats in ((batch, 1), (sparse, 20), (direct, 2000))]
        print(last, size, (values[-1]-1)//24, *(round(t, 3) for t in times))
        if last == 47:
            aggregate(values, counts[:size])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time_ns()
    exponent_patterns()
    window_bound()
    examples()
    reduced()
    print("Total CPU seconds", (process_time_ns()-started)/1e9)
