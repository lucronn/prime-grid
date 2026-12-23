"""Generate primes by intersecting rational Lucas traces. Bound arbitrary lists."""

from functools import cache
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from construction_variable import prime_table, small_product

BITS = 332_200_000
LOW = 332_192_806
CUT = 67_000_000
POWER = 1_360_000_000
ANGLE_LIMIT = 1245
HEIGHT_LIMIT = 967


@cache
def coefficients(index):
    f = fmpz_poly.cos_minpoly(index)
    # Independent check by substituting X + X^(-1) in the trace polynomial.
    x = fmpz_poly([0, 1])
    assert sum(a * (x*x + 1)**j * x**(f.degree() - j)
               for j, a in enumerate(f)) == fmpz_poly.cyclotomic(index)
    return tuple(int(a) for a in f)


def term(n, s, t):
    row = coefficients(n)
    return abs(sum(a * s**i * t**(len(row) - 1 - i) for i, a in enumerate(row)))


def check_order(n, s, t, prime):
    """Independently multiply by X in the quadratic ring X^2=(s/t)X-1."""
    trace = s * pow(t, -1, prime) % prime
    a, b = 1, 0
    for i in range(1, n + 1):
        a, b = -b % prime, (a + b*trace) % prime
        if (a, b) == (1, 0):
            assert i == n
            return
    raise AssertionError("No return in the advertised order")


def floor_factor(m, n):
    """Smallest possible integer >1 in the allowed sign classes, even numbers included."""
    assert gcd(m, n) == 1
    modulus = m*n
    least = modulus + 1
    for a, b in product((-1, 1), repeat=2):
        r = (a + m*((b-a)*pow(m, -1, n) % n)) % modulus
        if r > 1:
            least = min(least, r)
    return least


def controls():
    first = term(9, 230, 47)
    second = term(13, -194, 99)
    assert second == term(26, 194, 99)
    candidate = gcd(first, second)
    assert candidate == 2287 and gcd(candidate, 2*9*13) == 1
    assert 13**3 < candidate < floor_factor(9, 13)**2
    assert (candidate % 9, candidate % 13) == (1, 12)
    print("Mixed example", first, second, candidate, floor_factor(9, 13))
    check_order(9, 230, 47, candidate)
    check_order(13, -194, 99, candidate)

    # Search with no candidate supplied. The rational traces range over both signs.
    pairs = [(s, t) for t in range(1, 13) for s in range(-32, 33)
             if gcd(s, t) == 1 and abs(s) not in (0, t, 2*t)]
    certified = set()
    mixed = set()
    comparisons = orders = 0
    for m, n in [(7, 11), (9, 13), (11, 17), (13, 19), (17, 23)]:
        limit = floor_factor(m, n)**2
        left = [(term(m, s, t), s, t) for s, t in pairs]
        right = [(term(n, s, t), s, t) for s, t in pairs]
        for a, s, t in left:
            for b, u, v in right:
                comparisons += 1
                value = gcd(a, b)
                if not 1 < value < limit or gcd(value, 2*m*n) != 1:
                    continue
                # The sign bound proves primality here before any reference test.
                assert fmpz(value).is_prime()
                assert all(value % j for j in range(2, isqrt(value) + 1))
                check_order(m, s, t, value)
                check_order(n, u, v, value)
                orders += 2
                certified.add(value)
                if (value % m == 1) != (value % n == 1):
                    mixed.add(value)
    print("GCDs, order checks, distinct primes, mixed, largest",
          comparisons, orders, len(certified), len(mixed), max(certified))


def analytic_caps():
    log2 = arb(2).log()
    assert LOW*log2 < 99_999_999*arb(10).log() < (LOW+1)*log2
    assert arb("81.97") * (2*arb(6).log())**3 < 3800
    for start, divisor, target in [(CUT, 1, 60_919_990),
                                   (680_000_000, 1, 2*BITS),
                                   (POWER, 2, 2*BITS),
                                   (1_010_000_000, 1, 1_000_000_000),
                                   (2_100_000_000, 2, 1_000_000_000)]:
        arg = arb(6*start).log()
        main = start//divisor - 1
        assert main - 4*(3800*arg**2 + 2) > target
        assert 8*3800*arg*divisor < start
    assert 11*60_919_990 > 2*BITS
    assert [h for h in range(1, 201) if fmpz(h).euler_phi() <= 10][-1] == 30
    assert 680_000_000*30 < 1 << 35 and 35*log2 < 25
    assert (CUT-1-3800*25**2)*arb(ANGLE_LIMIT).log() > 2*(BITS+30)*log2
    assert (CUT-17)*arb(HEIGHT_LIMIT).log() > 2*(BITS+120)*log2


def angles():
    """Verify ||j theta|| by a single rational approximation per trace."""
    scale = 1 << 112
    factor = scale/(2*arb.pi())
    checked = largest = 0
    for t in range(2, ANGLE_LIMIT):
        for s in range(1, 2*t):
            if gcd(s, t) != 1:
                continue
            angle = (arb(s)/(2*t)).acos() * factor
            a = int(angle.mid().floor().unique_fmpz())
            assert abs(angle - a) < 2
            x, y = scale, a
            old, b = 0, 1
            while b <= 1 << 38:
                k, r = divmod(x, y)
                x, y = y, r
                old, b = b, k*b + old
            # Euclidean division keeps y = |b*a - numerator*scale|.
            assert b < 1 << 70 and y + 2*b < 1 << 76
            numerator = (b*a + scale//2)//scale
            assert gcd(numerator, b) == 1 and abs(b*a - numerator*scale) == y
            largest = max(largest, b)
            checked += 1
    print("Certified angles, largest denominator", checked, largest)


def count_bands():
    total = count = 0
    for height in range(2, HEIGHT_LIMIT):
        step = arb(height).log() / (2*arb(2).log())
        low = max(CUT+1, int(((LOW-18)/step).lower().floor().unique_fmpz()))
        high = int(((BITS+120)/step).upper().ceil().unique_fmpz()) + 2
        assert high < 1 << 30
        total += max(0, high-low+1)
        count += sum(fmpz(i).is_prime() for i in range(low | 1, high+1, 2))
    print("Band positions including overlaps, large prime bound", total, count)
    return count


def bound():
    real = sum(gcd(s, t) == 1 for t in range(1, HEIGHT_LIMIT)
               for s in range(2*t+1, HEIGHT_LIMIT + t*t//HEIGHT_LIMIT + 1))
    complex_count = count_bands()
    limit = isqrt(POWER)
    powers = prime_table(limit)[0][limit]
    small = small_product(CUT)
    assert 680_000_000 < 1 << 30 and POWER < 1 << 31
    total = small + 30*(real + complex_count) + 31*powers
    ceiling = int(total.ceil().unique_fmpz())
    assert 3*ceiling < LOW
    print("Real pairs, additional powers, small bits, combined ceiling",
          real, powers, float(small), ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verification with assertions enabled")
    ctx.prec = 144
    start = process_time()
    controls()
    analytic_caps()
    angles()
    bound()
    print("CPU seconds", round(process_time()-start, 4))
