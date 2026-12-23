"""Small local and rank controls for the Gaussian class product, with target constants."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt
from time import process_time

from quadratic_gaussian import norm_pairs
from structure import primes_through


def local_checks():
    counts = Counter()
    for p in primes_through(43)[1:]:
        squares = {x*x % p for x in range(1, p)}
        sign = 1 if (-2) % p in squares else -1
        for a in range(1, p):
            for level in range(p):
                if (a*a-8*level*level) % p == 0:
                    continue
                values = [(b*(a-2*b)-level**2) % p for b in range(p)]
                good = sum(x in squares for x in values)
                assert 2*good == p-values.count(0)-sign
                if p == 3:
                    assert good == int(level != 0)
                else:
                    assert 2*good >= p-3
                counts["field comparisons"] += 1
    modulus = 3**6
    squares = {x*x % modulus for x in range(modulus)}
    for a in range(1, 27):
        if a % 3 == 0:
            continue
        for level in range(0, modulus, 3):
            w = (1+(level//3)**2)*a % 3
            for b in range(9*w, modulus, 27):
                value = (b*(a-2*b)-level**2) % modulus
                assert value % 27 == 9 and value in squares
                counts["three-adic lifts"] += 1
    print("Local controls", dict(counts))


def coefficient(pairs, first, second, level):
    result = 0
    for x, half_y in pairs[first]:
        for u, half_v in pairs[second]:
            real = x*u+4*half_y*half_v
            imag = 2*(half_y*u-x*half_v)
            result += (imag-level*real) % (4*level) == 0
    return result


def minor_checks():
    pairs = norm_pairs(1023)
    for spacing in (16, 32, 48, 64):
        level = spacing//2
        # The target shift is 2^k, with odd-identity at the odd component.
        # Multiplication by an odd unit picks either member of each conjugate pair.
        endpoints = []
        for a in range(7, 1024, 8):
            last = isqrt((a*a-1)//2)//spacing
            if not last or any(gcd(a, spacing*s) != 1 for s in range(1, last+1, 2)):
                continue
            for b in range(5, a//2+1, 8):
                first = a-2*b
                if first <= a//2 or not level**2 < first*b < 9*level**2:
                    continue
                if coefficient(pairs, first, b, level):
                    endpoints.append((first, b))
        # Each selected first norm puts an upper bound on the next second norm.
        selected = []
        for first, second in sorted(endpoints):
            if not selected or selected[-1][0]*second < level**2:
                selected.append((first, second))
        checked = 0
        for i, (first, _) in enumerate(selected):
            for j, (_, second) in enumerate(selected):
                value = coefficient(pairs, first, second, level)
                if i == j:
                    assert value == 1
                if i < j:
                    assert first*second < level**2 and value == 0
                checked += 1
        assert selected
        print("Spacing, diagonal possibilities, rank witness, checked entries",
              spacing, len(endpoints), selected, checked)


def moment_bounds():
    # Test decimal constants with rational bounds for natural logs.
    low = Fraction(69314, 100000)
    high = Fraction(69315, 100000)
    assert 1-Fraction(332_192_844, 4*86_000_000) > Fraction(34, 1000)
    assert 166_096_422-55_365_475-24_228_000-55 > 86_000_000
    # h2(1/4)=2-(3/4)log2(3)>.81. With weight 512 the drift exceeds .06.
    assert 3**75 < 2**119 and 3**5 < 2**8
    assert 8*6*1300 > 100*121*7*high
    assert Fraction(34, 1000)-Fraction(1, 2**7) > Fraction(1, 2**6)
    # log(86,000,000/25)<15.06 via the positive exponential series.
    log_ratio = Fraction(1506, 100)
    assert sum(log_ratio**i/factorial(i) for i in range(52)) > 86_000_000//25
    assert Fraction(1256, 1000)*(log_ratio+1/(86_000_000*low)) < 19
    assert 1308+1024*19/((1-Fraction(1, 2**16))*low) < 29_400
    assert 3*100_002+29_400 == 2*164_703
    assert 199_929-30-2-164_709 == 35_188
    assert 199_930+54 < 200_000-6
    print("Third moment log upper, good incidence probability log lower, binary rank log lower",
          29_400, -164_703, 35_188)


def target_bounds():
    x_bits, wheel_low = 166_096_422, 24_140_073
    odd_bits = x_bits-55_365_475
    factors = 2_063_688+(odd_bits-wheel_low)//25
    period = 49_323_715+odd_bits-wheel_low+8
    assert period < x_bits-5 and factors == 5_527_322
    # Reciprocal sum <= log(factors+1) < 16. Log product loss < 120 natural units.
    assert factors+1 < (Fraction(27, 10))**16
    assert Fraction(15, 2)*16 < 256*Fraction(69, 100)
    survivors = x_bits-4-3-5-256-factors
    assert survivors > 160_568_800
    assert Fraction(2*x_bits, 17)+65536*29 < 21_441_300
    beta_bits = x_bits-55_365_475-wheel_low-55+1
    duplicate = beta_bits+50+2*21_441_300-141_096_327
    assert duplicate == -11_622_857
    assert 6**1024*2**6100 < factorial(1024)
    assert -6_907_715+40+(4*25+21)*1024 < -6_783_700
    assert 44+1_000_000+20*1024-1_031_727 == -11_203
    print("Period and wheel size bounds, survivors log lower, duplicate probability log upper",
          period, factors, survivors, duplicate)


if __name__ == "__main__":
    start = process_time()
    local_checks()
    minor_checks()
    moment_bounds()
    target_bounds()
    print("Control CPU", process_time()-start)

