"""A gap in possible divisor ratios for the entire 33-position prime grid."""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt

from flint import arb, ctx, fmpz

from grid_companion_projection import SHIFTS
from grid_companion_digit import strong
from grid_strip_holdout import small_primes
from proth_binary_interval import COUNT, LIMIT, POWER
from proth_cm58wraplogarchive import prime_index
from twist_all import bias_bound

RATIO_BITS = 640
N_BITS = 332_192_842
MIN_BASE_BITS = 208


def bounds():
    b = RATIO_BITS
    assert len(SHIFTS) == 33 and max(map(abs, SHIFTS)) < 2**26
    assert (1 << (2*b)) + 4*(1 << b)*3**16 < 1 << (2*b+1)
    # For D a nonzero square, compare the maximum bit length of T+sqrt(D)
    # to the power of two it must contain.
    assert 2*b+1 < N_BITS+b+2
    upper_bits = (N_BITS+b+4)//2 + 1
    assert upper_bits < POWER+1-b
    assert all(u == 1 or isqrt(u*(u-1))**2 != u*(u-1) for u in SHIFTS)

    primes = prime_index(0, LIMIT+1, list(small_primes(isqrt(LIMIT)))[1:])
    total = len(primes)-1  # omit 3
    assert total == 3_019_813
    split_lower = 2*(total-(2*b+1))
    # Upper bound for the logarithmic integral by the left ends of dyadic bins.
    integral = arb(0)
    for j in range(1, LIMIT.bit_length()):
        length = min(LIMIT, 1 << (j+1)) - (1 << j)
        integral += length / (j*arb(2).log())
    x = arb(LIMIT)
    ell, pi = x.log(), arb.pi()
    a = 1/(2*pi) - ell.log()/(pi*ell) + arb("5.8")/ell
    c = 1/(8*pi) - ell.log()/(2*pi*ell) + 3/ell
    d = arb("0.3")+arb("13.3")/ell
    remainder = x.sqrt()*(a*(2*b+3)*arb(2).log()+2*c*ell+d)
    assert integral + remainder < 5_877_819 < split_lower
    print("GRH ideal count upper, required lower", integral+remainder, split_lower)
    print("T+z bits below, power of two exponent at least", upper_bits, POWER+1-b)

    # Condition the integer-weight sampler on p >= 2^208.
    removed = Fraction(45*180, 1 << (5*(256-MIN_BASE_BITS)//2))
    bias = (bias_bound(256, N_BITS)+removed)/(1-removed)
    unit_fraction = Fraction(1, 1 << (b-26+1))
    risk = COUNT*len(SHIFTS)*(unit_fraction + bias)
    assert risk < Fraction(284, 10**23)
    print("Unit exponent, short prime bias, all-label risk", b-26+1, float(bias), float(risk))
    # At most seven target signs including the final positive return.
    assert max(((u-1) & (1-u)).bit_length()-1 for u in SHIFTS[1:]) == 6
    strong_cap = Fraction(1, 4)+7*bias
    assert (1 << 28)*strong_cap**50 < Fraction(212, 10**24)
    assert (1 << 28)*(2*unit_fraction+7*bias) < Fraction(2, 10**20)
    print("Strong bounds for at most two distinct primes, 50-round general",
          float((1 << 28)*(2*unit_fraction+7*bias)), float((1 << 28)*strong_cap**50))


def examples():
    # Directly count Euler passes among all units. Include cases with common
    # factors between A and the reduced ratio, and both parities of x+y.
    cases = units = passed = 0
    for p, q in combinations([s for s in small_primes(67) if s >= 5], 2):
        n = p*q
        g = gcd(p-1, q-1)
        x, y = (p-1)//g, (q-1)//g
        for a in (1, 5, 11, 35, 65):
            good = total = 0
            exponent = a*(n-1)//2
            for base in range(1, n):
                if gcd(base, n) > 1:
                    continue
                total += 1
                good += pow(base, exponent, n) == int(fmpz(base).jacobi(n)) % n
            assert total == (p-1)*(q-1)
            assert 2*x*y*good == total*gcd(a, x*y)
            cases += 1
            passed += good
            units += total
    print("Semiprime and exponent pairs, unit checks, passes", cases, units, passed)


def local_obstruction():
    # Check the discriminant identity and the two possible obstructions
    # exhaustively at a small lcm cutoff. The GRH inequality is for full size.
    cutoff = 17
    lcm = 5*7*11*13*17
    width = 39
    y = lcm**2 << width
    counts = [0, 0, 0]
    for a in (5, 11, 17):
        for u in SHIFTS:
            n = y//a+u
            divisors = {1}
            for p, power in fmpz(n).factor():
                assert p > cutoff
                divisors = {v*int(p)**j for v in divisors for j in range(power+1)}
            for p in divisors:
                q = n//p
                if p == 1 or p > q:
                    continue
                g = gcd(p-1, q-1)
                r, s = (p-1)//g, (q-1)//g
                t = 2*g*r*s+r+s
                disc = (r-s)**2+4*r*s*u
                assert disc and t*t-disc == 4*r*s*(y//a)
                for prime in (5, 7, 11, 13, 17):
                    assert (t*t-disc) % prime == 0
                if disc > 0 and isqrt(disc)**2 == disc:
                    root = isqrt(disc)
                    assert (t-root)*(t+root) % (1 << (width+2)) == 0
                    counts[0] += 1
                else:
                    counts[1] += 1
                counts[2] += 1
    print("Scaled divisor pairs, square and nonsquare discriminants, total", counts)


def strong_checks():
    cases = units = 0
    for n in range(9, 700, 2):
        factors = fmpz(n).factor()
        if len(factors) == 1 and factors[0][1] == 1:
            continue
        for a in (1, 5, 11):
            if gcd(n, a) != 1:
                continue
            s = ((n-1) & (1-n)).bit_length()-1
            odd = a*(n-1) >> s
            t = s
            roots = 1
            for prime, _ in factors:
                p = int(prime)
                width = ((p-1) & (1-p)).bit_length()-1
                t = min(t, width)
                roots *= gcd(odd, p-1)
            k = len(factors)
            expected = roots*(1+sum(1 << (i*k) for i in range(t)))
            bases = [p for p in range(1, n) if gcd(p, n) == 1]
            assert expected == sum(strong(n, a, p) for p in bases)
            assert expected*(1 << (k-1)) <= len(bases)
            cases += 1
            units += len(bases)
    print("Strong composite and multiplier combinations, units", cases, units)


if __name__ == "__main__":
    ctx.prec = 150
    ctx.threads = 1
    bounds()
    examples()
    local_obstruction()
    strong_checks()
