"""One theta coefficient for the screened ternary progression."""
from fractions import Fraction
from math import isqrt
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly, nmod_poly

from grid_parallel_sqjointgoldcube import COUNT as WIDTH, screened_indices
from grid_parallel_sqjointgoldhold import EXPONENT, OFFSET, POWER, ROWS
from grid_strip_holdout import small_primes

ORDER = 42_340_964
TRITS = 48_441_766


def chi(n):
    return (0, 1, 0, 1, 0, -1, 0, -1)[n % 8]


def valuation(n, prime):
    assert n
    count = 0
    while n % prime == 0:
        n //= prime
        count += 1
    return count


def coefficient(factors):
    total = 1
    for p, e in factors:
        value = chi(p)*p*p
        total *= (value**(e+1)-1)//(value-1)
    assert total % 24 == 0
    return -total//24


def theta_series(length, modulus=None):
    theta = [0]*length
    psi = [0]*length
    theta[0] = 1
    for x in range(1, isqrt(length-1)+1):
        theta[x*x] = 2
    for r in range((isqrt(8*length-7)-1)//2+1):
        psi[r*(r+1)//2] = 1
    if modulus:
        tower = nmod_poly(psi, modulus)
        square = nmod_poly(theta, modulus)
    else:
        tower = fmpz_poly(psi)
        square = fmpz_poly(theta)
    return square.mul_low(tower.pow_trunc(5, length), length)


def sturm():
    # The four Eisenstein series, including odd-index restrictions, have level 32.
    bound = 3*32*3//(2*12)
    assert bound == 12
    series = theta_series(2)
    for n in range(1, bound+1):
        def twisted_sum(left, right):
            return sum(left(n//d)*right(d)*d*d for d in range(1, n+1) if n%d == 0)

        def chi4(x):
            return (0, 1, 0, -1)[x % 4]

        def chi8(x):
            return chi4(x)*chi(x)

        diff = twisted_sum(chi4, chi8) - twisted_sum(chi8, chi4)
        if n % 2:
            diff += twisted_sum(lambda _: 1, chi) - twisted_sum(chi, lambda _: 1)
        value = int(series[n//8]) if n % 8 == 5 else 0
        assert diff == -96*value


def direct_control(length):
    start = process_time()
    series = theta_series(length)
    elapsed = process_time()-start
    odd = eligible = primes = false = 0
    for i in range(length):
        m = 8*i+5
        factors = [(int(p), e) for p, e in fmpz(m).factor()]
        value = int(series[i])
        assert value == coefficient(factors)
        odd += value % 2
        if m % 3 != 1:
            continue
        a = valuation(m-1, 3)
        if m >= 3**(2*a):
            continue
        eligible += 1
        prime = bool(fmpz(m).is_prime())
        primes += prime
        false += value % 2 and not prime
        assert (value % 2 == 1 and value % 3**(a-1) == 0) == prime
    print("Direct indices, odd, eligible, prime, composite odd, series ms",
          length, odd, eligible, primes, false, round(1000*elapsed, 3))


def timed(fn):
    times = []
    for _ in range(3):
        start = process_time()
        result = fn()
        times.append(process_time()-start)
    return result, round(1000*median(times), 4)


def reduced(a):
    power = 3**a
    labels = [1+4*power*u for u in range(1, power//4+1, 2)]
    assert labels[-1] < power**2
    scale = power//3

    def simultaneous():
        series = theta_series(labels[-1]//8+1, 2*scale)
        return [int(series[m//8]) == scale for m in labels]

    marks, shared_ms = timed(simultaneous)
    prime, direct_ms = timed(lambda: [bool(fmpz(m).is_prime()) for m in labels])
    assert marks == prime
    print("Power, labels, primes, shared and direct ms",
          a, len(labels), sum(marks), shared_ms, direct_ms)


def first_prime(residue, stride):
    for j in range(10000):
        p = residue+j*stride
        if p > 1 and fmpz(p).is_prime():
            return p
    raise AssertionError("No prime found")


def precision_control():
    # h = 1 mod 3^64 and 3 mod 8. The auxiliary factor contributes one extra trit.
    h = first_prime(1+2*3**64, 8*3**65)
    power = 3**160
    base = pow(h, -2, power)
    p = first_prime(base+((5-base) % 8)*power, 8*power)
    m = p*h*h
    assert m < power**2 and m % power == 1 and m % 8 == 5 and p != h
    value = coefficient([(p, 1), (h, 2)])
    assert valuation(p-1, 3) == 64
    assert value % (2*3**64) == 3**64 and valuation(value, 3) == 64
    print("Composite digits, p, h, exact matching trits", len(str(m)), p, h, 64)


def cubic_exclusion():
    # A zero carry would force m=(1+2x)(1-x)^2. Eliminate all possible i.
    remaining = np.arange(WIDTH, dtype=np.int32)
    for p in small_primes(163):
        if p <= 3:
            continue
        scale = 4*pow(3, POWER, p)
        first = 1+scale*(3*pow(2, OFFSET, p)+1)
        x = np.arange(p, dtype=np.int64)
        residues = (((1+2*x)*(1-x)**2-first)*pow(2*scale, -1, p)) % p
        possible = np.zeros(p, dtype=bool)
        possible[residues] = True
        remaining = remaining[possible[remaining % p]]
    assert not len(remaining)
    print("Zero-carry positions after cubic images through 163", len(remaining))


def fixed_prefix():
    assert 5*ORDER-2*POWER == 2 and 2*ORDER < POWER
    modulus = fmpz(3)**(3*ORDER-POWER)
    residue = ((fmpz(12) << OFFSET)+4) % modulus
    assert 3*residue > modulus
    assert 3*(residue+8*(WIDTH-1)) < 2*modulus
    log3 = arb(3).log()/arb(2).log()
    assert arb(104).log()/arb(2).log()+OFFSET < POWER*log3
    assert EXPONENT < 2*POWER*log3
    v = ORDER-1
    upper = v+(EXPONENT-v*log3)/44
    assert TRITS < upper < TRITS+1 and TRITS < POWER
    print("Block exponent, floor of 10000 times ratio, cap on v3(T)",
          3*ORDER-POWER, int(10000*residue//modulus), float(upper))
    cubic_exclusion()


def fixed_residues():
    # Use a fixed prime only to verify the target arithmetic. The probability
    # bound uses a uniform random prime from the entire bit interval.
    bits = 179
    low = 1 << (bits-1)
    modulus = first_prime(low+1, 2)
    assert modulus.bit_length() == bits
    indices = screened_indices()
    assert len(indices) == 463_436
    log2 = arb(2).log()
    assert 1/(bits*log2)-arb("1.25506")/(2*(bits-1)*log2) > arb(1)/(4*bits)
    risk = Fraction(4*bits*len(indices)*2*EXPONENT, (bits-1)*(1 << bits))
    assert risk < Fraction(1, 1 << 128)
    step = pow(3, POWER, modulus)
    origin = 3*pow(2, OFFSET, modulus)+1
    factor = pow(3, POWER-1, modulus)
    inverse = pow(24, -1, modulus)
    square = 0
    for index in indices.tolist():
        u = origin+2*index
        value = factor*u*(1+2*step*u) % modulus
        label = (1+4*step*u) % modulus
        assert value == (label*label-1)*inverse % modulus
        square += value*value
    print("Target residues, fixed modulus, squared checksum, uniform risk",
          len(indices), modulus, square % modulus, float(risk))


def random_window():
    # A new uniform block of WIDTH consecutive indices aligned to WIDTH.
    # Each address rules out all prime factors below WIDTH before applying the filter.
    cutoff = 51
    bound = Fraction()
    for s in range(cutoff+1):
        modulus = 3**(cutoff-s)
        minimum = max(WIDTH**s, 2*modulus-1)
        bound += 2*(Fraction(1, minimum**2)+Fraction(1, minimum*modulus))
    # The small-h root rounding and large-h complementary core bounds.
    assert WIDTH == 1 << 22
    length_bits = ROWS-22
    split = 120_000_000
    assert 22+split-length_bits < -1000
    assert 22+1+EXPONENT-2*split-length_bits < -1000
    risk = WIDTH*bound+Fraction(2, 1 << 1000)
    assert risk < Fraction(1, 1 << 128)
    print("Random-window trits, coefficient modulus bits, grid risk cap",
          cutoff-1, (2*3**(cutoff-1)).bit_length(), float(risk))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 128, 1
    start = process_time()
    sturm()
    direct_control(65536)
    for a in [4, 5, 6]:
        reduced(a)
    precision_control()
    fixed_prefix()
    fixed_residues()
    random_window()
    print("CPU seconds", round(process_time()-start, 3))
