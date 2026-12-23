"""Bounds on the remaining sampler bias after a partial reduction in root multiplicity."""
from math import factorial, gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_affine_distinct import split_moments, split_sieve
from grid_affine_root_mass import (
    BITS, DEGREE, DIVISOR_BITS, FAILURE, LEAVES, N, TWO, W, WHEEL, prime_windows,
)
from grid_strip_holdout import small_primes


HEIGHT = N + 2
LARGE = 34_000_000
MEDIUM = 1_000_000
MAX_WEIGHT = 26
SCREEN_BITS = (22, 28, 76)
RISK = TWO**-60
WINDOW_ERROR = TWO**-115
CHAR_ERROR = TWO**-86
# Strict upper bounds for 128 sum 1/p from the cutoff to 2^33.
EARLY = {22: "0.406", 28: "0.16416", 76: "0"}


def fixed_modulus(bits):
    """Relative theta error at the original wheel, hence also at its divisor 256."""
    height = bits * TWO.log()
    radius = arb("9.645908801")
    assert height > 500 * arb(10).log() and height > 4 * radius * arb(WHEEL).log()**2
    t = (height / radius).sqrt()
    regular = arb("1.4579") * WHEEL * t * (-t).exp()
    powers = arb("1.001") * WHEEL * (-height / 2).exp()
    conductor = arb(4 * W)
    real = arb("1.012") * (-40 * height / (conductor.sqrt() * conductor.log()**2)).exp()
    return regular + real + powers


def harmonic(bits, height):
    """Upper bound on the sum of 1/(p-1) for eligible primes up to 2^height."""
    start = max(33, bits)
    assert start < height <= HEIGHT
    low = start * TWO.log()
    head = arb(EARLY[bits]) / DEGREE
    density = (arb(height) / start).log() / DEGREE
    error = (1 / low + 2 / low**2) / 840
    return head + density + error + arb(1) / (2**bits - 1)


def split_bounds():
    flags = split_sieve()
    for bits in SCREEN_BITS:
        if bits < 33:
            mass, _, _ = split_moments(flags, bits)
            assert mass + DEGREE * int(flags.sum()) * TWO**-60 < arb(EARLY[bits])
        start = max(33, bits)
        # Uniform |sum log p/p - u/128| for 0 <= u <= HEIGHT log 2.
        low = start * TWO.log()
        header = 33 * TWO.log() * arb(EARLY[bits]) / DEGREE
        error = ((arb(HEIGHT) / start).log() + 2 / low) / 840
        assert low / DEGREE + header + error < 2 < 3 * TWO.log()
        assert harmonic(bits, HEIGHT) < arb("0.13")
    assert fixed_modulus(LARGE) < TWO**-115
    assert fixed_modulus(MEDIUM) < TWO**-20
    print("Fixed-wheel theta error log2 at large and medium cutoffs",
          *((fixed_modulus(h).log() / TWO.log()).str(9) for h in (LARGE, MEDIUM)))


def conductor_bounds():
    """Average over the prescribed q. Allow both wheels, both sides and all weights."""
    prime_windows()
    assert MEDIUM < LARGE < DIVISOR_BITS < N - LARGE
    assert HEIGHT < 10 * LARGE and arb(N) / (LARGE - 2) < 11
    # Each coefficient energy divided by its dyadic scale.
    assert 2 * 11**2 * (MAX_WEIGHT**2 * arb("0.13")).exp() < TWO**135
    assert 2 * (HEIGHT * TWO.log())**2 < TWO**135
    assert (HEIGHT + 1)**2 < 2**58 and BITS * LEAVES + 1 < 2**27
    assert 4 * (2 + HEIGHT * TWO.log()) < TWO**30
    top = BITS * LEAVES
    alpha = arb("0.85")
    terms = (-alpha * (BITS - 1),
             (1 - alpha) * top - arb(LARGE) / 2,
             (2 - alpha) * top - arb(N) / 2 + 1)
    # 32 for the large sieve, <4 for AB/X, two copies of the middle term.
    mean = TWO**(135 + 5 + 30 + 2 + 58 + 27) * (
        TWO**terms[0] + 2 * TWO**terms[1] + TWO**terms[2])
    cases = 2 * len(SCREEN_BITS) * MAX_WEIGHT * 3
    loss = FAILURE + cases * mean / CHAR_ERROR
    assert mean < TWO**-177 and loss < RISK
    discrepancy = CHAR_ERROR * WHEEL * HEIGHT * TWO.log()
    assert discrepancy < TWO**-27
    # Loss in passing from prime log sums to the number of primes.
    bridge = (1 - 6 * WINDOW_ERROR - discrepancy) * N / (HEIGHT * (1 + WINDOW_ERROR))
    assert bridge > 1 - TWO**-25
    print("Mean bilinear error, total bad-q risk (log2), lower multiplier",
          (mean.log() / TWO.log()).str(9), (loss.log() / TWO.log()).str(9), bridge.str(13))
    return discrepancy


def repeated_large_prime(bits, weight):
    """Upper cost of one prime above 2^LARGE appearing more than weight times."""
    if (weight + 1) * LARGE >= HEIGHT:
        return arb(0)
    log_weight = arb(weight).log() / TWO.log() * HEIGHT / bits
    log_length = N - BITS * LEAVES - WHEEL.bit_length()
    harmonic_tail = TWO**(-weight * LARGE) / weight
    boundary = TWO**(arb(HEIGHT) / (weight + 1) - log_length)
    cost = TWO**log_weight * (harmonic_tail + boundary) * HEIGHT * TWO.log()
    assert cost < TWO**-1000
    return cost


def tilted_log(bits, weight, height):
    """Logarithm of the Euler product bound at exponent 1-5/(height log 2)."""
    delta = 5 / (height * TWO.log())
    # sum 5^j/(j j!), tail smaller than the last included term
    series = sum(arb(5)**j / (j * factorial(j)) for j in range(1, 81))
    series += arb(5)**80 / (80 * factorial(80))
    assert 2 * 5 < 81 and 1 / (1 - TWO**(-bits * (1 - delta))) < 1 + TWO**-20
    mass = harmonic(bits, height) + series / DEGREE + 4 * delta * arb(5).exp()
    return weight * (1 + TWO**-20) * mass


def smooth_remainder(bits, weight):
    """A smooth pair has either a medium prime in the second factor, or a tiny tail."""
    large = tilted_log(bits, weight, LARGE)
    medium = tilted_log(bits, weight, MEDIUM)
    exponent = 2 * large - 5 * arb(N - LARGE) / LARGE
    with_prime = (1 + 6 * TWO**-20) * HEIGHT / MEDIUM * exponent.exp()
    exponent = large + medium - 5 * arb(N - 2 * LARGE) / MEDIUM
    without_prime = 3 * WHEEL * HEIGHT * TWO.log() / weight * exponent.exp()
    assert with_prime < TWO**-24 and without_prime < TWO**-1800
    return with_prime + without_prime


def ratio_upper(bits, weight, discrepancy):
    """Upper bound on total normalized proposal weight divided by prime count."""
    assert 1 <= weight <= MAX_WEIGHT
    # Geometric first and second moments of the local exponent, including repeats.
    u = TWO**-bits
    inflation = 1 + TWO**-18
    assert (1 + u) / (1 - u)**3 < inflation
    first = weight * inflation * (arb(LARGE) / DEGREE + 3)
    second = weight * inflation * (arb(LARGE)**2 / (2 * DEGREE) + 6 * LARGE)
    correction = 1 + first / N + (first**2 + second) / (N * (LARGE - 2))
    mass = (weight * harmonic(bits, HEIGHT)).exp()
    large = (1 + 6 * WINDOW_ERROR) * mass * correction * HEIGHT / N
    other = smooth_remainder(bits, weight) + repeated_large_prime(bits, weight)
    return (large + other + 2 * discrepancy) / (1 - WINDOW_ERROR)


def chances():
    split_bounds()
    discrepancy = conductor_bounds()
    print("Screen, bias, ratio upper, one-draw lower, 14-draw lower, sufficient count")
    for bits in SCREEN_BITS:
        for weight in range(1, MAX_WEIGHT + 1):
            ratio = ratio_upper(bits, weight, discrepancy)
            miss = 1 - 1 / ratio
            loss = RISK + 32 * LEAVES * TWO**(1 - BITS)
            enough = next(k for k in range(1, 33) if 1 - miss**k - loss > arb("0.5"))
            if weight in (1, 2, 5, 6, 8, 16, 22, 23, 24, 25, 26):
                print(bits, weight, ratio.str(10), (1 / ratio - loss).str(10),
                      (1 - miss**14 - loss).str(10), enough)
            if weight == 5:
                assert enough == 1
            if weight == 16:
                assert enough <= 6
            if weight == (25 if bits == 76 else 23):
                assert enough <= 14


def local_check():
    """The primitive-character majorant on a product of three small primes."""
    primes = (5, 7, 11)
    q = 5 * 7 * 11
    count = 0
    for r in range(q):
        if gcd(r, q) != 1:
            continue
        for n in range(q):
            kernel = 1
            for p in primes:
                if n % p:
                    kernel *= (p - 1) if (n - r) % p == 0 else 0
            exact = 240 * (n == r)
            assert kernel >= exact and (gcd(n, q) != 1 or kernel == exact)
            count += kernel != exact
    print("Local majorant, strict cases", count)
    assert count > 0


def control(bits, modulus, q, wheel, cutoff):
    """Check pointwise log bounds as integer products on a whole reduced progression."""
    x = 1 << bits
    step = wheel * modulus * q
    offset = 1 if wheel == 1 else 1 + modulus * q * pow(modulus * q, -1, 3)
    length = (x + step - 1) // step
    first = offset + step * length
    labels = first + step * np.arange(length, dtype=np.int64)
    assert x < first < labels[-1] < 3 * x < q**3
    assert cutoff**2 < x
    eligible = np.ones(length, dtype=bool)
    occurrences = {}
    for p in small_primes(isqrt(int(labels[-1]))):
        if step % p == 0:
            continue
        start = -first * pow(step, -1, p) % p
        if p % modulus != 1:
            eligible[start::p] = False
            continue
        for i in range(start, length, p):
            occurrences.setdefault(i, []).append(p)
    primes = smooth_count = repeated = crossing = 0
    totals = {1: 0, 5: 0, 16: 0, 23: 0, 24: 0, 128: 0}
    for i, value in enumerate(labels):
        n = int(value)
        prime = bool(fmpz(n).is_prime())
        assert not prime or eligible[i]
        if not eligible[i]:
            continue
        primes += prime
        remaining = n
        factors = {}
        for p in occurrences.get(i, ()):
            exponent = 0
            while remaining % p == 0:
                remaining //= p
                exponent += 1
            factors[p] = exponent
        if remaining > 1:
            assert remaining % modulus == 1 and fmpz(remaining).is_prime()
            factors[remaining] = 1
        assert prime == (sum(factors.values()) == 1)
        for c in totals:
            totals[c] += c**(len(factors) - 1)
        small = 1
        large = {}
        for p, exponent in factors.items():
            if p <= cutoff:
                small *= p**exponent
            else:
                large[p] = exponent
        if not large:
            a = 1
            for p, exponent in factors.items():
                for _ in range(exponent):
                    if a < cutoff:
                        a *= p
            assert cutoff <= a <= cutoff**2 and n % a == 0
            b = n // a
            assert len(factors) <= sum(a % p == 0 for p in factors) + sum(
                b % p == 0 for p in factors)
            smooth_count += 1
            continue

        # Each eligible lower term has f(d) = f(n)/c. Its log sum is at most log n.
        lower_product = 1
        for p in large:
            d = n // p
            if d > x // cutoff or any(d % (r*r) == 0 for r in factors):
                continue
            if any(d % r == 0 and x < d*r <= 3*x for r in factors):
                crossing += 1
                continue
            assert d % p != 0
            lower_product *= p
        assert lower_product <= n and n % lower_product == 0
        repeated += max(large.values()) > 1
        # Exponent in this product is f(n/p)/(f(n)/c).
        for c in (1, 2, 5, 16, 23):
            if max(large.values()) > c:
                continue
            upper_product = 1
            for p, exponent in large.items():
                upper_product *= p if exponent == 1 else p**c
            assert small * upper_product >= n
    print("Reduced bits, modulus, step, labels, primes, smooth, repeated, crossing, weights",
          bits, modulus, step, length, primes, smooth_count, repeated, crossing, totals)
    assert list(totals.values()) == sorted(totals.values())
    return smooth_count, repeated, crossing


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    chances()
    local_check()
    counts = control(24, 4, 19 * 23, 1, 128)
    assert min(counts) > 0
    control(27, 8, 29 * 31, 3, 512)
    control(39, 256, 101 * 127, 3, 4096)
    print("CPU seconds", round(process_time() - started, 3))
