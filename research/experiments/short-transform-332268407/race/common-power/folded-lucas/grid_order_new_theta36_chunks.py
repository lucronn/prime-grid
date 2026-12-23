"""Check a disjoint multiplier set, exact chunk tests and binary-state costs."""
from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, isqrt, lcm, log2, prod
from statistics import median
from time import process_time

import gmpy2
from flint import arb, ctx, fmpz
from gmpy2 import mpz
import numpy as np

from grid_eisenstein_monomial import prime_power
from grid_eisenstein_wheel import balanced, product, segments
from grid_order_new_theta36_thinpair import N, wheel
from grid_parallel_smoothcount import prime_counts
from grid_strip_holdout import small_primes

LIMIT = 150_000_000
SMOOTH = 16_384
WIDTH = 64
BITS_PER_YEAR = 8*320_000_000_000*365*86400


def population(limit, smooth):
    """Each excluded b has exactly one prime divisor above smooth."""
    assert smooth**2 > limit and limit % 30 == 0 and smooth > 5
    pi = prime_counts(limit)
    boundary = sum(1 for _ in small_primes(smooth))
    removed = sum(pi[limit//k]-boundary for k in range(1, limit//(smooth+1)+1)
                  if gcd(k, 30) == 1)
    c = prod(prime_power(p, limit) for p in small_primes(smooth) if p > 5)
    return 8*(limit//30)-removed, mpz(c), pi[limit]


def build_wheel():
    count, c, total = population(LIMIT, SMOOTH)
    parts = []
    split = 0
    seen = 1  # segments omits two
    # Independently count rejected b by large prime, instead of by cofactor.
    coprime = np.cumsum([int(gcd(i, 30) == 1) for i in range(LIMIT//SMOOTH+1)])
    rejected = 0
    for primes in segments(LIMIT):
        seen += len(primes)
        rejected += int(coprime[LIMIT//primes[primes > SMOOTH]].sum())
        special = primes[primes % 3 == 1].tolist()
        split += len(special)
        parts.append(product(special))
    r = balanced(parts)
    assert seen == total and count == LIMIT//30*8-rejected
    print("Primes, split primes, wheel bits, C bits, count",
          seen, split, r.bit_length(), c.bit_length(), count)
    return r, c, count


def separate(a, f, limit, bits):
    """Check a/f against every rational of denominator at most limit²."""
    precision = bits+64
    prefix = int(((a % f) << precision)//f)
    x = Fraction(prefix, 1 << precision)
    near = x.limit_denominator(limit**2)
    assert abs(x-near) > Fraction(1, 1 << bits)+Fraction(1, 1 << precision)
    assert (a+f) << bits < f*f
    return hex(prefix), near


def mixed_windows(exponent):
    """32 transitions from a nonempty prefix, first six new bits mixed."""
    length = exponent.bit_length()
    if length <= 32:
        return 0
    # The last 26 bits of a window do not affect this decision.
    count = 0
    step = 1 << 20
    for start in range(26, length-6, step):
        size = min(step, length-6-start)
        block = exponent[start:start+size+5]
        changes = block ^ (block >> 1)
        mixed = changes | (changes >> 1)
        mixed |= mixed >> 2
        mixed |= changes >> 4
        count += gmpy2.popcount(mixed[:size])
    return count


def prize():
    r, c, count = build_wheel()
    a = 4*r*r
    e = ceil(((N-gmpy2.log2(a))/log2(3)-1)/2)
    f = mpz(3)**(2*e+1)
    h = a*f
    assert h//9 < 1 << N < h and f*f < h and h > 2*LIMIT**4
    print("e, F bits, H bits, separation prefix and closest rational",
          e, f.bit_length(), h.bit_length(), *separate(a, f, LIMIT, 136))
    exponent = (h//3)*c*c
    low = arb(N)*arb(2).log()
    high = arb(h.bit_length())*arb(2).log()+2*arb(LIMIT).log()
    print("Decimal log bounds", (low/arb(10).log()).str(16),
          (high/arb(10).log()).str(16))
    del r, a, h, f
    length = exponent.bit_length()
    digest = sha256(exponent.to_bytes((length+7)//8, "little")).hexdigest()
    mixed = mixed_windows(exponent)
    print("Exponent bits, digest, mixed windows of 32", length, digest, mixed)
    # Twice the final height is at least 2 * 2^26 * log2(5) for an exact window.
    assert 4*(1 << 26) > N//2 and 4*(1 << 32) > WIDTH*N//2
    rate = arb.const_euler().exp()*arb(LIMIT).log()/low
    half = int((-arb(2).log()/(1-rate).log()).ceil().unique_fmpz())
    assert half <= count and (1-rate)**half < arb("0.5") < (1-rate)**(half-1)
    print("Optimistic modeled prime probability, tests for half", rate.str(13), half)
    for k in (half, count):
        size = k*N
        dense = arb(size)*(length-1)/BITS_PER_YEAR
        regroup = arb(size)*mixed/(2*34*WIDTH*BITS_PER_YEAR)
        # Six extra steps give sufficient height even if all 64 labels stay together.
        fixed = arb(size)*(mixed-6)/(2*40*BITS_PER_YEAR)
        assert regroup > 1
        print("Labels, chunks, TB, write years dense / fixed / regrouped", k,
              (k+WIDTH-1)//WIDTH, *(x.str(11) for x in
              (arb(size)/(8*10**12), dense, fixed, regroup)))
    print("64-label lower GB, minimum whole bytes per label", WIDTH*N/8e9, (N+7)//8)


def locate(g, h, labels):
    """Read the two low coefficients for short lists. Check membership for longer lists."""
    if g == 1:
        return []
    if g >= h**3:
        return [b for b, n in labels if g % n == 0]
    pair, total = divmod((g-1)//h, h)
    if pair == 0:
        return [isqrt(total)]
    delta = isqrt(total**2-4*pair)
    return [isqrt((total-delta)//2), isqrt((total+delta)//2)]


def decide(rows, width):
    decisions = []
    for h, labels in rows:
        hits = []
        for start in range(0, len(labels), width):
            chunk = labels[start:start+width]
            if width == 1:
                b, n = chunk[0]
                z = gmpy2.powmod(5, (n-1)//3, n)
                if (z*z+z+1) % n == 0:
                    hits.append(b)
                continue
            modulus = prod(n for b, n in chunk)
            common = lcm(*(b for b, n in chunk))
            z = gmpy2.powmod(5, (h//3)*common**2, modulus)
            g = gmpy2.gcd(z*z+z+1, modulus)
            hits.extend(locate(g, h, chunk))
        decisions.append(hits)
    return decisions


def reduced():
    for limit, smooth in ((240, 17), (240, 240), (3000, 64), (30_000, 251)):
        count, c, _ = population(limit, smooth)
        assert count == sum(c % b == 0 for b in range(1, limit+1))
    for sample in (mpz(2)**64, mpz(2)**100-1, mpz(5)**53, mpz(3)**719):
        digits = sample.digits(2)
        assert mixed_windows(sample) == sum(len(set(digits[i:i+6])) > 1
                                            for i in range(1, len(digits)-31))
    rows, expected = [], []
    limit = 240
    a = 4*mpz(wheel(limit))**2
    bs = [b for b in range(1, limit+1) if gcd(b, 30) == 1]
    assert len(bs) == WIDTH
    for e in range(64, 80):
        f = mpz(3)**(2*e+1)
        h = a*f
        assert f*f < h and 2*limit**4 < h
        separate(a, f, limit, 48)
        labels = [(b, 1+h*b*b) for b in bs]
        running = 1
        for b, n in labels:
            assert gcd(running, n) == 1
            running *= n
        rows.append((h, labels))
        hits = [b for b, n in labels if fmpz(int(n)).is_prime()]
        expected.append(hits)
        for k in range(5):
            planted = prod(n for b, n in labels[:k])
            assert locate(planted, h, labels) == bs[:k]
    print("Reduced bit range and hits by row", rows[0][1][0][1].bit_length(),
          rows[-1][1][-1][1].bit_length(), list(map(len, expected)))
    assert max(map(len, expected)) >= 3
    for width in (1, 2, 4, 8, 16, 32, 64):
        times = []
        for _ in range(3):
            start = process_time()
            answer = decide(rows, width)
            times.append(1000*(process_time()-start))
            assert answer == expected
        print("Width, median CPU ms", width, round(median(times), 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    reduced()
    prize()
    print("CPU seconds", round(process_time()-started, 3))
