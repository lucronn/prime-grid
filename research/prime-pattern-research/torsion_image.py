"""Recover sparse prime positions from one Dickson collision count, conditionally."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, exp, isqrt, log, log1p, prod
from random import Random
from time import perf_counter

from binary_rank import lucas_trace
from divisor_tags import one_or_two
from overlap_check import factor
from probe import HI, YEAR
from structure import primes_through
from summatory_price import DRAW, HALF, OPTIMUM, PRIMORIAL_BITS
from word_sigma import BLOCK, HIGH_BITS, LOW_BITS, PROOF, RATE, S, hit_lower


def mersenne(bits):
    q = 2**bits-1
    assert all(bits % d for d in range(2, isqrt(bits)+1))
    trace = 4
    for _ in range(bits-2):
        trace = (trace*trace-2) % q
    assert trace == 0
    return q


def pair_from_moments(total, product, size):
    disc = total*total-4*product
    if disc <= 0 or isqrt(disc)**2 != disc:
        return ()
    x = (total-isqrt(disc))//2
    y = total-x
    return (x, y) if 1 <= x < y <= size and x*y == product else ()


def decode_affine(value, size, base, step):
    """Read (base+step*i), or the product for two different indices."""
    if base+step <= value <= base+step*size and (value-base) % step == 0:
        return ((value-base)//step,)
    if value <= base*base:
        return ()
    total, residue = divmod(value-base*base, base*step)
    if residue % (step*step):
        return ()
    return pair_from_moments(total, residue//(step*step), size)


def decode_square(value, size, q):
    base = size*size
    if value > q//2:
        x = isqrt(q-value)
        if x*x == q-value and base < x <= base+size:
            return (x-base,)
        return ()
    if value > 0 and value % 2 == 0:
        pair = decode_affine(value//2, size, base, 1)
        if len(pair) == 2:
            return pair
    return ()


def shifted_variations(poly, point):
    """Descartes' count for the promised polynomial with distinct real roots."""
    shifted = poly.copy()
    for j in range(1, len(poly)):
        for i in range(1, len(poly)-j+1):
            shifted[i] += point*shifted[i-1]
    signs = [x > 0 for x in shifted if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def recover_roots(elementary, size):
    # For P(X+t) the number of positive roots counts original roots > t.
    poly = [(-1)**i*v for i, v in enumerate(elementary)]
    pending = [(0, size, len(poly)-1, 0)]
    roots = []
    while pending:
        low, high, above_low, above_high = pending.pop()
        count = above_low-above_high
        if not count:
            continue
        if count < 0 or count > high-low:
            return ()
        if high-low == 1:
            if sum(v*high**j for j, v in enumerate(reversed(poly))) != 0:
                return ()
            roots.append(high)
            continue
        mid = (low+high)//2
        above_mid = shifted_variations(poly, mid)
        pending.append((mid, high, above_mid, above_high))
        pending.append((low, mid, above_low, above_mid))
    return tuple(roots)


def count_support(ratio, q):
    bits = q.bit_length()
    exponent = bits if q == 2**bits-1 else q-1
    fermat = (pow(2, exponent, q*q)-1)//q
    digit = pow(ratio, exponent, q*q)-1
    if digit % q:
        return None
    return digit//q*pow(2*exponent-fermat, -1, q) % q


def decode_collision(count, product, start, step, q, size, capacity, width=1):
    """Recover one elementary symmetric coefficient per group of width digits."""
    radix = q**width
    modulus = q*radix**(capacity+1)
    if product % q == 0 or start % q != 1 or step % radix or step % (q*radix) == 0:
        return ()
    ratio = count*pow(product, -1, modulus) % modulus
    r = count_support(ratio, q)
    if r is None or not 1 <= r <= min(capacity, size):
        return ()
    numerator = ((q+1)*start-q*(q-1)) % modulus
    scale = (1 << r)*ratio % modulus
    residual = (pow(numerator, r, modulus)-scale*pow(start, r, modulus)) % modulus
    elementary = [1]
    for j in range(1, r+1):
        weight = (pow(numerator, r-j, modulus)*pow(q+1, j, modulus)
                  -scale*pow(start, r-j, modulus))*pow(step, j, modulus) % modulus
        power = q*radix**j
        if residual % power or weight % power or weight//power % q == 0:
            return ()
        value = -(residual//power)*pow(weight//power, -1, radix) % radix
        if not 1 <= value <= comb(r, j)*size**j:
            return ()
        elementary.append(value)
        residual = (residual+weight*value) % modulus
    if residual:
        return ()
    return recover_roots(elementary, size)


def synthetic(support, start, step, q, modulus):
    # Multiply local collision counts directly, without using the decoder's quotient.
    product = count = 37**3
    for i in support:
        p = start+step*i
        product = product*p % modulus
        count = count*(p+(q-1)//2*(p-q)) % modulus
    return count, product


def small_precision(q):
    size = OPTIMUM
    base = size*size
    assert 8*(base+size+1)**2 < q
    start = 1+2*q*base+12345*q*q
    step = 2*q+4321*q*q
    labels = [*range(1, 33), size-1, size]
    checks = 0
    for r in (1, 2):
        for hit in combinations(labels, r):
            tags = [base+i for i in hit]
            square = -tags[0]**2 if r == 1 else 2*prod(tags)
            assert decode_square(square % q, size, q) == hit
            for stride in (1, 2):
                image = prod(1+stride*x for x in tags) % q
                assert decode_affine(image, size, 1+stride*base, stride) == hit
            sigma = prod(-x for x in tags) % q
            if r == 1:
                assert q-sigma-base == hit[0]
            else:
                assert decode_affine(sigma, size, base, 1) == hit
            count, product = synthetic(hit, start, step, q, q**4)
            assert decode_collision(count, product, start, step, q, size, 2) == hit
            checks += 1
    print("107-bit short supports", checks)


def large_precision(q):
    rng = Random(20261217)
    size = BLOCK
    modulus = q**22
    start = 1+q*rng.randrange(q**21)
    step = q*rng.randrange(1, q**21)
    assert step % (q*q)
    for j in range(1, 21):
        assert comb(20, j)*size**j < q
    checks = 0
    elapsed = 0
    for r in (*range(21), 21, 107, 521):
        rows = [tuple(range(1, r+1)), tuple(range(size-r+1, size+1)),
                tuple(sorted(rng.sample(range(1, size+1), r)))]
        for row in rows:
            count, product = synthetic(row, start, step, q, modulus)
            assert count_support(count*pow(product, -1, q*q), q) == r
            before = perf_counter()
            proposal = decode_collision(count, product, start, step, q, size, 20)
            elapsed += perf_counter()-before
            assert proposal == (row if r <= 20 else ())
            checks += 1
    count, product = synthetic((2, size), start, step, q, modulus)
    for bad_count, bad_product in ((0, product), (count, q), (count+1, product),
                                   (count+q**21, product)):
        assert not decode_collision(bad_count, bad_product, start, step, q, size, 20)
    print("521-bit controls, decode seconds, bytes", checks, elapsed, (modulus.bit_length()+7)//8)


def complete_pairs():
    trial = primes_through(97)
    stats = Counter()
    for q in (7, 11, 13, 17, 19, 23, 31):
        values = [n for n in range(3, 98, 2) if n % q == 1]
        exponent = q.bit_length() if q+1 == 1 << q.bit_length() else q-1
        if (2*exponent-(pow(2, exponent, q*q)-1)//q) % q == 0:
            continue
        for a, b in combinations(values, 2):
            step = b-a
            if step % (q*q) == 0:
                continue
            product = a*b
            hist = Counter(lucas_trace(x, q, product) for x in range(product))
            count = sum(freq*freq for freq in hist.values())
            proposal = decode_collision(count, product, a-step, step, q, 2, 2)
            support = tuple(i for i, n in enumerate((a, b), 1) if n in trial)
            clean = all(p % q not in (1, q-1) for n in (a, b) if n not in trial
                        for p, _ in factor(n, trial))
            if clean:
                assert proposal == support
                stats[len(support)] += 1
            else:
                stats["contaminated"] += 1
            stats["entries"] += product
    print("full product census", dict(stats))


def price(bits, h, capacity):
    q = 2**bits-1
    setup_bits = 2*bits if capacity == 2 else bits+25
    free = LOW_BITS-S-PRIMORIAL_BITS-setup_bits-1
    assert free > HALF+128
    assert LOW_BITS+2 < 3*S-2
    upper = RATE*HIGH_BITS/LOW_BITS*q/(q-1)
    if capacity == 2:
        success = one_or_two(h, upper=upper, offset_bits=bits)
    else:
        # The older upper rate with a 64-bit conductor majorizes this 521-bit one.
        overflow = comb(h, 20)*upper**20/comb(21, 20)
        success = hit_lower(h)-overflow
        print("over 20 hits upper", float(overflow))
    # More than 1024 spare bits in the free-slab bound.
    risk = 2*h*((1+HALF*HI)/(q-1)+F(1, 2**min(free-HALF, 1024)))
    assert success-risk-DRAW > F(1, 2)
    print("q bits, h, free bits, risk, modeled after risk", bits, h, free,
          float(risk), float(success-risk-DRAW))
    for width in (0, .25, .5, 1):
        chance = 0
        for sign in (1, -1):
            p = float(RATE)*(1+sign*width)
            chance += sum(comb(h, i)*p**i*exp((h-i)*log1p(-p))
                          for i in range(1, capacity+1))/2
        print("mixture half width, after losses", width, chance-float(risk+DRAW))
    for multiple in (1, 2, 3):
        room = (YEAR-76)*86400-F(BLOCK, 1000)-2*multiple*PROOF
        retry = room-multiple*PROOF
        print("relative proof cost, days, seconds/position, retry days/query",
              multiple, float(room/86400), float(room/h), float(retry/172800) if retry > 0 else None)
    median = ceil(log(.5)/log1p(-float(RATE)))
    print("index bytes, direct trials, years with replay", (HIGH_BITS*h+7)//8,
          median, float((median+1)*PROOF/(YEAR*86400)))


if __name__ == "__main__":
    complete_pairs()
    small_precision(mersenne(107))
    large_precision(mersenne(521))
    price(107, OPTIMUM, 2)
    price(521, BLOCK, 20)
