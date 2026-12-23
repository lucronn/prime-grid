"""One arithmetic progression of thin norm multipliers and two strike classes."""
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz

from grid_eisenstein_150m import remainders
from grid_eisenstein_slice import prime_range
from grid_order_new_theta36_thinpair import LENGTH, N, multiplier, steps, wheel
from grid_order_new_theta36_thinyield import SCALE, enclose, extend
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


COUNT = 2*LENGTH
BASE = 2*COUNT
E = 104_318_760
CUTOFF = 1 << 20


def b(i):
    return 1 + 2*BASE*i


def reference(count, primes):
    """Moments for two uniformly chosen distinct strike classes per prime."""
    single = different = (SCALE, SCALE)
    correction = 0
    for p in primes:
        assert p*p > count and p > 3
        single = extend(single, p-2, p)
        different = extend(different, (p-2)*(p-3), p*(p-1))
        # A pair can coincide modulo at most one of these primes.
        k = (count-1)//p
        correction += SCALE*k*(2*count-p*(k+1))//(p-3)
    mean = count*enclose(single)
    extra = enclose((correction, correction+len(primes)))
    variance = mean+enclose(different)*(count*(count-1)+2*extra)-mean**2
    return mean, variance


def roots(p, q):
    """Return both i modulo p for which p divides 1+12q²(1+2Bi)²."""
    base = 2
    while True:
        omega = pow(base, (p-1)//3, p)
        if omega != 1:
            break
        base += 1
    # (2 omega + 1)² = -3. Solve 6 q b = ±(2 omega+1).
    a = 2*omega+1
    c = 6*q % p
    inverse = pow(2*BASE*c, -1, p)
    return ((a-c)*inverse % p, (-a-c)*inverse % p)


def decode(word, count):
    """The word is the exact sum of b(i)², after reducing the product."""
    total, number = divmod(word, 4*BASE)
    if number == 0:
        return [] if word == 0 else None
    if number > 2:
        return None
    squares, indices = divmod(total, BASE)
    if number == 1:
        result = [indices]
    else:
        delta = 2*squares-indices**2
        if delta <= 0:
            return None
        gap = isqrt(delta)
        result = [(indices-gap)//2, (indices+gap)//2]
    if not 0 <= result[0] <= result[-1] < count or len(set(result)) != number:
        return None
    return result if sum(b(i)**2 for i in result) == word else None


def checks():
    survivors = [sum(i % 5 not in left and i % 7 not in right for i in range(23))
                 for left in combinations(range(5), 2) for right in combinations(range(7), 2)]
    mean, variance = reference(23, [5, 7])
    assert (mean*len(survivors)).contains(sum(survivors))
    assert ((variance+mean**2)*len(survivors)).contains(sum(x*x for x in survivors))
    rng = Random(2310)
    for indices in [[], [0], [COUNT-1], [COUNT-2, COUNT-1], [0, COUNT-1]]:
        assert decode(sum(b(i)**2 for i in indices), COUNT) == indices
    for trial in range(1000):
        indices = sorted(rng.sample(range(COUNT), trial % 5))
        word = sum(b(i)**2 for i in indices)
        assert decode(word, COUNT) == (indices if len(indices) <= 2 else None)
    hits = 0
    for exponent in range(61, 77):
        q = 3**exponent*wheel(31)
        h = 12*q*q
        labels = [1+h*b(i)**2 for i in range(24)]
        assert max(labels) < 3**(4*exponent) and len(labels)*b(len(labels)-1)**2 < h
        primes = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
        hits += len(primes)
        modulus = prod(labels)
        common = pow(5, 4*q*q, modulus)
        selected = []
        for i, n in enumerate(labels):
            z = pow(common, b(i)**2, n)
            if (z*z+z+1) % n == 0:
                selected.append(i)
        assert selected == primes
        word = ((prod(labels[i] for i in selected)-1)//h) % h
        assert word == sum(b(i)**2 for i in primes)
        assert decode(word, len(labels)) == (primes if len(primes) <= 2 else None)
        for p in prime_range(32, 512):
            struck = [i for i, n in enumerate(labels) if n % p == 0]
            roots_p = roots(p, q % p) if p % 3 == 1 else ()
            assert struck == [i for i in range(len(labels)) if i % p in roots_p]
    assert hits > 0
    print("Reduced labels and primes", 16*24, hits)


def prize():
    r = wheel(CUTOFF)
    log_h = arb(12).log()+2*(E*arb(3).log()+arb(r).log())
    top = log_h+2*arb(b(COUNT-1)).log()+arb(2)**-100
    assert N*arb(2).log() < log_h < top < 4*E*arb(3).log()
    assert b(COUNT-1)**2 < 2**106 and COUNT*b(COUNT-1)**2 < 3**84
    assert 2*BASE % 30 == 0
    print("Decimal log endpoints", (log_h/arb(10).log()).str(16), (top/arb(10).log()).str(16))
    # Use the original 56-bit family as a comparison on a short prefix.
    values = steps(35)
    original = [multiplier(i, 45_000_019, values) for i in range(1024)]
    original_hits = set()
    original_moduli = []
    tested_primes = [p for p in small_primes(1 << 24) if p > CUTOFF and p % 3 == 1]
    split_check = iter(tested_primes)
    live = bytearray([1])*COUNT
    total = strikes = 0
    for depth in range(21, 25):
        for low in range((1 << (depth-1))+1, (1 << depth)+1, CUTOFF):
            split = np.array([p for p in prime_range(low, low+CUTOFF-1) if p % 3 == 1],
                             dtype=np.uint32)
            residues = remainders(split, mpz(r))
            assert split.tolist() == [next(split_check) for _ in split]
            squares = remainder_tree(split, fmpz(r)**2)
            assert np.array_equal(residues.astype(np.int64)**2 % split, squares)
            for p, residue in zip(split.tolist(), residues.tolist(), strict=True):
                q = pow(3, E, p)*residue % p
                first, second = roots(p, q)
                assert first != second
                if total % 1009 == 0:
                    assert residue == r % p and fmpz(p).is_prime()
                for i in (first, second):
                    assert (1+12*(q*(b(i) % p))**2) % p == 0
                    size = (COUNT-1-i)//p+1
                    live[i::p] = bytes(size)
                    strikes += size
                if total < 4096:
                    original_moduli.append(p)
                    targets = (b(first) % p, b(second) % p)
                    for i, value in enumerate(original):
                        if value % p in targets:
                            assert (1+12*((r % p)*pow(3, E, p)*(value % p))**2) % p == 0
                            original_hits.add(i)
                total += 1
        print("Limit, split primes, strikes, removed, remaining", 1 << depth, total,
              strikes, live.count(0), live.count(1))
    assert next(split_check, None) is None
    mean, variance = reference(COUNT, tested_primes)
    deviation = (live.count(1)-mean)/variance.sqrt()
    print("Uniform two-class reference, mean survivors, SD, standardized difference",
          mean.str(14), variance.sqrt().str(12), deviation.str(10))
    modulus = mpz(prod(original_moduli))
    h = 12*mpz(r)**2*pow(mpz(9), E, modulus) % modulus
    direct = {i for i, value in enumerate(original) if gcd(1+h*value**2, modulus) != 1}
    assert direct == original_hits == {206, 214, 662, 667, 686, 969}
    assert total == 497_771 and strikes == 8_198_268 and live.count(1) == 37_505_211
    print("Original prefix and final trial prime, excluded indices", len(original),
          original_moduli[-1], sorted(original_hits))
    print("SHA-256 of one byte per position, one survives", sha256(live).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    checks()
    prize()
    print("CPU seconds", round(process_time()-started, 3))
