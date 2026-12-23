"""Two complete finite populations at the signed byte width."""

from fractions import Fraction
from hashlib import sha256
from math import comb, fsum, gcd, isqrt, log, prod
from time import process_time

from flint import ctx, fmpz

import quadratic_line_radius_density as density
from structure import primes_through


WIDTH = 27_962
PERIOD = 255
SIEVE = 65_536
FIRST = -WIDTH // 2
SIGNED = range(FIRST, FIRST + WIDTH)
ORDER = tuple((abs(1 + 4*i) - 1)//2 for i in SIGNED)


def same_class_pairs(bits):
    return sum(comb(sum(bits[j::PERIOD]), 2) for j in range(PERIOD))


def census(a, cutoff):
    started = process_time()
    primes = primes_through(SIEVE)
    primorial = prod(primes)
    split = [q for q in primes if q % 8 in (1, 7)]
    wheel = prod(q for q in split if q <= cutoff)
    constant = density.local_constant(split)
    k = (a - 1)//2
    x = 1 << a
    m = x - 1
    assert gcd(m, wheel) == 1 and not fmpz(m).is_prime()
    bits = k - wheel.bit_length() - 40
    assert bits == 2
    u0 = (isqrt(x // (2*WIDTH*wheel)**2) + 1) | 1
    last = u0 + 2 * ((1 << bits) - 1)
    assert (last - u0)*WIDTH < u0
    merged = []
    roots = []
    for q in split:
        if q <= cutoff:
            continue
        if m % q == 0:
            merged.append(q)
            continue
        divisor = pow(2, k, q) * wheel * int(fmpz(2).sqrtmod(q))
        root = m * pow(divisor, -1, q) % q
        assert (m*m - x * (wheel * root)**2) % q == 0
        roots.append((q, root))
    checks = {ORDER[i-FIRST] for i in (FIRST, FIRST+1, -255, -1, 0, 255,
                                       SIGNED[-2], SIGNED[-1])}
    checks.update((q-1)//2 for q in merged if q < 2*WIDTH)
    print("a, B, wheel, u0, last, C_Z, merged", a, cutoff, wheel, u0, last,
          constant, merged)
    survival_hash, prime_hash = sha256(), sha256()
    exposures, counts = [], []
    survivors = checked_alive = checked_prime = pairs = 0
    permutation_mean = Fraction(0)
    base = fmpz(2)
    setup = process_time() - started
    generation = sieving = testing = checking = 0.0
    for u in range(u0, last + 1, 2):
        begin = process_time()
        step = x * (wheel*u)**2
        assert step*(4*WIDTH-1)**2 < 4*m*m < step*(4*WIDTH)**2
        labels = [m*m - step*t*t for t in range(1, 2*WIDTH, 2)]
        assert labels[-1] > SIEVE
        generated = process_time()
        mask = density.sieve_mask(u, roots)
        for q in merged:
            if u % q == 0:
                mask = bytearray(WIDTH)
                break
            for j in range((q-1)//2, WIDTH, q):
                mask[j] = 0
        sieved = process_time()
        prime = bytearray(WIDTH)
        for j, keep in enumerate(mask):
            if keep:
                value = labels[j]
                prime[j] = pow(base, (value-1)//4, fmpz(value)) == value-1
        tested = process_time()
        for j in checks:
            t = 2*j + 1
            value = 1 + x * (x - 2 - (wheel*u*t)**2)
            assert value == labels[j]
            assert (gcd(value, primorial) == 1) == mask[j]
            assert (pow(2, (value-1)//4, value) == value-1) == prime[j]
            assert bool(fmpz(value).is_prime()) == prime[j]
            checked_alive += mask[j]
            checked_prime += prime[j]
        checking += process_time() - tested
        generation += generated - begin
        sieving += sieved - generated
        testing += tested - sieved
        signed_mask = bytes(mask[j] for j in ORDER)
        signed_prime = bytes(prime[j] for j in ORDER)
        survival_hash.update(signed_mask)
        prime_hash.update(signed_prime)
        kept, hits = sum(signed_mask), sum(signed_prime)
        survivors += kept
        exposure = constant * fsum(1/log(v) for v, bit in zip(labels, mask) if bit)
        counts.append(hits)
        exposures.append(exposure)
        pairs += same_class_pairs(signed_prime)
        if kept > 1:
            permutation_mean += Fraction(comb(hits, 2)*same_class_pairs(signed_mask),
                                         comb(kept, 2))
        print("u, survivors, primes, E_Z, ratio", u, kept, hits, exposure,
              hits/exposure if exposure else None)
    total = sum(counts)
    exposure = fsum(exposures)
    deleted = [(total-c)/(exposure-e) for c, e in zip(counts, exposures)]
    print("survivors, primes, E_Z, ratio, below", survivors, total, exposure,
          total/exposure, total/exposure < density.FLOOR)
    print("delete-one range, pairs, permutation mean", min(deleted), max(deleted),
          pairs, float(permutation_mean))
    print("checks, survived, prime", len(counts)*len(checks), checked_alive, checked_prime)
    print("survival", survival_hash.hexdigest())
    print("prime", prime_hash.hexdigest())
    print("setup, generation, sieve, proof, checks, all CPU", setup, generation,
          sieving, testing, checking, process_time()-started)


if __name__ == "__main__":
    ctx.threads = 1
    density.WIDTH = WIDTH
    assert sorted(ORDER) == list(range(WIDTH))
    sizes = [len(SIGNED[j::PERIOD]) for j in range(PERIOD)]
    assert sizes.count(110) == 167 and sizes.count(109) == 88
    for exponent, bound in ((109, 23), (119, 31)):
        census(exponent, bound)
