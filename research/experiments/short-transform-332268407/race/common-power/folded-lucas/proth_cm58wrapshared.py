"""Common carry products for arbitrary cutoffs 2^b and batched GCD extraction."""

from hashlib import sha256
from math import comb, gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from proth_cm58wrapfirst import J, M


def steps(b):
    """Successive upper indices 2^(b-r), lower indices 2^(b-s)."""
    assert b >= 1
    r = 0
    while 2*r < b:
        s = max(1, 2*r)
        yield r, s
        r = s


def cover(b):
    terms = [fmpz.bin_uiui(1 << (b-r), 1 << (b-s)) for r, s in steps(b)]
    value = prod(reversed(terms))
    shift = list(steps(b))[-1][1]
    assert (value & -value) == 1 << shift
    return value >> shift


def carries(limit, d, r, s):
    high, low = limit >> r, limit >> s
    return high//d-low//d-(high-low)//d


def controls():
    checked = 0
    for b in range(1, 17):
        limit = 1 << b
        schedule = list(steps(b))
        for d in range(3, limit, 2):
            q = limit//d
            place = (q & -q).bit_length()-1
            hit = next((j for j, (r, s) in enumerate(schedule) if carries(limit, d, r, s)), None)
            assert hit is not None
            r, s = schedule[hit]
            assert r <= place < s
            checked += 1
        # Independent direct factorial ratio by cancellation for small powers.
        if b <= 12:
            assert int(cover(b)) << schedule[-1][1] == prod(
                comb(limit >> r, limit >> s) for r, s in schedule)
    print("Checks of the first carrying term", checked)

    # Products of exact prime powers can be compared without factoring the cover.
    for b in (12, 16, 18, 20):
        f = cover(b)
        q = fmpz.primorial_ui(1 << b)//2
        lcm = q
        for j in range(2, b+1):
            small = int(fmpz(1 << b).root(j))
            lcm *= fmpz.primorial_ui(small)//2
        assert not f % lcm
        rest = f
        while rest > 1:
            common = rest.gcd(q)
            assert common > 1
            rest //= common
        print("Odd LCM, cover bit lengths", b, lcm.bit_length(), f.bit_length())


def multiplier(i):
    return 29*(3073+6*i)**2


def pooled(value, exponent, multipliers):
    """Recover every individual GCD after reducing the common integer just once."""
    x = pow(fmpz(2), exponent, value)
    aggregate = fmpz(1)
    for a in multipliers:
        aggregate = aggregate*(1+x*a) % value
    common = value.gcd(aggregate)
    y = x % common
    return [int(common.gcd(1+a*y)) for a in multipliers], common.bit_length()


def proof_controls():
    examples = primes = 0
    for b in range(6, 15):
        value = cover(b)
        # Odd inputs above the cutoff and strictly below its square.
        power = b-2
        coeffs = list(range(5, min(512, 1 << (b+2)), 2))
        result, _ = pooled(value, power, coeffs)
        for a, g in zip(coeffs, result, strict=True):
            n = 1+(a << power)
            assert (1 << b) < n < (1 << (2*b))
            expected = bool(fmpz(n).is_prime())
            assert (g == 1) == expected
            assert g == gcd(n, int(value))
            examples += 1
            primes += expected
    print("Whole decisions, primes", examples, primes)


def two_groups():
    """Smaller quadratic lists, including overlaps of prime factors between labels."""
    length = 64
    start = 13
    bound = start+3*(2*length-3)
    extra = comb(bound, bound//2)*comb(bound//2, 2*length)
    assert all(extra % p == 0 for p in range(length+1, bound+1) if fmpz(p).is_prime())
    totals = primes = shared = 0
    for m in range(1, 4):
        labels = [1+29*(start+6*i)**2*2**m for i in range(length)]
        bottom = m+11
        assert min(labels) > 2**bottom and max(labels) < 2**(bottom+12)
        for b in (bottom, bottom+6):
            group = []
            seen = set()
            for n in labels:
                if not 2**b < n < 2**(b+6):
                    continue
                factors = {int(p) for p, _ in fmpz(n).factor()}
                if min(factors) <= length or (len(factors) == 1 and n not in factors):
                    continue
                shared += len(seen & factors)
                seen.update(factors)
                group.append(n)
            expected = [n for n in group if fmpz(n).is_prime()]
            product = fmpz(prod(group))
            c = cover(b) % product
            assert product//product.gcd(c*c) == prod(expected)
            assert product//product.gcd(c*extra) == prod(expected)
            totals += len(group)
            primes += len(expected)
    assert shared > 0
    print("Two groups, total inputs, prime inputs, shared factors", totals, primes, shared)

    # Two distinct Proth labels above 2^17. The common prime needs one extra copy.
    labels = [1+(a << 13) for a in (575, 2909)]
    product = fmpz(prod(labels))
    c = cover(17)
    assert gcd(*labels) == 389 and product//product.gcd(c) == 389
    assert product.gcd(c*c) == product


def prime_control(b, indices):
    """Independent prime sieve, checking the original sparse numbers by vector powering."""
    limit = 1 << b
    sieve = bytearray([1])*limit
    for p in range(3, 1 << ((b+1)//2), 2):
        if sieve[p]:
            sieve[p*p::p] = bytes(len(range(p*p, limit, p)))
    ps = np.flatnonzero(np.frombuffer(sieve, dtype=np.uint8)[3::2]).astype(np.uint64)*2+3
    z = np.full(ps.shape, 2, dtype=np.uint64)
    for bit in bin(M)[3:]:
        z = (z*z << int(bit)) % ps
    hits = []
    for i in indices:
        a = multiplier(i)
        divisors = ps[(1+z*(a % ps)) % ps == 0]
        hits.append([int(p) for p in divisors])
    return hits


def experiment(b, indices):
    start = process_time()
    value = cover(b)
    built = process_time()
    coeffs = [multiplier(i) for i in indices]
    result, size = pooled(value, M, coeffs)
    done = process_time()

    x = pow(fmpz(2), M, value)
    individual = [int(value.gcd(1+x*a)) for a in coeffs]
    direct = process_time()
    assert individual == result
    hits = prime_control(b, indices)
    for g, divisors in zip(result, hits, strict=True):
        for p in divisors:
            assert g % p == 0
            while g % p == 0:
                g //= p
        assert g == 1
    print("Bits, indices, cover width, pooled GCD width, hits, incidences", b,
          len(indices), value.bit_length(), size, sum(bool(d) for d in hits), sum(map(len, hits)))
    print("First eight GCDs", result[:8])
    raw = "".join(f"{i} {g}\n" for i, g in zip(indices, result, strict=True))
    print("GCD SHA-256", sha256(raw.encode()).hexdigest())
    print("Build, pooled, direct, independent sieve CPU",
          built-start, done-built, direct-done, process_time()-direct, flush=True)


def size_bound():
    assert len(list(steps(J))) == 28
    assert 2*J == M+63 and multiplier((1 << 26)-1) < 1 << 63
    total = arb(0)
    for r, s in steps(J):
        if r >= 64:
            # Bound all the remaining entropy terms by a geometric series.
            total += arb(2)**(1-r)
            break
        x = arb(2)**(r-s)
        total -= (x*x.log()+(1-x)*(1-x).log())/arb(2).log()/2**r
    print("Upper width factor", total.str(16))
    assert total < arb("1.725")
    print("Schedule size and final indices", len(list(steps(J))), list(steps(J))[-1])
    print("Two cutoffs for full composite divisibility", [
        (b, len(list(steps(b))), list(steps(b))[-1]) for b in [M+11, M+37]])


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 224
    start = process_time()
    size_bound()
    controls()
    proof_controls()
    two_groups()
    experiment(18, range(128))
    experiment(20, [*range(8), 10_988_687, 58_853_637])
    print("Total CPU", process_time()-start)
