"""Certificate for the two-adic valuation of each quadratic candidate's totient."""

from functools import cache
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

M = 332_192_807
RATIO = 6460
SCALE = 256
BITS = 32
SMALL = [p for p in range(3, 258, 2) if fmpz(p).is_prime()]


def blocks():
    """All potential exponents violating b <= RATIO log2(a), for odd 1 < a < 256."""
    for a in range(3, 256, 2):
        low = (a**SCALE).bit_length()-1
        high = low+1
        first = RATIO*low//SCALE+1
        last = 65+isqrt(M*high//SCALE)
        if first <= last:
            yield a, high, first, last


@cache
def table(q):
    power = 1
    orbit = []
    while True:
        orbit.append(power)
        power = power*2 % q
        if power == 1:
            break
    accepted = set(range(1, q))
    if q == 29:
        accepted = {x*x % q for x in accepted}
    return orbit, accepted


def sieve(a, first, last):
    """Filter exponent progressions by small primes and the splitting condition at 29."""
    mask = bytearray([1])*(last-first+1)
    for q in SMALL:
        orbit, accepted = table(q)
        period = len(orbit)
        for r, power in enumerate(orbit):
            if (a*power+1) % q not in accepted:
                start = (r-first) % period
                mask[start::period] = bytes(len(range(start, len(mask), period)))
    return [first+j for j, bit in enumerate(mask) if bit]


def separation(a, b, high, powers):
    """Lower bound on 2^BITS times the distance of a^q 2^-r / (1+1/(a2^b)) to Z."""
    q, r = divmod(M, b)
    width = 1 << BITS
    j = 0
    folded = 0
    while (q-j)*high > (r+b*j-BITS)*SCALE:
        t = q-j
        assert t > 0
        if t not in powers:
            powers[t] = fmpz(a)**t
        shift = r+b*j-BITS
        chunk = powers[t] >> shift if shift >= 0 else powers[t] << -shift
        folded += (-1)**j*int(chunk & (width-1))
        j += 1
    folded %= width
    return min(folded, width-folded)-j-1, j


def independent(a, first, last, remaining):
    """Check all survivors with integer division, rebuilding the sieve by gcd."""
    small = prod(SMALL)
    chosen = []
    for b in range(first, last+1):
        residue = (1+a*pow(2, b, small)) % small
        if gcd(residue, small) == 1 and pow(residue, 14, 29) == 1:
            chosen.append(b)
    assert chosen == list(remaining)
    for b in chosen:
        q, r = divmod(M, b)
        p = (fmpz(a) << b)+1
        value = (fmpz(a)**(q+1) << (b-r)) % p
        distance = min(value, p-value)
        assert distance > 1 << 63
        assert (distance << BITS) >= p*remaining[b]


def certify():
    assert M == 31*10_715_897 and all(M % t for t in range(2, 31))
    assert 2**28 < 29*3073**2 < 29*(3073+6*(2**26-1))**2 < 2**63 < 29**31
    assert (RATIO*8-65)**2 > M*8
    assert (2**32+1) % 641 == (2**64+1) % 274177 == 0
    start = process_time()
    verification = 0.
    total = passed = terms = largest = 0
    best = (1 << BITS,)
    for a, high, first, last in blocks():
        powers = {}
        remaining = {}
        total += last-first+1
        assert first >= 10220
        for b in sieve(a, first, last):
            lower, j = separation(a, b, high, powers)
            assert lower > 0 and b > 63+BITS
            remaining[b] = lower
            best = min(best, (lower, a, b, j))
            largest = max(largest, j)
            terms += j
        passed += len(remaining)
        stop = process_time()
        independent(a, first, last, remaining)
        verification += process_time()-stop
    print("Potential, after sieve, terms, maximum, minimum separation", total, passed,
          terms, largest, best)
    assert (total, passed, terms, largest) == (501801, 50188, 62632, 6)
    assert best == (112019, 109, 47426, 1)
    assert M+63 < 2**29
    assert (RATIO+1)*51415+31 < M+28-29
    assert 51415-63+1 == 51353
    print("Certificate and independent CPU seconds", process_time()-start-verification, verification)


if __name__ == "__main__":
    ctx.threads = 1
    certify()
