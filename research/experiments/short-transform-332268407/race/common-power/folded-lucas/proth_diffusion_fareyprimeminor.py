"""Prime diagonals in binary sections of the combined parity series."""

from collections import defaultdict
from itertools import combinations
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_fareyternary import support


def bounds():
    # Use logarithms and bit counts. Never instantiate the endpoints.
    exponent = 332_192_807
    log_x = exponent*arb(2).log()
    log_low = log_x+(arb(3)/4).log()
    step = 192*29*4**10
    totient = (1 << 26)*28
    assert step == 87*(1 << 26)
    assert (1+8*29*4**10) % 24 == 17
    assert gcd(step, 1+8*29*4**10) == 1
    assert log_low > 99_999_999*arb(10).log() and log_x < 100_000_000*arb(10).log()
    assert log_low > arb("0.03")*arb(step).sqrt()*arb(step).log()**3
    mass = arb(1)/4-arb(totient)/160*(1/log_x+3/(4*log_low))
    assert mass > arb(1)/8
    assert totient*log_x < 1 << 59
    print("BMOR threshold and lower log", (arb("0.03")*arb(step).sqrt()*arb(step).log()**3).str(12),
          log_low.str(12), "relative weighted mass", mass.str(12))
    # Each prime power contribution to the central binomial has size at most 2^28.
    assert (1 << 28)-29 > 28*(5_900_000+3)
    for power, t in ((1, 5_900_000), (2, 2_950_000)):
        mod_bits = 28*power*t
        assert mod_bits+2 <= (exponent-3)//2
        assert t*(t+1)*87 < (1 << 52)
        print("Coordinate precision, product bits at most, rank exceeds two to",
              power, mod_bits, t-111)


def pick(words):
    buckets = defaultdict(list)
    for word in range(1 << words):
        checksum = sum(j for j in range(words) if (word >> j) & 1)
        buckets[word.bit_count(), checksum % words].append(word)
    largest = max(buckets.values(), key=len)
    for a, b in combinations(largest, 2):
        assert (a & ~b).bit_count() >= 2 and (b & ~a).bit_count() >= 2
    return largest


def columns(primes, power):
    """CRT weights for row bit 1 and column bit 1. Bit 0 uses residue zero."""
    modulus = prod(p**power for p in primes)
    units = []
    for p in primes:
        m = p**power
        other = modulus//m
        base = other*pow(other, -1, m)
        units.append((base*((p-1)*pow(8, -1, m)) % modulus, base % modulus))
    return modulus, units


def align(a, modulus, target, step):
    return a+modulus*((target-a)*pow(modulus, -1, step) % step)


def plant(primes, power, width, root):
    modulus, units = columns(primes, power)
    step = 24*root
    rows = []
    cols = []
    for word in range(1 << len(primes)):
        low = sum(v for j, (v, _) in enumerate(units) if word & (1 << j)) % modulus
        high = sum(v for j, (_, v) in enumerate(units) if word & (1 << j)) % modulus
        low = align(low, modulus, root, step)
        high = align(high, modulus, 0, step//gcd(step, width))
        high += 3*width//4-3*width//4 % (modulus*step)
        if high < 3*width//4:
            high += modulus*step
        while low < width and not fmpz(1+8*(low+width*high)).is_prime():
            low += modulus*step
        assert 0 <= low < width and 3*width//4 <= high < width
        rows.append(low)
        cols.append(high)
    checked = 0
    for i, low in enumerate(rows):
        for j, high in enumerate(cols):
            index = low+width*high
            assert index % step == root
            n = 1+8*index
            for bit, p in enumerate(primes):
                if (i & ~j) & (1 << bit):
                    assert n % p**power == p % p**power
                    checked += 1
    code = pick(len(primes))
    print("Precision, diagonal primes, oriented divisibilities, code size", power, len(rows), checked, len(code))


def local_control():
    # Enumerate the local distribution by independently listing the allowed triples.
    for p, e in ((5, 1), (5, 2), (7, 1), (7, 2)):
        m = p**e
        pairs = {(r, h) for r in range(m) for h in range(m) if (1+8*(r+128*h)) % p}
        counts = {key: 0 for key in pairs}
        for r, h in pairs:
            other = ((p-1)*pow(8, -1, m)-128*h) % m
            assert (1+8*(other+128*h)) % m == p % m and other != r
            for j in range(m):
                if (other, j) in pairs:
                    counts[other, j] += 1
        assert set(counts.values()) == {m-m//p}
        print("Local pairs checked", p, e, len(pairs))


def actual_products():
    # Build an identity minor in both exact products at small indices.
    from flint import nmod_poly
    bound = (1 << 18)-1
    def polynomial(positions):
        coeff = [0]*(bound+1)
        for i in positions:
            coeff[i] = 1
        return nmod_poly(coeff, 2)
    tri, sq, odd, even = map(polynomial, support(bound))
    a, b = tri*sq, odd*even
    # Search explicitly for witness entries using small-prime divisibility.
    width = 512
    coords = {(r, h): [] for r in range(5) for h in range(5)}
    for k in range(3*(bound+1)//4+2, bound+1, 3):
        # Start at the next index with residue 2 modulo three.
        assert k % 3 == 2
        n = 1+8*k
        if fmpz(n).is_prime():
            h, r = divmod(k, width)
            if h % 3 == 0:
                coords[r % 5, h % 5].append((r, h))
    for (r, h), cell in coords.items():
        if not cell:
            continue
        for (r2, h2), other in coords.items():
            if not other or r == r2 or h == h2:
                continue
            if (1+8*(r2+width*h)) % 5:
                continue
            low1, high1 = cell[0]
            low2, high2 = other[0]
            indices = [low1+width*high1, low2+width*high2, low2+width*high1]
            if (1+8*indices[2]) % 25 == 0:
                continue
            for k, want in zip(indices, (1, 1, 0), strict=True):
                n = 1+8*k
                assert k % 3 == 2
                assert int(a[k]) == int(b[k]) == int(fmpz(n).is_prime()) == want
            print("Direct product triangular control", indices)
            return
    raise AssertionError("No minor")


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    local_control()
    actual_products()
    for e in (1, 2):
        plant((5, 7, 11, 13, 17, 19, 23, 31), e, 1 << 104, 29*4**10)
    print("Internal CPU", process_time()-start)
