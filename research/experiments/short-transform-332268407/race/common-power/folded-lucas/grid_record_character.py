"""Check two exact signed sums, a hexagonal theta cube, and prime-position decoding."""
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly
import numpy as np

from grid_record_linear import S, SIZE
from grid_record_pixels import (
    BITS, LAST, LIMIT, RECORD, SCREEN, coefficients, extra_factors, multiplier,
)
from grid_strip_holdout import small_primes

BASE = 23_201
PRECISION = 60_000


def chi3(n):
    return (0, 1, -1)[n % 3]


def chi12(n):
    return chi3(n) * (0, 1, 0, -1)[n % 4]


def theta_cube():
    """Count ordered triples of hexagonal-lattice vectors, with exact convolution."""
    half = isqrt(2*PRECISION)
    unary = [0]*PRECISION
    for x in range(-half, half+1):
        for y in range(-half, half+1):
            norm = x*x+x*y+y*y
            if norm < PRECISION:
                unary[norm] += 1
    counts = (fmpz_poly(unary)**3).truncate(PRECISION)
    first = [0]*PRECISION
    reversed_sum = [0]*PRECISION
    for d in range(1, PRECISION):
        for n in range(d, PRECISION, d):
            first[n] += chi3(d)*d*d
            reversed_sum[n] += chi3(n//d)*d*d
    assert counts[0] == 1
    assert all(counts[n] == 27*reversed_sum[n]-9*first[n] for n in range(1, PRECISION))
    assert all(counts[n] == -36*first[n] for n in range(2, PRECISION, 3))
    print("Hexagonal cube matched through", PRECISION-1)


def divisors(factors):
    result = [1]
    for q, power in factors:
        result = [d*q**i for d in result for i in range(power+1)]
    return result


def count_pair(modulus, b):
    """Scaled controls only. Evaluate via all divisors and check independent local products."""
    assert modulus >= 1 << 21 and (4*b)**2 < modulus
    n = 1+b*modulus**2
    assert n % 24 == 17
    prime = bool(fmpz(n).is_prime())
    factors = [(int(q), e) for q, e in fmpz(n).factor()]
    ds = divisors(factors)
    sums = []
    for chi, degree, scale in ((chi12, 1, -12), (chi3, 2, -36)):
        total = sum(chi(d)*d**degree for d in ds)
        product = prod(sum((chi(q)*q**degree)**i for i in range(e+1)) for q, e in factors)
        assert total == product
        assert (total % modulus == 0) == prime
        if prime:
            assert total == 1-n**degree
            assert total % (modulus**2) == 0 and total % (modulus**3)
        sums.append(scale*total)
    return prime, max(e for _, e in factors), sums


def decode(counts, modulus, precision):
    """Read the prime positions from a product with one formal linear term."""
    width = (len(counts)+modulus.bit_length()-2)//(modulus.bit_length()-1)
    base = modulus**width
    ring = base**precision
    constant, linear = 1, 0
    for j, count in enumerate(counts):
        factor = (pow(count, width, ring)+base) % ring
        linear = (linear*factor + constant*(base << j)) % ring
        constant = constant*factor % ring
    if not constant:
        return None
    power = 0
    while constant % base == 0:
        assert linear % base == 0
        constant //= base
        linear //= base
        power += 1
    word = linear*pow(constant, -1, base) % base
    assert word.bit_count() == power
    return word


def reciprocals(values, prime):
    """Exact int64 batched inverses for the small controls."""
    assert prime < 1 << 30
    result = np.ones_like(values)
    for bit in bin(prime-2)[2:]:
        result = result*result % prime
        if bit == "1":
            result = result*values % prime
    assert np.all(values*result % prime == 1)
    return result


def shared_lambert():
    """Find every contributing divisor pair by lifting inverse residues once per row."""
    p = 2_097_211
    assert p % 4 == 3 and fmpz(p).is_prime()
    bound = isqrt(p)//4
    maximum = isqrt(1+p*p*bound)
    assert maximum < p*p and bound < p
    counts = [0]*(bound+1)
    started = process_time()
    visited = 0
    # For each d=aP+r, the inverse modulo P² is u+wP. Only d coprime to 6P
    # can contribute. The initial possible B at d is (d*(u+wP)-1)/P².
    step = 1 << 16
    for first in range(1, p, step):
        r = np.arange(first, min(first+step, p), dtype=np.int64)
        u = reciprocals(r, p)
        carry = (r*u-1)//p
        high = -carry*u % p
        slope = u*u % p
        for a in range(maximum//p+1):
            d = a*p+r
            b0 = (carry+d*high)//p
            for i in np.flatnonzero((b0 <= bound) & (d <= maximum)):
                divisor = int(d[i])
                if gcd(divisor, 6) != 1:
                    continue
                inverse = int(u[i])+p*int(high[i])
                assert divisor*inverse == 1+p*p*int(b0[i])
                for b in range(int(b0[i]), bound+1, divisor):
                    if b % 6 != 4 or divisor**2 > 1+p*p*b:
                        continue
                    counts[b] -= 36*chi3(divisor)*(divisor**2-inverse**2)
                    visited += 1
            carry += u
            high = (high-slope) % p
    labels = range(4, bound+1, 6)
    selected = [counts[b] % (p*p) for b in labels]
    # Double the precision on a zero product. No primality flags feed this calculation.
    precision = 1
    word = decode(selected, p, precision)
    while word is None:
        precision *= 2
        word = decode(selected, p, precision)
    positions = [j for j in range(len(labels)) if word >> j & 1]
    assert visited == 316 and word == 0x29020000200080
    print("Shared scan, divisor pairs, precision, word, positions, CPU seconds",
          maximum, visited, precision, hex(word), positions, round(process_time()-started, 4))
    started = process_time()
    verified = [j for j, b in enumerate(labels) if fmpz(1+p*p*b).is_prime()]
    print("Separate FLINT seconds", round(process_time()-started, 6))
    assert positions == verified == [7, 21, 41, 48, 51, 53]
    for b in labels:
        n = 1+p*p*b
        direct = sum(chi3(d)*d*d for d in divisors(fmpz(n).factor()))
        assert (counts[b]+36*direct) % (p*p) == 0


def scaled():
    p = 61
    modulus = (1 << p)-1
    assert fmpz(modulus).is_prime()
    pixels = [a for a in small_primes(300) if a > 3]
    samples = {
        "squares": [17*a*a-1 for a in pixels],
        "linear": [8*(3*j+2) for j in range(60)],
        "high": [16+24*(120000+j) for j in range(60)],
    }
    for name, batch in samples.items():
        assert len(batch) < p
        rows = [count_pair(modulus, b) for b in batch]
        positions = [j for j, (prime, _, _) in enumerate(rows) if prime]
        word = sum(1 << j for j in positions)
        for counts in zip(*(sums for _, _, sums in rows), strict=True):
            assert decode(counts, modulus, 1+len(positions)) == word
            if positions:
                assert decode(counts, modulus, len(positions)) is None
        print(name, len(batch), "repeated factor cases", sum(e > 1 for _, e, _ in rows),
              "prime positions", positions, "word", hex(word))
        if name == "squares":
            print("Prime-producing scaled labels", [pixels[j] for j in positions])
    # A composite where the degree-one test would pass outside the size range.
    n = 1+328*43**2
    assert n == 7**2*12_377 and fmpz(12_377).is_prime()
    assert sum(chi12(d)*d for d in divisors([(7, 2), (12_377, 1)])) % 43 == 0


def record():
    """Reuse the viewer filter and evaluate all additional square-class progressions."""
    assert BASE % 24 == 17 and LIMIT < BASE < SCREEN and fmpz(BASE).is_prime()
    assert 2*(BITS+1+15+58+8) < RECORD-1
    assert 2*(S+28+8) < RECORD-1 and SIZE < RECORD
    assert 3*SIZE-1 > 5*2**25 and 2*RECORD+S+27 == 2*166_096_419
    h = multiplier()
    assert h % 2 == 1 and h % 3 == 1
    for a, digits in ((LIMIT+1, 100_000_005), (LAST, 100_000_014)):
        log_n = ((2*RECORD+BITS)*arb(2).log()+arb(BASE*a*a-1).log())/arb(10).log()
        assert digits-1+arb(2)**-90 < log_n < digits-arb(2)**-90
    residues = [(q, target*pow(BASE, -1, q) % q) for q, target in coefficients(h)]
    hits, factors = extra_factors(residues, 0)
    prime = np.fromiter((fmpz(int(n)).is_prime() for n in hits), bool)
    lost = hits[prime]
    assert sha256(lost).hexdigest() == "62c8f159ecf367f0149a2a5ecb60829a08580ee623d7560680eb174900d19e0e"
    divisors_found = factors[prime]
    for a, q in zip(lost[::5000], divisors_found[::5000], strict=True):
        a, q = int(a), int(q)
        c = int(h % q)*(pow(2, RECORD, q)-1)**2 % q
        assert fmpz(q).is_prime() and (1+c*(BASE*a*a-1)) % q == 0
    print("First label and factor", int(lost[0]), int(divisors_found[0]))
    print("Lost, left, digest of lost labels", len(lost), 28_188_513-len(lost),
          sha256(lost).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.prec = 125
    ctx.threads = 1
    start = process_time()
    theta_cube()
    shared_lambert()
    scaled()
    record()
    print("CPU seconds", round(process_time()-start, 3))
