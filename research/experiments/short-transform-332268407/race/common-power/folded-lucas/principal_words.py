"""Primitive ordered compositions as an exact binary prime indicator."""

from hashlib import sha256
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_euler import ELIGIBLE as BEFORE, STOP as START, euler_mask, masked, scalar
from proth_eta import COUNT, EXPONENT, special_multipliers
from proth_eta_artin import clear
from proth_eta_inverse import small_primes


STOP = START + (1 << 21)
ELIGIBLE = 4_798_553
MASK_SHA = "1defea7f5648020b2aea1c546de03da68df258c6444f245a628362137ece6851"
HITS = [
    (61_020_790, 17_184_168_767), (58_254_818, 17_184_264_179),
    (51_242_763, 17_184_283_381), (7_468_396, 17_184_364_111),
    (33_677_206, 17_184_537_299), (40_758_263, 17_184_550_723),
    (58_623_649, 17_184_793_189), (34_696_086, 17_184_910_157),
    (54_447_081, 17_184_912_541), (50_356_429, 17_184_946_873),
    (46_659_010, 17_184_986_747), (41_362_713, 17_185_128_307),
    (3_048_136, 17_185_149_547), (55_193_806, 17_185_163_617),
    (19_949_159, 17_185_345_603), (55_658_648, 17_185_378_339),
    (15_973_018, 17_185_473_233), (12_887_304, 17_185_523_447),
    (19_059_554, 17_185_580_981), (22_236_001, 17_185_722_563),
    (50_065_374, 17_186_173_769),
]


def literal(n):
    """Enumerate all ordered compositions into parts >=2 and test actual repetition."""
    raw = primitive = 0

    def visit(parts, remaining):
        nonlocal raw, primitive
        if remaining == 0:
            length = len(parts)
            raw ^= 1 << length
            for period in range(1, length//2+1):
                if length % period == 0 and parts[:period]*(length//period) == parts:
                    return
            primitive ^= 1 << length
            return
        for size in range(2, remaining+1):
            visit(parts+(size,), remaining-size)

    visit((), n)
    return raw, primitive


def dilate(poly, factor):
    result = 0
    while poly:
        term = poly & -poly
        result |= 1 << ((term.bit_length()-1)*factor)
        poly ^= term
    return result


def fib_pair(k):
    """Return F_k, F_(k+1) over F2, F_0=0 and F_1=1."""
    a, b = 0, 1
    for digit in bin(k)[2:]:
        a2, b2 = dilate(a, 2), dilate(b, 2)
        middle = b2 ^ (a2 << 1)
        a, b = (a2, middle) if digit == "0" else (middle, b2)
    return a, b


def primitive_polynomial(n):
    """Use the period formula for small n only."""
    divisors = [1]
    for p, _ in fmpz(n).factor():
        divisors += [d*int(p) for d in divisors]
    result = 0
    for d in divisors:
        result ^= dilate(fib_pair(n//d-1)[0] << 1, d)
    return result


def prime_columns():
    """Independent segmented sieve and FLINT primality scan of all odd weights."""
    flags = bytearray([1])*(STOP-START)
    for p in small_primes(isqrt(STOP)):
        offset = (-START-1) % p
        flags[offset::p] = bytes((len(flags)+p-1-offset)//p)
    primes = [START+1+i for i, flag in enumerate(flags) if flag]
    rows = scalar(primes)
    independent = []
    index = 0
    for p in range(START+2, STOP+1, 2):
        if p % 3 == 0 or not fmpz(p).is_prime():
            continue
        assert p == primes[index]
        index += 1
        k = p-pow(2, p-1-EXPONENT, p)
        if k < 3*COUNT and k % 3 == 2:
            independent.append((k//3, p))
    assert index == len(primes) and independent == rows
    print("primes, raw nonzero positions", index, len(rows))
    return rows


def stern_table(size):
    s = np.zeros(size+1, dtype=np.uint32)
    s[1] = 1
    for i in range(2, size+1):
        s[i] = s[i//2] + (s[i//2+1] if i % 2 else 0)
    return s


def projected_counts(mask):
    """Count all primitive ones at the low signed residues of k*j modulo n."""
    start = process_time()
    width = 1 << 14
    s = stern_table(width)
    total = rows = maximum = 0
    chunk = 1 << 16
    for offset in range(0, len(mask), chunk):
        raw = np.frombuffer(mask, dtype=np.uint8, count=chunk, offset=offset)
        indices = np.flatnonzero(np.unpackbits(raw, bitorder="little")).astype(np.uint32)
        ks = 2+3*(indices+8*offset)
        hi, lo = ks >> 14, ks % width
        weights = s[width-lo]*s[hi] + s[lo]*s[hi+1]
        assert np.all(weights % 2 == 1)
        maximum = max(maximum, int(weights.max()))
        rows += len(ks)
        total += int(weights.sum())
    print("retained, signed positions covered, ones, maximum, CPU seconds",
          rows, rows*STOP, total, maximum, round(process_time()-start, 4))
    return rows, total, maximum


def stern(a):
    x, y = 0, 1
    for bit in bin(a)[2:]:
        if bit == "0":
            y += x
        else:
            x += y
    return x


def block_weight(p, width):
    """For a known prime divisor p, count the odd coefficients at j=p,...,width*p by p."""
    b = pow(p, -1, width)-1
    return stern(b)+stern(width-b)


def lucas_row(p, width):
    """Independent parity test by a bit mask for each binomial."""
    q_low = pow(p, -1, width)
    return sum((l-1) & (q_low-2*l) == 0 for l in range(1, width+1))


def carry_count(p, bits):
    """Count Lucas successes using the previous bit of t=l-1 and the borrow."""
    q_minus_two = pow(p, -1, 1 << bits)-2
    counts = {(0, 0): 1}
    for i in range(bits):
        column = (q_minus_two >> i) & 1
        following = {}
        for (previous, borrow), count in counts.items():
            diff = column-previous-borrow
            for digit in (0, 1):
                if digit & diff:
                    continue
                state = (digit, int(diff < 0))
                following[state] = following.get(state, 0)+count
        counts = following
    return sum(counts.values())


def controls():
    for n in range(2, 26):
        raw, primitive = literal(n)
        assert raw == fib_pair(n-1)[0] << 1
        assert primitive == primitive_polynomial(n)
    print("literal enumerations", 24)

    total = primes = composites = repeats = 0
    for n in range(5, 3000, 6):
        poly = primitive_polynomial(n)
        factors = fmpz(n).factor()
        assert poly.bit_count() % 2 == (len(factors) == 1)
        repeats += any(e > 1 for _, e in factors)
        assert fib_pair(n-1)[0].bit_count() == stern(n-1)
        total += 1
    for m in (5, 7, 9):
        w = 1 << m
        for k in range(2, 29, 3):
            n = 1+k*w
            p = int(fmpz(n).factor()[0][0])
            if p <= k:
                continue
            prime = fmpz(n).is_prime()
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            poly = primitive_polynomial(n)
            assert poly.bit_count() % 2 == prime
            raw = dilate(fib_pair(k)[0], w) << 1
            assert raw == fib_pair(n-1)[0] << 1
            assert raw.bit_count() == stern(k)
            correction = poly ^ raw
            if prime:
                primes += 1
                assert not correction
            else:
                composites += 1
                assert correction & -correction == 1 << p
            while correction:
                bit = correction & -correction
                j = bit.bit_length()-1
                assert gcd(j, n) >= p and min(k*j % n, -k*j % n) >= p
                correction ^= bit
            if not prime:
                width = 1 << (p.bit_length()-1)
                assert n//p > width
                if 2*width < n//p:
                    assert block_weight(p, width) == sum((poly >> (l*p)) & 1
                                                         for l in range(1, width+1))
    print("prime power checks, repeated, Proth prime/composite", total, repeats,
          primes, composites)


def recognizer_controls():
    for p, q in ((5, 7), (5, 11), (7, 11), (5, 13), (11, 13)):
        free = (q-3)//2
        words = ["10"+"".join("10" if a & (1 << i) else "00" for i in range(free))+"0"
                 for a in range(1 << free)]
        rows = []
        for x in words:
            row = 0
            for i, y in enumerate(words):
                word = x+y*(p-1)
                assert len(word) == p*q and word[0] == "1" and "11" not in word
                primitive = word not in (word+word)[1:-1]
                assert primitive == (x != y)
                row |= int(primitive) << i
            rows.append(row)
        for i, row in enumerate(rows):
            square = sum(((row & col).bit_count() % 2) << j for j, col in enumerate(rows))
            assert square == 1 << i
    print("full-rank prefix matrices", 5)


def factor_blocks():
    width = 1 << 34
    assert width < START and 2*width*STOP < 1 << 72 and EXPONENT > 72
    begin = process_time()
    weights = [block_weight(p, width) for _, p in HITS]
    fast = process_time()-begin
    start = process_time()
    independent = [carry_count(p, 34) for _, p in HITS]
    carry = process_time()-start
    assert weights == independent and sum(weights) == 14_452_199
    start = process_time()
    for _, p in HITS:
        assert block_weight(p, 1 << 15) == lucas_row(p, 1 << 15)
    check = process_time()-start
    print("width, total odd, min, max, Stern/DP ms, Lucas 15-bit ms",
          width, sum(weights), min(weights), max(weights), round(1000*fast, 4),
          round(1000*carry, 4), round(1000*check, 3))


def sparsity():
    # phi^36 + phi^(-36) is the 36th Lucas number. Bound the divisor product by 4.
    a, b = 2, 1
    for _ in range(36):
        a, b = b, a+b
    assert a < 1 << 25
    assert 3*(EXPONENT+28) < 4*34*(1 << 23)
    print("uniform density strictly below 2^(-b), b =", 11*EXPONENT//36-5)


def word_mask():
    original = euler_mask()
    assert masked(original, HITS) == HITS
    updated = clear(original, HITS)
    assert sha256(updated).hexdigest() == MASK_SHA
    return updated


def replay():
    controls()
    recognizer_controls()
    sparsity()
    original = euler_mask()
    rows = prime_columns()
    assert not (special_multipliers() & {t for t, _ in rows})
    hits = masked(original, rows)
    assert hits == HITS and BEFORE-len(set(t for t, _ in hits)) == ELIGIBLE
    updated = clear(original, hits)
    assert sha256(updated).hexdigest() == MASK_SHA
    print("verified, cutoff, after, hash", len(hits), STOP, ELIGIBLE, MASK_SHA)
    assert projected_counts(updated) == (ELIGIBLE, 181_811_317_217, 418_765)
    factor_blocks()


if __name__ == "__main__":
    replay()
