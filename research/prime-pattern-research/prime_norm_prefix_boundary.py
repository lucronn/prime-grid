"""Fixed-stride boundary and coprime-kernel checks for prefix descent."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, prod

from flint import fmpz

from prime_norm_prefix import H, L, rates
from prime_norm_prefix_rank import norm


def constants():
    h = 1_200_000
    log2 = F(".69315")
    supply = F(2**30-2**27, 60)/log2
    supply -= F(".11")*log2*(30*32768+27*11586)
    omega = (H//2+458)//24
    small_side = 79_000_000
    spare = small_side-60*h-omega
    assert omega < 6_930_000 and supply-omega > h and spare > 70_000
    assert 1/(1-F(omega, 2**24))+F(1, 2**70) < 2
    degree = 16_001
    assert degree > 3*2**12
    xor_bits = 70*degree+degree.bit_length()+1+23
    assert h-xor_bits > 79_800
    signed_bits = 2*81+1+23
    assert h-signed_bits > 1_199_800
    assert 2*3*23*2**80 < 2**74*degree
    interval_xor = 74*degree+degree.bit_length()+1+23
    interval_signed = 82*23+1+23
    assert h-interval_xor > 15_800 and h-interval_signed > 1_198_000
    fallback = max(rates(b)[1] for b in (24, 25))/L
    assert fallback+F(1, 2**80) < F("1.35e-7")
    years = F(2**80, 8*320*10**9*365*86400)
    assert years > 2**13
    print("supply before exclusions, omega, spare, XOR and signed savings",
          int(supply), omega, spare, h-xor_bits, h-signed_bits)
    print("fallback upper, years per list", float(fallback), float(years))
    print("interval XOR and signed savings", h-interval_xor, h-interval_signed)


def path(mask, n, tested):
    """Track only actual queries, including a root if tested."""
    seen = {0: 0}
    cover = (1 << n)-1 if tested else None
    if tested:
        seen[n] = mask.bit_count() % 2
        if seen[n] == 0:
            return None, seen
    lo, hi = 0, 1 << (n-1).bit_length()
    while hi-lo > 1:
        mid = (lo+hi)//2
        end = min(mid, n)
        seen[end] = (mask & ((1 << end)-1)).bit_count() % 2
        child = ((1 << end)-1) ^ ((1 << lo)-1) if lo < end else 0
        assert seen[end] == (mask & child).bit_count() % 2
        if seen[end]:
            cover = child
            hi = mid
        else:
            if cover is not None:
                assert child & cover == child
                cover ^= child
            lo = mid
    if cover is None:
        assert not tested and lo == (1 << (n-1).bit_length())-1
    else:
        assert cover == 1 << lo
    return lo, seen


def boundary_words():
    stats = Counter()
    for n in (4, 7, 8, 16):
        for mask in range(1 << n):
            for tested in (False, True):
                chosen, seen = path(mask, n, tested)
                stats["paths"] += 1
                if chosen is None:
                    assert tested and mask.bit_count() % 2 == 0
                    continue
                if chosen >= n:
                    assert not tested and n == 7
                    stats["padding"] += 1
                    continue
                assert seen[chosen] == 0
                bit = (mask >> chosen) & 1
                if chosen+1 not in seen:
                    assert not tested and chosen == n-1 and not any(seen.values())
                    stats["missing upper"] += 1
                    stats["missing on marked slot"] += bit
                else:
                    assert seen[chosen+1] == bit == 1
                    stats["adjacent"] += 1
    assert stats["missing on marked slot"] > 0 and stats["padding"] > 0
    print("boundary tests", dict(stats))


def arithmetic():
    stats = Counter()
    for delta in (70, 77, 88, 119):
        step = 480*delta
        radical = [p for p in (7, 11, 17) if delta % p == 0]
        assert all(delta % p for p in (13, 19, 23, 29, 31))
        for a in range(64):
            anchor = 127+480*a
            assert 0 < anchor < step
            valid = gcd(anchor, step) == 1
            mask = 0
            for subset in range(1 << len(radical)):
                d = prod(p for j, p in enumerate(radical) if subset >> j & 1)
                mask += (-1)**subset.bit_count()*(anchor % d == 0)
            assert valid == mask
            stats["anchors"] += 1
            stats["rejected"] += not valid
            labels = [anchor+i*step for i in range(8)]
            counts = list(map(norm, labels))
            prefixes = [sum(counts[:j]) % 2 for j in range(9)]
            for i, n in enumerate(labels):
                marked = counts[i] % 2
                prime = bool(fmpz(n).is_prime())
                assert not prime or (marked and valid)
                assert (prefixes[i]-prefixes[i+1])**2 == marked
                stats["adjacent labels"] += 1
                stats["primes"] += prime
                stats["extra marks"] += marked and not prime
                for p in (11, 17, 23, 29):
                    if n % (p*p) != p:
                        continue
                    assert counts[i] == 0
                    if delta % p == 0:
                        assert not valid
                        stats["wrong prime on step"] += 1
                    elif valid:
                        stats["forced coprime zeros"] += 1
                        stats["nonzero full prefix"] += prefixes[-1]
    assert min(stats[key] for key in ("wrong prime on step", "nonzero full prefix",
                                      "extra marks", "forced coprime zeros")) > 0
    print("arithmetic tests", dict(stats))


def operator():
    # Twice each local signed kernel, so every transform is integral.
    stats = Counter()
    for d in (1, 2, 7, 14):
        period = 15*d
        sizes = ((period, period), (23, 31), (1, 1), (16, 47))
        for m, n in sizes:
            left = [(13*x+5) % 17-8 for x in range(m)]
            right = [0]*n
            for x, y in product(range(m), range(n)):
                a = 1+x+19*y
                if a % d == 0:
                    weight = (2-3*(a % 3 == 0))*(2-5*(a % 5 == 0))
                    right[y] += left[x]*weight
                    stats["active products"] += 1
            row_lifts = (m+period-1)//period
            col_lifts = (n+period-1)//period
            actual = sum(v*v for v in right)
            base = sum(v*v for v in left)
            upper = 15**2*row_lifts*col_lifts*base
            assert actual <= upper
            if m == n == period:
                assert actual == upper
                stats["sharp periods"] += 1
            stats["operator tests"] += 1
            stats["unrounded failures"] += d*d*actual > m*n*base
    assert stats["unrounded failures"]
    print("operator tests", dict(stats))


def cancellations():
    stats = Counter()
    for a, b, x, y in product(range(2), range(2), range(16), range(16)):
        target = a ^ b
        left = [a, x, -x]
        right = [b, y, -y]
        joined = left+[-z for z in right]
        assert sum(u*v for u in joined for v in joined) == target
        stats["lost cross terms"] += sum(z*z for z in joined) != target
        overlap = a+b+2*(x & y).bit_count()
        assert overlap % 2 == target
        for degree in (1, 3, 5, 9, 11):
            value = sum((-2)**(j-1)*comb(overlap, j) for j in range(1, degree+1))
            assert value >= target
            if overlap <= degree:
                assert value == target
            stats["binary bounds"] += 1
            stats["wrong sign"] += sum(2**(j-1)*comb(overlap, j)
                                       for j in range(1, degree+1)) != value
    assert stats["lost cross terms"] and stats["wrong sign"]
    print("cancellation tests", dict(stats))


if __name__ == "__main__":
    constants()
    boundary_words()
    arithmetic()
    operator()
    cancellations()

