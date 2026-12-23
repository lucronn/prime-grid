"""Reproduce the Lucas word bounds and small exhaustive controls."""

from collections import Counter
from math import gcd
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_mat, nmod_poly

from principal_trace_signs import step

MIN_EXP = 332_192_807
MAX_EXP = 1 << 29
BLOCK = 12
DEPTH_DIVISOR = 100_000
SIZE_DIVISOR = 48_000
LAST = 337_223_773 // DEPTH_DIVISOR
MAX_BITS = 196_608
ETA_DEN = 192


def target_bounds():
    # Each arithmetic comparison is integer-valued, including the tail bound.
    for p in (332_268_407, 337_223_773):
        assert MIN_EXP <= p < MAX_EXP and fmpz(p).is_prime()
        print("Prime exponent, steps at 110000x, covered depths", p, p // 110_000,
              p // DEPTH_DIVISOR)
    assert 2*MIN_EXP > 1 << 29
    # At a favorable place 2^11 is the maximum degree. For large q,
    # log2 q >= p/48000 >= 2*floor(p/100000) + 6.
    assert MIN_EXP*(DEPTH_DIVISOR-2*SIZE_DIVISOR) >= 6*SIZE_DIVISOR*DEPTH_DIVISOR
    # (4D sqrt(q)+4)/(q-5) <= 5D/sqrt(q), and 5D <= q^(1/2-1/192).
    assert 25 + 4 < 1 << 14
    assert (5 << (BLOCK-1))**ETA_DEN < 1 << (29*(ETA_DEN//2-1))
    assert (5 << (BLOCK-1))**2 < 1 << 29
    # r = ceil(floor(e/2)/23), e <= 46r+1. For r>=2,
    # 115 q^(1-r) <= q^(-r/3), with tightest comparison at r=2.
    assert 115**3 < 1 << 29
    assert 3*47 < ETA_DEN and 2*47 < ETA_DEN
    assert (48//2+22)//23 == 2
    # For large q, (1/2 - 1/192) * p/48000 - p/100000 > 3.
    assert MIN_EXP*((ETA_DEN//2-1)*DEPTH_DIVISOR-ETA_DEN*SIZE_DIVISOR) > (
        3*ETA_DEN*SIZE_DIVISOR*DEPTH_DIVISOR)
    # Chernoff tail with loss unit 47*ceil(p/48000) and probability at most 0.51.
    assert 865**8 < 100**8 * (1 << 25)
    assert (3*MIN_EXP-28)*SIZE_DIVISOR > 378*8*47*(MIN_EXP+SIZE_DIVISOR)
    # Bound the log of the geometric divisor sum using the number of prime divisors.
    assert MAX_EXP*2 < 29*((1 << 28)-1)
    assert 29*(ETA_DEN-1) > 28*ETA_DEN
    gain = (MIN_EXP-1)//(8*ETA_DEN)
    charge = MAX_BITS + 30*BLOCK + 5
    assert gain-charge > 19_000
    assert 5 * (1 << 370) + 1 < 1 << 378
    print("Minimum Fourier saving in bits, transcript budget and slack",
          gain, charge, gain-charge)
    print("Bad-sign probability before conditioning < 2^-378, total TV < 2^-370")


def legendre_table(q):
    assert fmpz(q).is_prime()
    chi = np.full(q, -1, dtype=np.int8)
    residues = np.arange(1, (q+1)//2, dtype=np.int64)
    chi[residues*residues % q] = 1
    chi[0] = 0
    return chi


def good_branches():
    tested = 0
    changed = 0
    for q, power in ((7, 4), (23, 3), (47, 3), (73, 2), (89, 2), (127, 2)):
        n = q**power
        chi = legendre_table(q)
        x = np.arange(n, dtype=np.int64)
        plus = chi[(x+2) % q]
        minus = chi[(x-2) % q]
        delta = -int(chi[-1])
        canonical = x[(plus == 1) & (minus == delta)]
        for epsilon in (-1, 1):
            start = x[(plus == epsilon) & (minus == delta*epsilon)]
            image = (start*start-2) % n
            assert np.array_equal(np.sort(image), canonical)
            tested += len(start)
            # For the opposite sign, the same step is generally many-to-one.
            opposite = x[(plus == epsilon) & (minus == -delta*epsilon)]
            targets = (opposite*opposite-2) % n
            changed += len(opposite) - len(np.unique(targets))
    assert changed > 0
    print("Favorable inputs checked at prime powers, opposite-branch repeats",
          tested, changed)


def test_multiplicity():
    """Attain the upper limit of 23 for the derivative at the deepest block."""
    q = 167
    assert fmpz(q).is_prime() and pow(2, 83, q) == 1
    first = LAST-BLOCK+1
    assert len({(sign*pow(2, j, q)) % q for j in range(first, LAST+1)
                for sign in (-1, 1)}) == 2*BLOCK
    x = nmod_poly([0, 1], q)
    series = []
    for j in range(LAST+1):
        if j >= first:
            series.append(x)
        x = (x*x-2).truncate(2*BLOCK+1)
    # Kill the first 11 even powers, retaining a unit at degree 24.
    matrix = nmod_mat([[poly[2*i] for poly in series]
                       for i in range(1, BLOCK+1)], q)
    assert matrix.rank() == BLOCK
    coefficients = matrix.solve(nmod_mat([[0]]*(BLOCK-1)+[[1]], q))
    combined = sum(poly * int(coefficients[i, 0]) for i, poly in enumerate(series))
    assert combined.derivative() == nmod_poly([0]*(2*BLOCK-1)+[2*BLOCK], q)
    print("Derivative multiplicity at zero, first and last depth",
          2*BLOCK-1, first, LAST)


def check_stationarity():
    """Verify exact cancellation off the derivative roots using complete fibers."""
    counts = Counter()
    for q, e in ((7, 4), (23, 3), (47, 3), (89, 2)):
        n = q**e
        f = e//2
        stride = q**(e-f)
        base = np.arange(stride, dtype=np.int64)
        chi = legendre_table(q)
        valid = (chi[(base-2) % q] != 0) & (chi[(base+2) % q] != 0)
        base = base[valid]
        lifted = base[:, None] + stride * np.arange(q**f, dtype=np.int64)
        value = lifted
        derivative = np.ones_like(base)
        phase = np.zeros_like(lifted)
        slope = np.zeros_like(base)
        for j in range(10):
            if j >= 6:
                phase += (2*j+1)*value
                slope += (2*j+1)*derivative
            derivative = 2*value[:, 0]*derivative % (q**f)
            value = (value*value-2) % n
        increments = (phase - phase[:, :1]) % n
        assert np.array_equal(increments, (lifted-base[:, None])*slope[:, None] % n)
        # A nonconstant linear progression is a union of complete root sets.
        for increment, coeff in zip(increments, slope, strict=True):
            repeats = gcd(int(coeff), q**f)
            if repeats == q**f:
                assert not increment.any()
                counts["stationary"] += 1
            else:
                assert np.array_equal(np.sort(increment),
                                      np.repeat(np.arange(0, n, repeats*stride), repeats))
                counts["cancelled"] += 1
    assert min(counts["stationary"], counts["cancelled"]) > 0
    print("Complete lift fibers", dict(counts))


def control_word(x, p, n):
    """An adaptive four-bit transcript with a triangular map on four states."""
    first = x & 1
    y = (x*x-2) % n
    second = ((y+x) % n >> (p//2 + first)) & 1
    z = (y*y-2) % n
    third = ((z-3*x) % n >> (p-1)) & 1
    w = (z*z-2) % n
    fourth = ((w+second*y+1) % n >> 2) & 1
    return first + 2*second + 4*third + 8*fourth


def enumerate_small(p, factors):
    n = (1 << p)-1
    assert int(np.prod(factors)) == n and n*n < 1 << 63
    assert all(pow(2, p, q) == 1 for q in factors)
    tables = [legendre_table(q) for q in factors]
    positions = (0, p//2, p-5)
    hist = {j: np.zeros(16, dtype=np.int64) for j in positions}
    total = terminal = 0
    for start in range(0, n, 1 << 17):
        v = np.arange(start, min(n, start+(1 << 17)), dtype=np.int64)
        plus = np.ones_like(v, dtype=np.int8)
        minus = plus.copy()
        for q, chi in zip(factors, tables, strict=True):
            plus *= chi[(v+2) % q]
            minus *= chi[(v-2) % q]
        keep = (plus == -1) & (minus == 1)
        for sample in v[::16384]:
            a = int(sample)
            assert keep[a-start] == (fmpz(a+2).jacobi(n) == -1 and fmpz(a-2).jacobi(n) == 1)
        x = v[keep]
        total += len(x)
        for j in range(p-1):
            if j in hist:
                words = control_word(x, p, n)
                hist[j] += np.bincount(words, minlength=16)
                for seed, word in zip(x[:2], words[:2], strict=True):
                    a = int(seed)
                    b = step(a, n)
                    c = step(b, n)
                    d = step(c, n)
                    b0 = a & 1
                    b1 = ((a+b) % n >> (p//2+b0)) & 1
                    b2 = int((c-3*a) % n >= 1 << (p-1))
                    b3 = ((d+b1*b+1) % n // 4) % 2
                    assert word == b0+2*b1+4*b2+8*b3
            if j != p-2:
                x = (x*x-2) % n
        terminal += int(np.count_nonzero(x == 0))
    assert terminal == (total if fmpz(n).is_prime() else 0)
    assert all(h.sum() == total for h in hist.values())
    tv = [float(np.abs(h/total-1/16).sum()/2) for h in hist.values()]
    print("p, legal seeds, depths, four-bit TV, final zeros", p, total, positions,
          [round(value, 7) for value in tv], terminal)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    begin = process_time()
    target_bounds()
    good_branches()
    test_multiplicity()
    check_stationarity()
    for exponent, factors in [(11, [23, 89]), (13, [8191]), (17, [131071]),
                              (19, [524287]), (23, [47, 178481])]:
        enumerate_small(exponent, factors)
    print("Total CPU s", round(process_time()-begin, 4))
