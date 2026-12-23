"""Check the triangular shortcut and its interaction with the affine prefix series."""
from hashlib import sha256
from math import gcd, isqrt
from sys import argv
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_affine_depth import N, W
from grid_order_new_theta36_line import K_BITS, coefficients
from grid_parallel_sqjointcmread import euler
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree


LIMIT = 1 << 24
WINDOW = 320_000
GROUP = 64*WINDOW
SHIFT = N//2 + 5


def check_series():
    length = 1 << 16
    binary, marks = coefficients(length)
    stride = 127
    factor = nmod_poly([1]+[0]*(stride-1)+[1], 2)
    cumulative = binary.mul_low(factor.inverse_series_trunc(length), length)
    triangular = nmod_poly([], 2)
    for j in range(isqrt(2*length)+1):
        triangular[j*(j+1)//2] = 1
    fast = cumulative.mul_low(triangular, length)
    unique = fast.mul_low(factor, length)
    assert unique == euler(16, length, 2)
    expected = bytearray(length)
    different = 0
    for k, mark in enumerate(marks):
        x = isqrt((24*k+16)//16)
        visible = 16*x*x == 24*k+16 and gcd(x, 6) == 1
        assert int(unique[k]) == visible
        expected[k] = visible ^ (expected[k-stride] if k >= stride else 0)
        assert int(fast[k]) == expected[k]
        different += visible != mark
    missed = sum(mark and not int(unique[k]) for k, mark in enumerate(marks))
    print("Raw differences, missed bits", different, missed)


def private_columns():
    """An adjacent pair of variations leaves just its first prefix bit below 25m."""
    limit = 1 << 16
    stride = 59
    step = 24*stride
    y = 19
    primes = list(small_primes(y))
    rough = [m for m in range(13, limit, 24) if m > limit//2 and
             all(m*(m+step) % p for p in primes)]
    assert rough
    variations = 0
    for m in rough[::17]:
        changed = np.zeros(32*limit+1, dtype=bool)
        for value in (m, m+step):
            for a in range(1, isqrt(32*limit//value)+1):
                if gcd(a, 6) == 1:
                    changed[value*a*a] ^= True
        for p in primes:
            if p > 3:
                action = changed[p::p].copy()
                action[p-1::p] ^= changed[1:len(action)//p+1]
                assert not action.any()
        raw = changed[13:3*limit:24]
        prefix = raw.copy()
        for i in range(stride, len(prefix)):
            prefix[i] ^= prefix[i-stride]
        assert np.flatnonzero(prefix).tolist() == [(m-13)//24]
        variations += 1
    print("Rough adjacent pairs, checked prefix toggles", len(rough), variations)


def mixed_rows():
    """Compare masked prefix products with direct sums at the square addresses."""
    length = 2048
    raw = euler(1, length, 2)
    stride = 59
    inverse = nmod_poly([1]+[0]*(stride-1)+[1], 2).inverse_series_trunc(length)
    prefix = raw.pow_trunc(13, length).mul_low(inverse, length)
    entries = [int(prefix[i]) for i in range(length)]
    checked = 0
    for base in (1, 3):
        for j in range(9):
            a = base << j
            if a > 256:
                break
            result = prefix.mul_low(raw.pow_trunc(a, length), length)
            offsets = [a*(z*z-1)//24 for z in range(1, isqrt(24*length//a+1)+1, 2)
                       if base == 3 or z % 3]
            for i in range(length):
                assert int(result[i]) == sum(entries[i-u] for u in offsets if u <= i) % 2
                checked += 1
    print("Masked prefix comparisons", checked)


def scale():
    # For the largest row, t=log2(row height). The logarithmic overhead
    # log2(t+66) is below 29+(t-N)/16 throughout t >= N.
    assert N+66 < 1 << 29 and N > 32
    assert 7*N - 16*(116+262_148+29+145_072_000) > 16*61
    assert 3+24*(LIMIT//3+1) < N//2-70
    assert SHIFT+18+WINDOW.bit_length() < K_BITS
    assert GROUP < 1 << 25
    assert 124*WINDOW < 1 << 26
    assert N//2+26-K_BITS == -55_147_489


def first_label(qhalf, period):
    """Make n+3 a visible square and force one factor just above the cutoff."""
    p = 16_777_679
    root = pow(3, (p+1)//4, p)
    assert p > LIMIT and p % 24 == 23 and fmpz(p).is_prime()
    assert (root*root-3) % p == 0 and (root*root-3) % (p*p)
    combined = qhalf*period
    # m chosen so 2(combined*m+1) = root mod p^2 and combined*m = 1 mod 4.
    residue = (root-2)*pow(int(2*combined % (p*p)), -1, p*p) % (p*p)
    residue += p*p*((int(combined % 4)-residue) % 4)
    # Set combined*m approximately 0.6 sqrt(X) using only its leading bits.
    cut = combined.bit_length()-96
    m = (3 << (N//2-cut))//(5*int(combined >> cut))
    m += (residue-m) % (4*p*p)
    v = combined*fmpz(m)
    assert v % 4 == 1 and v % 3 == 0
    x = (v+1)//2
    n = 16*(x*x)-3
    assert n % period == 1 and n % 24 == 13
    assert n % (p*p) == (root*root-3) % (p*p)
    assert 1400 <= (n >> (N-10)) < 1500
    print("Label bits, top ten fractional bits plus integer, n mod p²",
          n.bit_length(), int(n >> (N-10)), int(n % (p*p)))
    return p


def full_group():
    # qhalf = Wq/2, so S = 8*qhalf. n0 = 1 mod every screening prime.
    qhalf = (W//2)*saved_step()
    assert qhalf % 2 and qhalf.bit_length()+SHIFT+3+GROUP.bit_length() < N-10
    period = fmpz.primorial_ui(LIMIT)//W
    p = first_label(qhalf, period)
    step = (qhalf << (SHIFT+3)) % period
    del qhalf
    primes = [p for p in small_primes(LIMIT) if p > 19]
    # Only one small residue per prime is needed for all 64 windows.
    slopes = remainder_tree(primes, step)
    keep = np.ones(GROUP, dtype=bool)
    for prime, slope in zip(primes, slopes.tolist(), strict=True):
        start = -pow(slope, -1, prime) % prime
        keep[start::prime] = False
    for i in (0, 1, 2, 2310, WINDOW-1, WINDOW, GROUP-1):
        assert bool(keep[i]) == ((1+step*i).gcd(period) == 1)
    ranks = np.flatnonzero(keep)
    assert ranks[0] == 0 and len(ranks) <= 1 << 22
    digest = sha256(np.packbits(keep, bitorder="little")).hexdigest()
    print("Group, primes > 19, survivors, digest", GROUP, len(primes), len(ranks), digest)
    # In this progression only index zero has n_i+3 = 16 times a square.
    # The prefix of this surrogate is one starting precisely there.
    reads = 1
    while len(ranks) > 1:
        stop = len(ranks)//2
        assert ranks[stop] > 0
        ranks = ranks[:stop]
        reads += 1
    assert reads <= 23 and ranks[0] == 0 and p % 24 != 13
    print("Surrogate queries, selected index, verified divisor", reads, ranks[0], p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    scale()
    check_series()
    private_columns()
    mixed_rows()
    if "--full" in argv:
        full_group()
    print("CPU seconds", round(process_time()-started, 3))
