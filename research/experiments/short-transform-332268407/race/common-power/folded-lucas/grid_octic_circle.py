"""Count primitive circle points with one scan per shared square residue."""
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz, nmod_mat

from grid_octic import R, value
from grid_octic_layers import load_mask
from grid_record_skip import minimum
from proth_eta import COUNT, EXPONENT, mask_check

# One byte per position from an independent join of x² and y² modulo 2^m.
CHECKS = (
    (19, 128, 139, 128, "9b2ae272ce08ec353c669d384bcf7f8665d38daea4610e685cb54d68c375640f"),
    (25, 1024, 1130, 1036, "7ec0dd60db0862da345a031e2d27b837c9a990a3e5159f4b3af8d4a4ec91622c"),
    (31, 4096, 4502, 4093, "4c3def127312e6082ee401d3854fa074f6227d817a48b2fdd264b6ab4605c868"),
    (35, 8192, 8743, 7911, "47a7d045ac6e6ebb049091273d37d7fb066c46a4f5c19e19f2ba7a561ad87c35"),
)


@dataclass
class Work:
    rows: int = 0
    minima: int = 0
    points: int = 0


def root_one(n, bits):
    """Lift an odd square root congruent to 1 modulo 4, up to 2^(bits+1)."""
    assert n % 8 == 1 and bits >= 3
    r = 1
    for j in range(3, bits+1):
        if (n-r*r) & (1 << j):
            r += 1 << (j-1)
    assert (r*r-n) % (2 << bits) == 0
    return r


def progression(modulus, step, offset, left, right, first, last, work):
    """All pairs with a = offset + step*b mod modulus in the specified box."""
    intervals = [(first, last)]
    inverse = None
    while intervals:
        lo, hi = intervals.pop()
        if lo > hi:
            continue
        start = (offset+step*lo-left) % modulus
        low = minimum(modulus, step, start, hi-lo+1)
        work.minima += 1
        if left+low > right:
            continue
        if inverse is None:
            common = gcd(step, modulus)
            period = modulus//common
            inverse = pow(step//common, -1, period)
        b = lo+((low-start)//common*inverse) % period
        assert lo <= b <= hi
        for a in range(left+low, right+1, modulus):
            yield a, b
        intervals.append((lo, b-1))
        intervals.append((b+1, hi))


def circle(target, cap, bits, work):
    """x=1 mod 4 is signed, y positive. Both absolute coordinates are at most cap."""
    base = 1 << bits
    half = base//2
    target %= base*base
    scale = root_one(target, bits)
    for w in range(0, half, 2):
        work.rows += 1
        unit = scale*pow(1+w*w, -1, base) % base
        r = (1-w*w)*unit % base
        s = 2*w*unit % base
        inverse = pow(r, -1, half)
        distance = target-r*r-s*s
        assert r % 4 == 1 and s % 4 == 0
        assert distance % (2*base) == 0
        offset = distance//(2*base)*inverse % half
        step = -s*inverse % half
        left, right = -((cap+r)//base), (cap-r)//base
        first, last = int(s == 0), (cap-s)//base
        for a, b in progression(half, step, offset, left, right, first, last, work):
            x, y = r+base*a, s+base*b
            work.points += 1
            yield abs(x), y


def proth(m, size, bits):
    assert m % 2 == 1 and 2*bits <= m and 3*size-1 < 1 << m
    top = 1+((3*size-1) << m)
    work = Work()
    flags = bytearray(size)
    represented = primitive = 0
    for x, y in circle(1, isqrt(top), bits, work):
        h, rem = divmod(x*x+y*y-1, 1 << m)
        if rem or h % 3 != 2 or h >= 3*size:
            continue
        represented += 1
        if gcd(x, y) == 1:
            flags[h//3] ^= 1
            primitive += 1
    return flags, represented, primitive, work


def compare():
    for m, size, pairs, coprime, digest in CHECKS:
        bits = min(m//2, (m+(3*size-1).bit_length()+2)//3)
        start = process_time()
        flags, represented, primitive, work = proth(m, size, bits)
        elapsed = process_time()-start
        assert (represented, primitive) == (pairs, coprime)
        assert sha256(flags).hexdigest() == digest
        start = process_time()
        expected = bytearray()
        for t in range(size):
            n = 1+((2+3*t) << m)
            expected.append(pow(3, (n-1)//2, n) == n-1)
        direct = process_time()-start
        assert flags == expected
        print("m, size, b, primes", m, size, bits, sum(flags), work,
              "sweep and Proth CPU seconds", round(elapsed, 6), round(direct, 6))


def octics():
    work = Work()
    hits = []
    for t in range(-52, 47, 14):
        n = value(t)
        bits = (n.bit_length()+2)//3
        found = []
        for x, y in circle(n, isqrt(n), bits, work):
            if x*x+y*y == n and gcd(x, y) == 1:
                found.append((x, y))
        assert len(found) == len(set(found))
        if len(found) % 2:
            hits.append(t)
        assert len(found) % 2 == fmpz(n).is_prime()
    assert hits == [-38, 4, 32, 46]
    print("Octic hits from signed inputs", hits, work)


def exhaustive():
    """Check every emitted pair and every row count, including tied minima."""
    for bits in range(3, 8):
        base = 1 << bits
        cap = 2*base+3
        table = {}
        for x in range(1, cap+1, 2):
            for y in range(4, cap+1, 4):
                table.setdefault((x*x+y*y) % (base*base), []).append((x, y))
        for residue in range(1, base*base, 8):
            work = Work()
            found = sorted(circle(residue, cap, bits, work))
            assert found == table.get(residue, [])
            assert work.rows == base//4 and work.minima <= work.rows+2*work.points
        print("Every circle residue passed at b", bits)


def classes():
    """Group by the exact low-word collision formula, without constructing N."""
    labels = load_mask()
    assert int(labels.sum()) == 5_504_563
    k = 3*R+3
    for power in range(24, 9, -2):
        width = 1 << power
        if power == 16:
            labels = labels.astype(np.uint16)
        for offset in range(width, len(labels), width):
            part = labels[offset:offset+width]
            labels[:len(part)] += part
        labels = labels[:width]
        assert labels.sum() == 5_504_563
        if power == 24:
            assert np.count_nonzero(labels == 2) == 429_508
        print("Octic b, residue classes, largest class",
              (k+1+power)//2, np.count_nonzero(labels), labels.max())


def geometry(bits):
    """Count lattice directions with short vectors independently of the point scan."""
    base = 1 << bits
    half = base//2
    small = isqrt(base//18)
    slopes = np.zeros(half//4, dtype=np.uint8)
    bad = 0
    for w in range(0, half, 2):
        step = -2*w*pow(1-w*w, -1, half) % half
        assert step % 4 == 0
        slopes[step//4] += 1
        for j in range(1, small+1):
            u = step*j % half
            if min(u, half-u) <= small:
                bad += 1
                break
    assert np.all(slopes == 2)
    assert bad <= 2*small**2+small < base//8
    print("b, short-vector rows, bound, total rows", bits, bad, 2*small**2+small, base//4)


def rank_check(bits):
    """Independent high/low splices for the first circle congruence."""
    base = 1 << bits
    d = 1 << ((bits+1)//2)
    h = d//4
    assert bits % 2 == 1 and d*d == 2*base
    cols = []
    for k in range(1, h, 2):
        a = (-k*k+d//2) % d-d//2
        b = -(a+k*k)//d*pow(k, -1, h) % h
        cols.append((a, b))
    table = []
    for k in range(1, h, 2):
        row = []
        for a, b in cols:
            x, y = 1+base*a, d*k+base*b
            norm = x*x+y*y
            assert 3*norm < 2*base**3
            row.append(int(norm % (base*base) == 1))
        table.append(row)
    rank = nmod_mat(table, 2).rank()
    assert all(bit == (i == j) for i, row in enumerate(table) for j, bit in enumerate(row))
    assert rank == d//8
    print("b, spliced entries, intermediate rank", bits, rank**2, rank)


def limits():
    # Exponents and archived masks only. No full-sized powering or coefficient scan.
    k = 3*R+3
    digits = 8*R+237
    width = (digits+2)//3
    assert width+1 <= k < 2*width
    half = (8*R+220)//2
    assert half > k+25
    assert 2*half-(k+25) == 207_620_562
    print("Octic bound, row exponent per target", digits, width-2)
    packed = mask_check()
    assert packed.bit_length() <= COUNT and packed & 3 == 0
    digits = EXPONENT+(3*COUNT-1).bit_length()
    width = (digits+2)//3
    assert 2*width <= EXPONENT and 3*width == digits
    assert 1 << 28 > 3*COUNT and 3*(3*COUNT-1) > 2*(1 << 28)
    assert width % 2 == 1 and (width+1)//2-3 == 55_365_470
    assert (digits-1)//2 == 166_096_417
    # The rounding loss in X² / 2^(3W) is below 2^-28.
    assert digits//2 > 29 and 16*(3*COUNT-2) > 11*(1 << 28)
    assert Fraction(1, 18*512) < (Fraction(1, 8)-Fraction(1, 9))**2
    for u in (Fraction(1, 18), Fraction(1, 4)):
        assert 1/(16*u)+4*u < Fraction(11, 8)
    for u in (Fraction(1, 4), Fraction(1)):
        assert 1/(4*u)+u < Fraction(11, 8)
    assert width-2 == 110_730_943
    print("Proth bit bound, minimum work exponent across cuts", digits, width-2)


def spacing(m, size):
    """Use the actual rectangle for every permitted binary spacing."""
    top = 1+((3*size-1) << m)
    width = (top.bit_length()+2)//3
    cap = isqrt(top)
    assert 16*cap**2 > 11 << (3*width)
    costs = []
    for bits in range(3, m//2+1):
        modulus = 1 << (2*bits-1)
        if bits < width:
            # Each y has a signed x class repeating every B²/2.
            points = (cap//4)*((2*cap+1)//modulus)
            if points > 1 << (width+3):
                continue
        work = Work()
        for _ in circle(1, cap, bits, work):
            pass
        assert max(work.rows, work.points) >= 1 << (width-2)
        costs.append((work.rows+work.points, bits))
    cost, best = min(costs)
    assert cost < 1 << (width+3)
    print("m, best b, rows plus points, guaranteed floor", m, best, cost, 1 << (width-2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    exhaustive()
    compare()
    octics()
    classes()
    for bits in (10, 14, 18):
        geometry(bits)
    for bits in (11, 15, 19, 21):
        rank_check(bits)
    for m, size in ((27, 1024), (33, 8192)):
        spacing(m, size)
    limits()
