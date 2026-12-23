"""Split-prime wheel, one-power certification and projected theta coefficients."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_transfer import smooth_constant
from grid_strip_holdout import small_primes

LIMIT = 153_000_000
STRIP = 83_048_420
ROTATED = 83_048_600
BITS = 332_192_810


def product(values):
    while len(values) > 1:
        pairs = [values[i]*values[i+1] for i in range(0, len(values)-1, 2)]
        values = pairs + ([values[-1]] if len(values) % 2 else [])
    return values[0]


def split_product(limit):
    """Segmented sieve of primes 4r+1. Start each strike at p²."""
    base = list(small_primes(isqrt(limit)))[1:]
    step = 1 << 19
    end = (limit-1)//4+1
    partial = []
    count = 0
    for low in range(1, end, step):
        high = min(low+step, end)
        flags = np.ones(high-low, np.uint8)
        for p in base:
            first = (p*p-1)//4
            if first >= high:
                break
            if first < low:
                first = low+(first-low) % p
            flags[first-low::p] = 0
        primes = (4*(np.flatnonzero(flags)+low)+1).tolist()
        count += len(primes)
        partial.append(product([fmpz(prod(primes[i:i+128])) for i in range(0, len(primes), 128)]))
    return count, product(partial)


def separation(square, bits, denominator_bits=120, precision=384, gap=280):
    """Certify the distance to every rational up to the given denominator."""
    bound = 1 << precision
    top = int((square >> (bits-precision)) & (bound-1))
    target = Fraction(top, bound)
    closest = target.limit_denominator(1 << denominator_bits)
    distance = abs(target-closest)-Fraction(1, bound)
    assert distance > Fraction(1, 1 << gap)
    print("Modulus bits, prefix, exact best denominator",
          bits, hex(top), closest.denominator)


def scale():
    start = process_time()
    count, wheel = split_product(LIMIT)
    ell0 = smooth_constant()
    ell = wheel*ell0
    m = BITS-2*ell.bit_length()
    print("Split primes, wheel/L bits, m, CPU",
          count, wheel.bit_length(), ell.bit_length(), m, round(process_time()-start, 3))
    assert (count, wheel.bit_length(), ell.bit_length(), m) == (4_301_294, 110_344_058, 110_486_801, 111_219_208)
    assert m % 2 == 0 and BITS+66+56-3*m < -280
    assert BITS//2+33+56-2*STRIP < -280
    assert m < 2*STRIP <= 2*m-2
    assert (BITS+8)*arb(2).log()/arb(10).log() > 100_000_002
    assert (BITS+66)*arb(2).log()/arb(10).log() < 100_000_021
    square = ell*ell
    separation(square, m)
    separation(square, 2*STRIP-m)
    assert BITS//2+33+56+64-2*ROTATED < -500
    assert m < 2*ROTATED <= 2*m-2
    separation(square, 2*ROTATED-m, 184, 640, 500)
    print("Including certificates CPU", round(process_time()-start, 3))
    return ell0, ell, m


def check_examples(ell0, ell, m):
    """Independent sieve of all odd numbers, retaining two test residues."""
    cases = [(153_000_121, 1_148_990_125, 1), (153_000_637, (6*3_525_467+1)**2, 3_525_467)]
    modulus = prod(p for p, _, _ in cases)**2
    start = process_time()
    count, residue = 0, int(ell0 % modulus)
    step = 1 << 20
    base = list(small_primes(isqrt(LIMIT)))[1:]
    for low in range(0, LIMIT//2, step):
        high = min(low+step, LIMIT//2)
        flags = np.ones(high-low, np.uint8)
        if low == 0:
            flags[0] = 0
        for p in base:
            first = (p*p-1)//2
            start_at = first if first >= low else low+(first-low) % p
            flags[start_at-low::p] = 0
        split = (4*np.flatnonzero(flags[::2])+2*low+1).tolist()
        count += len(split)
        for q in split:
            residue = residue*q % modulus
    assert count == 4_301_294 and residue == ell % modulus
    for p, num, den in cases:
        factor = residue*num*pow(den, -1, p*p)
        test = (1+pow(2, m, p*p)*factor**2) % (p*p)
        assert test % p == 0 and test != 0
    print("Odd sieve count and two independent example residues checked. CPU",
          round(process_time()-start, 3))


def triple(p):
    """Primitive direction A odd, B even with A²+B²=p²."""
    x, y = p, int(fmpz(p-1).sqrtmod(p))
    while y*y > p:
        x, y = y, x % y
    u = isqrt(p-y*y)
    assert u*u+y*y == p
    a, b = abs(u*u-y*y), 2*u*y
    assert a*a+b*b == p*p and a % 2 and b % 4 == 0
    return a, b


def positions(p, root, ell0):
    for position in (root, p-root):
        for j in range(position, 1 << 33, p):
            if j >= 289 and gcd(j, 6) == 1 and int(ell0 % j)**2 % j == 0:
                yield "smooth", j, j, 1
        # 36d²+(12-position)d+1=0, with 0<d<2^27<p.
        discriminant = ((position-12)**2-144) % p
        if pow(discriminant, (p-1)//2, p) == p-1:
            continue
        v = int(fmpz(discriminant).sqrtmod(p))
        for shift in {v, -v}:
            d = ((position-12+shift)*pow(72, -1, p)) % p
            if 1 <= d < 1 << 27 and gcd(d, 6) == 1 and ell0 % d == 0 and ell0 % (6*d+1) == 0:
                yield "gaussian", d, (6*d+1)**2, d


def mask(ell0, ell, m):
    start = process_time()
    primes = [q for q in range(LIMIT+1, LIMIT+20_001, 4) if fmpz(q).is_prime()]
    modulus = prod(primes)**2
    common = int(ell % fmpz(modulus))
    hits = {}
    schedule = ["prime,A,B,root,smooth,gaussian"]
    for p in primes:
        a, b = triple(p)
        scale = common*pow(2, m//2, p*p) % (p*p)
        root = a*pow(b*scale, -1, p) % p
        assert (scale*scale*root*root+1) % p == 0
        counts = {"smooth": 0, "gaussian": 0}
        for family, label, numerator, denominator in positions(p, root, ell0):
            counts[family] += 1
            x = scale*numerator*pow(denominator, -1, p*p) % (p*p)
            assert (x*x+1) % p == 0
            signs = [s for s in (-1, 1) if (a-s*b*x) % p == (b+s*a*x) % p == 0]
            assert len(signs) == 1
            hits.setdefault((family, label), []).append((p, a, b, signs[0], (x*x+1) % (p*p)))
        schedule.append(f"{p},{a},{b},{root},{counts['smooth']},{counts['gaussian']}")
    for family in ("smooth", "gaussian"):
        labels = [label for label in hits if label[0] == family]
        print(family, "removed, first example", len(labels),
              (labels[0], hits[labels[0]]) if labels else None)
    digest = sha256()
    for (family, label), rows in sorted(hits.items()):
        for p, a, b, sign, residue in rows:
            digest.update(f"{family},{label},{p},{a},{b},{sign},{residue}\n".encode())
    count = sum(len(rows) for rows in hits.values())
    assert len(primes) == 543 and count == len(hits) == 5051
    assert all(rows[0][-1] != 0 for rows in hits.values())
    print("Prime directions, incidences, distinct labels, surviving labels, CPU",
          len(primes), count, len(hits), 700_755_298-len(hits), round(process_time()-start, 3))
    print("Mask SHA-256", digest.hexdigest())
    return "\n".join(schedule)+"\n"


def reduced():
    count, ell = split_product(13)
    assert count == 2 and ell == 65
    m = 12
    verified = marked = prime = 0
    for j in (1, 5, 7, 11, 13):
        x0 = int(ell)*j*(1 << (m//2))
        n = 1+x0*x0
        r = 1 << m
        assert (x0*x0//r) % r > n//(r*r)+1
        assert bool(fmpz(n).is_prime()) == (pow(3, n//2, n) == n-1)
        prime += int(fmpz(n).is_prime())
        points = []
        for x in range(1, x0+1, 2):
            y = isqrt(n-x*x)
            if y*y == n-x*x:
                points.extend((s*x, t*y) for s in (-1, 1) for t in (-1, 1))
        for p in small_primes(250):
            if p % 4 != 1:
                continue
            a, b = triple(p)
            active = [(x,y) for x,y in points if 0 < a*x+b*y <= isqrt(p*x0)]
            assert len(active) == int(n % p == 0)
            assert all(a*x+b*y == p for x,y in active)
            verified += 1
            marked += len(active)
    print("Reduced Euler primes, signed strips, marks", prime, verified, marked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    reduced()
    data = scale()
    schedule = mask(*data)
    assert schedule == Path(__file__).with_suffix(".csv").read_text()
    check_examples(*data)
