"""Finite checks and cost bounds for four-factor marks on a varying norm center."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, factorial, gcd, isqrt, log, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_allproof import matches
from quadratic_line_radius_strip_singular_grid_cmdebris import COUNTS, OMISSION
from quadratic_line_radius_strip_singular_grid_cmspinbudget import HEIGHT


K = (HEIGHT-3)//2
WIDTH = 46000000
FREEZE = 1 << 17
M = WIDTH-75
U = M-17*FREEZE
SLOTS = sum(COUNTS[1:])
ERROR = F(633, 10**10)
INFLATION = F(10023, 10000)


def roots_of_two(p):
    values = [i for i in range(p) if (i*i-2) % p == 0]
    for power in (p, p**2, p**3):
        values = [a+power*b for a in values for b in range(p)
                  if ((a+power*b)**2-2) % (p*power) == 0]
    return values


def lattices(x, y, p, roots):
    first = any((x-r*y) % p**4 == 0 for r in roots)
    second = y % p == 0 and any((x-r*y) % p**3 == 0 for r in roots)
    third = x % (p*p) == y % (p*p) == 0
    assert (first or second or third) == ((2*y*y-x*x) % p**4 == 0)
    return first, second, third


def toy_marks():
    bound = 2*96**2
    counts = [0]+[1]*bound
    for _ in range(3):
        output = [0]*(bound+1)
        for d in range(1, bound+1):
            for n in range(d, bound+1, d):
                output[n] += counts[d]
        counts = output
    primes = bytearray([1])*(bound+1)
    primes[0:2] = bytes(2)
    for p in range(2, isqrt(bound)+1):
        if primes[p]:
            primes[p*p::p] = bytes((bound-p*p)//p+1)
    cubes = {p**3 for p in range(2, 27) if primes[p]}
    roots = {p: roots_of_two(p) for p in (3, 5, 7, 11, 17, 23, 31)}
    stats = Counter()
    for y in range(4, 97, 4):
        for x in range(1, isqrt(2*y*y)+1, 2):
            n = 2*y*y-x*x
            assert n % 8 == 7 and counts[n] % 4 == 0
            marked = counts[n] % 8 == 4
            hits = [lattices(x, y, p, rows) for p, rows in roots.items()]
            if not any(any(row) for row in hits):
                assert marked == (bool(primes[n]) or n in cubes)
            stats["labels"] += 1
            stats["noncoprime"] += gcd(x, y) > 1
            stats["primes"] += primes[n]
            stats["composite marks"] += marked and not primes[n]
            stats["missed by unit roots"] += any(any(row) and not row[0] for row in hits)
    for p, rows in roots.items():
        assert lattices(p*p, 2*p*p, p, rows)[2]
        for r in rows:
            x, y = p*r+p**3, p
            assert lattices(x, y, p, rows) == (False, True, False)
    print("Small four-factor marks", dict(stats))


def toy_proofs(width):
    k = 3*width+10
    d = k-width
    scale = 1 << d
    seen = set()
    stats = Counter()
    for u in range(3):
        small = (2 << width)-factorial(7)*u
        y = small*scale
        for v in range(4):
            for lag in (2, 3):
                top = isqrt(8 << (2*lag+2))
                for i in range(-top-1, top+2):
                    b = 27+90*v+(i << (width-lag))
                    x = 1+(b << (d-1))
                    n = 2*y*y-x*x
                    assert (n > 0) == (abs(i) <= top)
                    assert n % 3 and n % 5 and n % 8 == 7
                    if n <= 0 or n % 5 not in (2, 3):
                        continue
                    assert (lag, n) not in seen
                    seen.add((lag, n))
                    a = 8*small*small-b*b
                    assert n == (a << (2*d-2))-(b << d)-1
                    c = (n+1)//scale
                    assert min(c % scale, -c % scale) >= (c-1)//(scale-1)
                    prime = bool(fmpz(n).is_prime())
                    assert matches(n, 3, d, a, b) == prime
                    assert matches(n, 3, d, a, b, replay=True) == prime
                    stats["selected"] += 1
                    stats["primes"] += prime
                    stats["noncoprime"] += gcd(x, y) > 1
                    stats["negative x"] += x < 0
    print("Proof width", width, dict(stats))


def collisions():
    def missing(p, u, offsets):
        plus = {(u-i) % p for i in offsets}
        minus = {(-u-i) % p for i in offsets}
        return 2*len(offsets)-len(plus | minus)

    checks = 0
    for p in (41, 47, 71, 73, 79, 89):
        for offsets in (range(17), range(0, 34, 2), range(3, 34, 3)):
            values = [missing(p, u, offsets) for u in range(p)]
            assert sum(values) == len(offsets)**2 and max(values) == len(offsets)
            checks += len(values)
    offsets = (0, 1, 3, 6, 9)
    primes = (17, 23, 31)
    tables = [[p-2*len(offsets)+missing(p, u, offsets) for u in range(p)] for p in primes]
    total = sum(prod(row[u % len(row)] for row in tables) for u in range(prod(primes)))
    assert total == prod((p-len(offsets))**2 for p in primes)
    print("Local cases and CRT period", checks, prod(primes))


def bounds():
    depth = K-WIDTH
    assert depth > 2*WIDTH+7 and 3*(depth-1) > HEIGHT and K+2 <= 2*depth-4
    assert WIDTH % 4 == 0 and (1+27*pow(2, depth-1, 5)) % 5 == 0
    assert 4*(U-128) > 2*M+14
    assert M+U-((HEIGHT+3)//4) > 6000000
    raw = 0
    for lag, size in zip((22, 22, 21, 20, 20), COUNTS[1:]):
        unit = 1 << (lag+1)
        top = isqrt(8*unit*unit)
        assert (F(top, unit)+F(1, 1 << 60))**2+F(1, 1 << 22) < 2*(2-F(1, 1 << 75))**2
        assert (F(top+1, unit)-F(1, 1 << 60))**2 > 8
        step = pow(2, K-lag-1, 5)
        assert sum((top-i)//5+(top+i)//5+1 for i in range(5)
                   if (i*step) % 5 in (0, 1, 4)) == size
        raw += 2*top+1
    mask_seconds = (5*FREEZE//4)*32e-6+raw*1e-8+(2.77*raw+5*FREEZE//2)*5e-8
    assert mask_seconds < 27
    upper = SLOTS*(F(5, 3*FREEZE**3)+F(11, 1 << 128)+F(5, 1 << 256))
    assert upper < ERROR
    assert 17*(23*F(694, 1000)+F(34, FREEZE-34)) < 272
    assert 3*272*2 < 2049 and U-40*2048 > 2048
    exponent = F(289, FREEZE-34)+F(K+2, 40*((1 << 40)-2))
    assert (1+F(1, 1 << 100))/(1-exponent) < INFLATION
    print("Raw positions, mask seconds, mark and wheel upper bounds",
          raw, mask_seconds, float(upper), float(1/(1-exponent)))


def price():
    bits = 40
    bound = ceil(2**(bits-7)+(2**(bits-1)+4.144*2**(bits/2))/((bits-5)*log(2)))
    chunks = ceil((WIDTH+4)/7000000)
    micros = 2*(2*chunks+1)+2
    sieve = (micros*1e-6*bound+1e-8*2**39+5e-8*(2*bound+363*2.77)+1)/86400
    proof = [2*((HEIGHT+7*WIDTH+13)*.0066899224+(HEIGHT+19*WIDTH+38)*linear)
             *HEIGHT/332192847/86400 for linear in (0, .001)]
    days = [(365-75-1/24-sieve-cost)/24 for cost in proof]
    print("Prime count, microseconds, sieve, proof, days", bound, micros, sieve, proof, days)
    for delta in (672, 1024):
        assert WIDTH >= 4096*delta+1024
        value = 0.
        for i in reversed(range(5)):
            size = COUNTS[i+1]
            lower = .95*3.6999*size/(HEIGHT*log(2))
            pair = 1.05*(3.7003/(99999999*log(10)))**2*(size**2+3*size/.0665848**2)*(1+3e-12)
            rate = 1 if i == 0 else 40/49
            assert 4*value <= 3*rate
            base = OMISSION[max(2, i+1)]*(39/40)**16*(288/delta)
            lost = base*(1 if i == 0 else 22/21)*float(INFLATION)+2**-490
            value += (rate-value)*(lower-pair)-lost
        print("Delta, floor before and after mark error", delta, value-.002, value-.002-float(ERROR))


if __name__ == "__main__":
    toy_marks()
    toy_proofs(20)
    toy_proofs(24)
    collisions()
    bounds()
    price()
