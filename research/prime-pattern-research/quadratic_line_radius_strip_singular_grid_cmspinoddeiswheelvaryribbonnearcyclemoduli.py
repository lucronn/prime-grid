"""Tiny independent checks of the modular advice calculation on the dyadic cube."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod


WHEEL = 15
D = 1 << 10
STEP = 2*D*WHEEL
BASE = 23*D-1
SIEVE = {1: 6, 7: -5, 11: -4, 77: 2}


def norm(x, y):
    return 4*x*x+3*y*y


def local(p):
    hits = sum(norm(x, y) % p == 0 for x in range(p) for y in range(p))
    chi = 1 if p % 3 == 1 else -1
    assert hits == (1+chi)*p-chi
    return Fraction(hits, p*p)


def odd_classes():
    stats = Counter()
    f = {1: Fraction(1), 7: local(7), 11: local(11)}
    f[77] = f[7]*f[11]
    signed = Counter()
    for i, j in product(SIEVE, repeat=2):
        signed[lcm(i, j)] += SIEVE[i]*SIEVE[j]
    wheel_count = sum(norm(x, y) % WHEEL == 1 for x, y in product(range(WHEEL), repeat=2))
    assert wheel_count == 36
    for odd in (1, 3, 5, 7, 9, 11, 21, 25, 35, 49, 77, 121):
        modulus = WHEEL*odd
        inverse = pow(2*D, -1, odd)
        count = Counter()
        ys = [[] for _ in range(WHEEL)]
        for y in range(modulus):
            ys[3*y*y % WHEEL].append(3*y*y)
        for x in range(modulus):
            for yy in ys[(1-4*x*x) % WHEEL]:
                residue = (4*x*x+yy-BASE)//WHEEL*inverse % odd
                count[residue] += 1
        assert sum(count.values()) == wheel_count*odd**2
        stats["wheel points"] += sum(count.values())
        for t in (0, 2):
            uniform = Counter()
            weighted = wrong = 0
            for r in range(odd << t):
                raw = count[r % odd]
                values = {}
                for d in SIEVE:
                    shared = gcd(d, odd)
                    outside = d//shared
                    values[d] = raw*f[outside] if (BASE+STEP*r) % shared == 0 else 0
                    uniform[d] += values[d]
                majorant = sum(signed[d]*values[d] for d in SIEVE)
                assert majorant >= 0
                mass = (0, 1, 2, 2, 1)[r % 5]
                weighted += mass*majorant
                wrong += mass*raw*sum(signed[d]*f[d] for d in SIEVE)
                stats["cells"] += 1
            for d in SIEVE:
                assert uniform[d] == (1 << t)*wheel_count*odd**2*f[d]
                stats["density checks"] += 1
            upper = 2*sum(uniform[d]*signed[d] for d in SIEVE)
            assert 0 <= weighted <= upper
            stats["unequal masses"] += weighted < upper
            stats["wrong independence"] += wrong != weighted
    assert stats["wrong independence"]
    print("odd counts", dict(stats))


def affine(x, y, start, r, modulus, slope, intercept, bits):
    """Test an arbitrary dyadic conic and odd progression, before reading the quotient."""
    even = modulus & -modulus
    odd = modulus//even
    base = BASE+STEP*(start+r)
    if (norm(x, y)-base) % (WHEEL*odd):
        return False
    divisor = gcd(slope, 1 << bits)
    if (x-intercept) % divisor:
        return False
    length = (1 << bits)//divisor
    inverse = pow(slope//divisor, -1, length)
    c = STEP*modulus*inverse//divisor
    assert c % 8 == 0
    target = base-c*intercept+c*c//16
    return (norm(x-c//8, y)-target) % (2*D*even*length) == 0


def conics():
    stats = Counter()
    for x in range(1, 256, 2):
        for y in range(1, 8192, 2):
            index, rem = divmod(norm(x, y)-BASE, STEP)
            if rem or index < 0:
                continue
            stats["pairs"] += 1
            for modulus in (1, 6, 7, 10, 14, 15, 21, 22, 33, 44):
                start = 128*(index//128)
                z, cell = divmod(index-start, modulus)
                for r in range(modulus):
                    for slope in (-4, -1, 0, 1, 2, 3, 8):
                        bits = 2+(r+x) % 4
                        intercept = 5*r+3
                        truth = r == cell and (x-slope*z-intercept) % (1 << bits) == 0
                        assert affine(x, y, start, r, modulus, slope, intercept, bits) == truth
                        stats["tests"] += 1
                        stats["hits"] += truth
                        stats["unit slope hits"] += truth and slope % 2 != 0
    assert stats["unit slope hits"] and stats["hits"] > stats["unit slope hits"]
    print("conic controls", dict(stats))


def adaptive():
    """Nonuniform branch moduli, checked on one whole integer period."""
    branches = (5, 7, 11, 20, 28, 44)
    period = lcm(6, *branches)
    leaves = Counter()
    local = {}
    for prime_power in (3, 25, 7, 11):
        local[prime_power] = Counter(norm(x, y) % prime_power
                                     for x, y in product(range(prime_power), repeat=2))
    for index in range(period):
        branch = branches[index % 6]
        modulus = lcm(6, branch, 3)
        leaves[modulus, index % modulus] += 1
    assert all(count*modulus == period for (modulus, _), count in leaves.items())
    assert sum(Fraction(1, q) for q, _ in leaves) == 1
    odd_part = period//(period & -period)
    totals = Counter()
    for index in range(period):
        value = BASE+STEP*index
        pairs = prod(hist[value % m] for m, hist in local.items())
        for d in SIEVE:
            if value % d == 0:
                totals[d] += pairs
    weighted = uniform = 0
    for modulus, residue in leaves:
        even = modulus & -modulus
        odd = modulus//even
        mass = (1, 2, 0, 2)[residue % 4]
        raw = Counter()
        for r in range(residue % odd, odd_part, odd):
            value = BASE+STEP*r
            pairs = prod(hist[value % m] for m, hist in local.items())
            for d in SIEVE:
                if value % d == 0:
                    raw[d] += pairs
        square = sum(SIEVE[i]*SIEVE[j]*raw[lcm(i, j)] for i, j in product(SIEVE, repeat=2))
        assert square >= 0
        uniform += Fraction(square, even)
        weighted += Fraction(square*mass, even)
    direct = sum(SIEVE[i]*SIEVE[j]*totals[lcm(i, j)] for i, j in product(SIEVE, repeat=2))
    assert uniform*(period//odd_part) == direct and 0 < weighted < 2*uniform
    print("adaptive period, leaves, mass ratio", period, len(leaves), weighted/(2*uniform))


def physical():
    k = 166096404
    r = 2*k//3+64
    t = k-r-1
    assert r == 2*t+194 == 110731000
    assert 3**24 < 1 << 39
    assert 3**24*2**(11+24+4+116) < 2**194
    assert t+8712-r < -1000
    assert 3*(14*1024)**2 > 32*(4*1024+5*26)**2
    assert 4*124574052 == 3*k+6996 and 3*110732293 == 2*k+4071
    assert k-2*(k//2-160)-397 == -77
    for b, cap in ((100, 70), (10**6, 76), (12*10**6, 1271)):
        h = (k-3*b-4*32000000-4096)//8
        assert h >= 261538
        assert (2**70+1)*2*k < 2**70*cap*(h-3)
        assert 2*(2300+56+64000000+4*h-449)+b-k-2047 < -2*(b+1100)
        print("retained bits, sieve exponent, cap", b, h, cap)
    assert 2*918*1271 < 1000*2**12
    assert 2*918*70 < 1000*2**8


if __name__ == "__main__":
    physical()
    odd_classes()
    conics()
    adaptive()
