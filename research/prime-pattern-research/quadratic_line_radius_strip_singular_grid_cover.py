"""Accepted joint minors for a long binary grid prefix, small arithmetic only."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod
from random import Random

from flint import fmpz


def stock(low, high):
    # Count all primes, then remove the residue seven modulo 24 by Brun-Titchmarsh.
    lower = F(2**high, high)/F(".694")-F("1.25506")*2**low/(low*F(".693"))
    removed = F(2*(2**high-2**low), 8)/((high-1-5)*F(".693"))
    return int(lower-removed)


def production():
    n, y = 2**22, 2**25
    u_bits, b_bits, cut = 166_098_000, 166_097_000, 83_048_500
    size = 28*(n-1)
    vector = size//2
    shifts, extra, cap = 24_000_000, 512, 20_000_000
    crt = 2*82*extra
    margin = min(cut, b_bits-cut, u_bits-cut)-shifts-vector
    assert stock(25, 28) > n+1 and stock(80, 82) > vector+25+extra
    assert size < b_bits-200 and margin > 300 and 24+b_bits+300 < u_bits
    assert 46+1+vector+shifts < cut and size+cap+200 < b_bits
    assert 332_192_854+vector+1 < 2**29
    assert shifts-crt > 800_000*28+200
    assert n-1 < y//8 and 2**5 > 24
    delta = 1/(2*(25*F(".693"))**2)
    assert F(cap, 25)*(1+delta)/(1-delta) < F("2.7")**14
    # Rounded losses include exceptional p^2, the extra-prime tail and boundaries.
    good = F(1, 2**24)*(1-F(1, 8)-F(15, 129))-F(1, 2**100)
    assert good > F(1, 2**25)
    tail_exponent = 3*(n-1)-25*800_000
    assert tail_exponent < -200
    assert (1+F(1, 2**100))*F(8, 5)+F(1, 2**200) < 2
    good_lift_bits = 4*(n-1)+26
    assert shifts-crt > cap+200 and cap-extra-32 > good_lift_bits
    exponent = extra-54-2*128
    assert exponent == 202
    print("Prime stock, product bits, vector bits, carry slack", stock(25, 28),
          size, vector, margin)
    print("CRT cap, coincidence tail exponent, lift loss exponent, ranks",
          crt, tail_exponent, good_lift_bits, exponent, exponent-2)
    print("Lower exponents in years at 320 GB/s",
          [k-(8*320*10**9*365*86400).bit_length() for k in (exponent, exponent-2)])


def colors():
    # A red and blue test for each of two linear restrictions at the same prime.
    p = 5
    total = second = 0
    for one, two in product(range(1 << p), repeat=2):
        good = 0
        for x, y in product(range(p), repeat=2):
            if not (one >> x & 1) or one >> ((y+1) % p) & 1:
                continue
            if two >> (2*x % p) & 1 and not (two >> ((2*y+3) % p) & 1):
                good += 1
        total += good
        second += good**2
    eligible = sum(x != (y+1) % p and 2*x % p != (2*y+3) % p
                   for x, y in product(range(p), repeat=2))
    assert F(16*total, 2**(2*p)) == eligible
    normalized = F(16**2*second, p**4*2**(2*p))
    assert normalized <= (1+F(3, p))**2
    overlap = sum(4**((d % 5 == 0)+(d % 11 == 0)) for d in range(55))
    assert F(overlap, 55) == (1+F(3, 5))*(1+F(3, 11))
    print("Colorings, eligible cells, normalized second moment, coincidence mean",
          2**(2*p), eligible, normalized, F(overlap, 55))


PRIMES = (5, 11, 13)
CUT = 2**40


def kernel(indices):
    limit = isqrt(prod(PRIMES))
    choices = range(-limit, limit+1)
    admissible = ((x, y) for x, y in product(choices, repeat=2)
                  if (x or y) and all((x+i*y) % p == 0
                                      for p, i in zip(PRIMES, indices[1:])))
    return min(admissible, key=lambda pair: max(map(abs, pair)))


def example(d, R, a, stats):
    D, m = 2**d, 3*2**d
    X = m*2**82
    C, T = X+D*(2*pow(D, -1, 3) % 3)-1, 2*X+m
    indices = [a+j*R for j in range(4)]
    x, y = kernel(indices)
    z = x+a*y
    assert z and all(i % p for i, p in zip(indices[1:], PRIMES))
    qs = [q for q in (17, 19, 23, 29, 37, 41) if z % q][:2]
    stock_product = prod(PRIMES)
    Q = prod(q*q for q in qs)
    weights = [Q//(q*q)*pow(Q//(q*q), -1, q*q) for q in qs]
    random = Random(100*d+10*R+a)

    def middle():
        return random.randrange(CUT//4, CUT//2)

    for _ in range(8):
        u0, b0 = middle()+CUT*middle(), middle()+CUT*middle()
        b0 += next(t for t in range(stock_product)
                   if all((C+m*u0+i*(T+m*(b0+t))) % p == 0
                          for i, p in zip(indices[1:], PRIMES)))
        base, step = C+m*u0, T+m*b0
        determinant = y*base-x*step
        if gcd(determinant, Q) != 1:
            continue
        fixed = base+a*step
        residues = [(random.randrange(q*q), random.randrange(q*q)) for q in qs]

        def point(low, high):
            t = low+CUT*high
            return base+m*x*t, step+m*y*t

        def admissible(low, high):
            first, stride = point(low, high)
            if gcd(first, stride) != 1:
                stats["gcd rejects"] += 1
                return False
            for i, p in zip(indices[1:], PRIMES):
                if (first+i*stride) % (p*p) == 0:
                    stats["square rejects"] += 1
                    return False
            return True

        selected = []
        for word in range(4):
            low_residue = high_residue = 0
            for j, (q, weight, pair) in enumerate(zip(qs, weights, residues)):
                bit = word >> j & 1
                low_residue += weight*pair[bit]*pow(m*z, -1, q*q)
                high_residue += weight*(q-fixed-pair[1-bit])*pow(m*z*CUT, -1, q*q)
            for _ in range(8192):
                low = low_residue % Q+Q*random.randrange(256)
                high = high_residue % Q+Q*random.randrange(256)
                if not admissible(low, high):
                    continue
                first, stride = point(low, high)
                if not fmpz(first+a*stride).is_prime():
                    continue
                if all(admissible(low, h) and admissible(l, high) for l, h in selected):
                    selected.append((low, high))
                    break
            else:
                break
        if len(selected) == 4:
            break
    else:
        raise AssertionError("No four-orientation minor at the prescribed settings")

    last = indices[-1]
    constant = ((base+last*step-7)//m, R*(step//m))
    slope = (x+last*y, R*y)
    carries = Counter()
    for r, (low, _) in enumerate(selected):
        ll = [divmod(c+s*low, CUT) for c, s in zip(constant, slope)]
        carries[tuple(q for q, _ in ll)] += 1
        for t, (_, high) in enumerate(selected):
            first, stride = point(low, high)
            assert y*first-x*stride == determinant
            assert gcd(first, stride) == 1 and X < first < stride
            for initial, v in ((u0, x), (b0, y)):
                assert divmod(initial+v*(low+CUT*high), CUT) == (
                    initial//CUT+v*high, initial % CUT+v*low)
                assert 0 <= initial+v*(low+CUT*high) < CUT**2
            actual = ((first+last*stride-7)//m, R*(stride//m))
            for value, (q, rem), s in zip(actual, ll, slope):
                assert divmod(value, CUT) == (q+s*high, rem)
            assert first+last*stride < D**3//4
            for i, p in zip(indices[1:], PRIMES):
                label = first+i*stride
                assert label % 24 == 7 and label % p == 0 and label % (p*p)
                assert isqrt(label//p)**2 != label//p
                stats["forced"] += 1
            label = first+a*stride
            if r == t:
                assert fmpz(label).is_prime()
                stats["primes"] += 1
            else:
                for j, q in enumerate(qs):
                    if (r ^ t) >> j & 1:
                        assert label % (q*q) == q and isqrt(label//q)**2 != label//q
                        stats["swaps"] += 1
            stats["cells"] += 1
    assert len(carries) <= 4
    stats["projected retained"] += max(carries.values())
    stats["minors"] += 1


if __name__ == "__main__":
    production()
    colors()
    for heights in ((47, 49), (51, 53)):
        counts = Counter()
        for height in heights:
            for jump, offset in ((1, 0), (2, 1)):
                example(height, jump, offset, counts)
        print("Heights and accepted checks", heights, dict(counts))
