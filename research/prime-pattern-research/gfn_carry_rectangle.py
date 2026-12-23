"""Carry-through of a transformed square under a shared midpoint table."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt, log2, prod

from gmpy2 import mpz, powmod

from gfn_axis_convolution import DRAW, N, fields, fold, multiply
from gfn_grid_t4 import CASES, divisor


SLOTS = 1_578_221*333_192_839+3_143_905*(1 << 20)


def projections(primes):
    assert SLOTS < 2**49
    assert 65*(DRAW-32) > 64*(DRAW+3)
    assert 2*64*34 > 65**2
    series = sum(F(1, factorial(k)) for k in range(12))
    assert F(271, 100) < series < series+F(2, factorial(12)) < F(2718282, 10**6)
    assert 2719**3 < 21*1000**3 and 2718282**384 < (1 << 554)*10**(6*384)
    assert 271**88 > (1 << 126)*100**88
    assert 65**45 > 2*64**45
    assert (1+2**94)**16 < (1+2**88)*2**(94*16-88)
    assert len(primes) == 5
    print("Internal slots upper bound", SLOTS)
    for m in (8, 16):
        length = N//m
        # A simultaneous balanced partition exists by the bounded-sum inequality.
        assert (length//8)*4-isqrt(max(primes))-1 > 4*8000
        assert 2*(4000-3000)**2 >= 250*8000
        assert 2*m*max(primes) < 2**250
        assert 3000 > 88*34
        literal = movable = F(0)
        pieces = []
        for q in primes:
            assert (q-1) % (2*length) == 0 and (q-1) % (2*N)
            degree = 1
            while pow(q, degree, 2*N) != 1:
                degree += 1
            assert m % degree == 0
            components = m//degree
            pieces.append(components)
            # Round up 2^(components/2) if there is one factor.
            root = 1 << ((components+1)//2)
            step = 21*(1+F(1, 2**88))*root/q**(m//2)
            literal += SLOTS*length*step
            movable += SLOTS*length*step*m*(q-1)
        print("Width, components, literal and all monomials, log2",
              m, pieces, float(literal), float(movable), log2(literal), log2(movable))
        assert movable < (F(1, 1000) if m == 8 else F(1, 2**105))
    for degree, central in ((N, N//16), (N//8, 5*N//8), (N, 5*N//8)):
        count = (central*degree+N-1)//N
        third = count//3
        # Maximum incoming atom <2^(-1/45) on a central coordinate.
        bits = third//45-1-554-49-3-21-31
        assert bits > 0
        print("Degree, central, available sites, campaign bits, 52-bit edits",
              degree, central, count, bits, (bits-1)//52)
    for total, step in ((112524.879600, 107220.353782), (113642.206628, 108304.9971)):
        weight = step/total*26063840/143396040/11
        print("One field forward fraction, coverage for one percent", weight, .01/weight)


def plus(x, y, q):
    return tuple((a+b) % q for a, b in zip(x, y, strict=True))


def toy(q, twist):
    """Exact codegrees, comparing all possible fixed offsets on two short fibers."""
    assert twist**2 % q == q-1 and (6**2-twist) % q
    zero = (0, 0)
    image = list(product(range(q), repeat=2))

    def mul(x, y):
        return multiply(x, y, twist, q)

    kernels = Counter(sum(mul(x, y) == zero for y in image) for x in image)
    expected = (2*q-1)**2 if q == 17 else 2*q*q-1
    assert sum(size*count for size, count in kernels.items()) == expected
    assert any(1 < size < q*q for size in kernels) == (q == 17)
    factors = ((0, 0), (0, 1), (1, 0), (1, 1))
    # Joint symbols at a site, including the ambiguity where every pair is legal.
    cases = (
        ((1, 1, 1, 1),)*4,
        ((2, 0, 0, 2),)*4,
        ((1, 2, 0, 1), (1, 0, 1, 2), (1, 1, 0, 2), (3, 0, 1, 0)),
        ((4, 0, 0, 0),)*4,
    )
    h = (6, -1)
    tested = 0
    for law in cases:
        values = []
        incoming = (Counter(), Counter())
        for half in range(2):
            for i, j in product(range(4), repeat=2):
                bits = [0]*4
                bits[2*half], bits[2*half+1] = factors[i][0], factors[j][0]
                mass = law[2*half][i]*law[2*half+1][j]
                incoming[half][fold(bits, 2, twist, q)] += mass
        # Count the largest possible common-neighbor weight for every difference.
        bound = 0
        for a, mass in incoming[0].items():
            for b, other in incoming[0].items():
                if not mass*other:
                    continue
                v = plus(a, tuple(-t for t in b), q)
                fibers = Counter()
                for x, weight in incoming[1].items():
                    fibers[mul(v, x)] += weight
                bound += mass*other*max(fibers.values())
        for symbols in product(range(4), repeat=4):
            bits = [factors[j] for j in symbols]
            u, w = zip(*bits, strict=True)
            x = plus((1, 3), mul(h, u[:2]), q)
            x = plus(x, mul(h, (twist*u[2], twist*u[3])), q)
            e = plus((4, 2), mul(h, fold(w, 2, twist, q)), q)
            assert x == plus((1, 3), mul(h, fold(u, 2, twist, q)), q)
            weight = prod(row[j] for row, j in zip(law, symbols, strict=True))
            values.append((mul(x, x), e, weight))
        assert sum(w for _, _, w in values) == 256
        for alpha, shift in product(range(1, q), range(2)):
            factor = (alpha, 0) if not shift else (0, alpha)
            offsets = Counter()
            for square, e, weight in values:
                diff = plus(mul(factor, square), tuple(-t for t in e), q)
                offsets[diff] += weight
            assert max(offsets.values())**2 <= 16*bound
            if law is cases[-1]:
                assert max(offsets.values()) == 256
            else:
                # A separate correction chosen from the actual output always works.
                assert sum(offsets.values()) == 256 > max(offsets.values())
            tested += q*q
    print("Field, twist, multiplier/shift/offset checks, kernel histogram",
          q, twist, tested, dict(kernels))


def ambiguity():
    # At a common threshold the pair can be any of four values on the tie.
    pairs = Counter()
    for draw in range(DRAW):
        choices = (0, 1) if draw == DRAW//2 else (int(draw > DRAW//2),)
        pairs.update(product(choices, repeat=2))
    assert sum(pairs.values()) == DRAW+3 > DRAW+2
    assert min(pairs.values()) == 1
    print("Coincident midpoint joint counts", dict(pairs))


def profile(y, c, modulus, n, error_units=2457):
    counts = [0]*16
    near = 0
    r = y
    for i in reversed(range(n)):
        if i in (0, n//4, n//2, n-1):
            assert r == y*powmod(c, n-1-i, modulus) % modulus
        counts[i % 16] += int(64*min(r, modulus-r) >= modulus)
        distance = abs((2*DRAW*r) % (2*modulus)-modulus)
        near += int(distance*10**11 <= error_units*2*DRAW*modulus)
        r = r*c % modulus
    assert r == -y % modulus
    return min(a+b for a, b in zip(counts[:8], counts[8:], strict=True)), min(counts), near


def scaled(point, n, scale, error_units=2457):
    shift, d, _ = CASES[point]
    c = mpz(d << shift)**4
    modulus = c**n+1
    exponent, remainder = divmod(mpz(d)**(4*n), divisor(point))
    assert remainder == 0
    assert profile(3*scale, c, modulus, n, error_units)[:2] == (0, 0)
    first = None
    z = mpz(1)
    samples = []
    for pos, bit in enumerate(exponent.digits(2), 1):
        z = z*z*(3 if bit == "1" else 1)
        if first is None and z >= modulus:
            first = pos
        z %= modulus
        if first is not None and pos >= first+16:
            samples.append(profile(z*scale % modulus, c, modulus, n, error_units))
            if len(samples) == 13:
                break
    assert len(samples) == 13
    assert z == powmod(3, exponent >> (exponent.bit_length()-pos), modulus)
    bad = {8: [], 16: []}
    for i, (u, v) in enumerate(zip(samples[:-1], samples[1:], strict=True)):
        for m, count in ((8, u[0]), (16, u[1])):
            if 8*m*count < 5*n or 128*max(u[2], v[2]) > n:
                bad[m].append(first+16+i)
    print("Shift, n, first, lowest central counts, max near, misses", shift, n, first,
          min(t[0] for t in samples[:-1]), min(t[1] for t in samples[:-1]),
          max(t[2] for t in samples), bad)


if __name__ == "__main__":
    qs = fields()
    assert [q >> 19 for q in qs] == [2105, 2102, 2097, 2090, 2084, 2081,
                                    2070, 2067, 2049, 2015, 2010]
    projections(qs[6:])
    ambiguity()
    toy(5, 2)
    toy(17, 4)
    for length in (128, 256):
        scaled("four", length, prod(qs[:6]))
    for family, length in (("one", 128), ("one", 256), ("one", 512), ("four", 512)):
        scaled(family, length, prod(qs[:6]))
