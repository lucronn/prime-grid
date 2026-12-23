"""A complete parameter interval, quadratic pullback and merged residual support."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from math import comb, floor
from operator import xor
from unittest.mock import patch

from prime_norm_half_jump import positive
from prime_norm_half_lottery_cut import planes
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_linear import HI, LO
from prime_norm_prefix import H, L, LOSS
from theta_decode import MODULI, Field, locator, split_roots


def first(v, branch):
    return 6*v*v+(6*branch-1)*v+branch


def second(t):
    return 8*t*t+3*t


def parameters():
    k, d, p = H//2, 111_059_515, 110_730_960
    assert pow(2, H-57, 5)*96 % 5 == 3
    # All bounds scaled by N^2, N=2^(k-20).
    assert F(9, 96)*8 == F(3, 4)
    assert F(3, 4)+F(2, 96*2**16)+F(1, 2**17) < 1
    assert (F("3.501")-F(".749"))*2**17 < 393217
    assert 2*2**25 < 2**32 and 3*d-H-26 > 60
    assert p <= d-4 and 3*p >= H-57 and 2*p+2 < H-57
    assert 110_730_947 <= p+1 <= 111_019_983
    error = p+1-F(p+1, 128)+100
    main = 2*(k-20)-2*p-2
    assert error-main < -864_902
    high = H-57-(k-20)
    residual = H-57-2*p-2
    admissible = residual-2*6_462_285-4
    assert residual-2*6_462_285 > 48_574_163+2
    assert F(".0324")*3*F(3, 4) > F(1, 16)
    assert admissible == 97_806_287
    print("high, strip, count per branch, error log2, admissible exponent",
          high, residual, main, float(error-main), admissible)


def prices():
    u = L/(F(".03240017180909")*(H-33)*HI)-F(1, 2**180)
    v = L/(F(".03240017066179")*(H-34)*LO)+F(1, 2**180)
    pair = v*v+F(1, 2**180)
    extra = v*(H-34)/(H-290)/2**25+F(L, 2**127)
    for width, capacity in ((23, 3), (24, 5), (25, 10)):
        slots = 2**width
        bits = 1+width*capacity
        denominator = (capacity+1)**2//4
        for z in range(65):
            assert z*(capacity+1-z) <= denominator*int(1 <= z <= capacity)
        gross = (capacity*slots*u/L-slots*(slots-1)*pair/L**2)/denominator
        net = gross-LOSS-slots*extra/L
        assert net > F(".5")
        threshold = F(".04") if width == 23 else F(".1")
        dense = (net-threshold)/(1-threshold)
        assert dense > {23: F(".50"), 24: F(".65"), 25: F(".80")}[width]
        base = (365-75)*86400-10800-2*553_326_095*F(".0066899224")
        print("width, capacity, bits, gross, net, dense", width, capacity, bits,
              float(gross), float(net), float(dense))
        for visits in (slots, slots*bits):
            cost = F(slots+bits+visits, 1000)
            slow = base-80-cost-2*774_459_386*F(".001")
            fast = base-16-cost
            print("visits, seconds", visits, floor(slow), floor(fast))


def encode(field, positions, capacity):
    return [len(positions) % 2]+[
        reduce(xor, (field.power(i, j) for i in positions), 0)
        for j in range(1, 2*capacity, 2)
    ]


def recover(field, word):
    parity, *odd = word
    roots = split_roots(field, locator(field, odd))
    if roots is None or 0 in roots:
        return None
    if len(roots) % 2 != parity:
        roots.append(0)
    if len(roots) > len(odd) or encode(field, roots, len(odd)) != word:
        return None
    return tuple(sorted(roots))


def decoder():
    cases = 0
    for width, capacity in ((23, 3), (24, 5), (25, 10)):
        field = Field(width)
        last = 2**width-1
        for indices in ((), (0,), (last,), (0, last), tuple(range(1, capacity+1)),
                        (0, *range(1, capacity-1), last)):
            word = encode(field, indices, capacity)
            assert recover(field, word) == indices
            cases += 1
    print("decoder checks", cases)


def address_masks():
    field = Field(25)
    size = 64
    mask_count = sum(comb(25, j) for j in range(5))
    assert mask_count == 15_276
    tapes = (0, 1, 1 << 63, 0xe36c59a0b512d6c7, 0x8771048152626df1)
    stats = Counter()
    for exponent in range(1, 20, 2):
        values = [field.power(i, exponent) for i in range(size)]
        coefficients = values.copy()
        for bit in range(6):
            for mask in range(size):
                if mask >> bit & 1:
                    coefficients[mask] ^= coefficients[mask ^ (1 << bit)]
        for mask, value in enumerate(coefficients):
            assert not value or mask.bit_count() <= exponent.bit_count()
            assert value == reduce(xor, (v for i, v in enumerate(values) if i & mask == i), 0)
            stats["coefficients"] += 1
        for tape in tapes:
            profile = pascal(tape, size)
            kept = [coefficients[j] for j in range(size) if profile >> j & 1]
            expected = reduce(xor, (v for i, v in enumerate(values) if tape >> i & 1), 0)
            assert reduce(xor, kept, 0) == expected
            cubic = reduce(xor, (v for j, v in enumerate(coefficients)
                                 if profile >> j & 1 and j.bit_count() < 4), 0)
            stats["aggregate"] += 1
            stats["truncation errors"] += cubic != expected
    assert stats["truncation errors"]
    print("address masks", mask_count, dict(stats))


def periods():
    field = Field(5)
    stats = Counter()
    for size in (2, 4, 8, 16, 32):
        for start in (-5, 0, 3):
            for unit in (1, 3, 7):
                total = 0
                for index, polynomial in enumerate((lambda v: first(v, 0), lambda v: first(v, 1), second)):
                    raw = [(unit*polynomial(t)+start, field.power(2, polynomial(t)))
                           for t in range(start, start+size*field.order)]
                    expected = field.power(2, -pow(24, -1, 31) if index < 2 else -9*pow(32, -1, 31))
                    profile = planes(field, raw, size)
                    assert profile == [((expected >> bit) & 1) << (size-1) for bit in range(5)]
                    stats["complete"] += 1
                    stats["short errors"] += planes(field, raw[:-1], size) != profile
                    if index < 2:
                        total ^= expected
                assert total == 0
    print("phase periods", dict(stats))


def inverse_table(size):
    inverse = [None]*size
    for t in range(size):
        inverse[second(t) % size] = t
    assert None not in inverse
    return inverse


def pull(n, size, block, e, branch, inverse, stats, tape):
    """Check one slot as a product, a pulled-back monomial and a strip."""
    base = -n//2
    lifts = n//block
    quotient = size//block
    strip = 4*block
    residual = quotient//strip
    direct = sum(tape[j] for j in range(e % size, 4*n*n, size))
    terms = 0
    compressed = 0
    low_mask = 0
    matches = 0
    strip_hits = 0
    for r in range(base, base+block):
        ar = first(r, branch)
        s = base+(inverse[(e-ar) % size]-base) % block
        x = 12*r+6*branch-1
        y = 16*s+3
        inv = pow(y, -1, quotient)
        constant = (e-ar-second(s))//block
        for h in range(lifts):
            v = r+block*h
            a = first(v, branch)
            t = inverse[(e-a) % size]
            z = (constant-(x+6*block)*h)*inv % quotient
            correction = inv*(3*(h*(h-1)//2)+2*z*z)
            predicted = (z-strip*correction) % quotient
            assert (s+block*predicted-t) % size == 0
            uncorrected = (constant-x*h)*inv % quotient
            stats["inverse values"] += 1
            stats["wrong secant"] += uncorrected % strip != z % strip and residual > 0
            stats["wrong inverse"] += z != predicted
            shifted = (t-base) % size
            terms ^= 1 << (size-1-shifted)
            compressed ^= 1 << (size//n-1-shifted//n)
            matches += shifted < n
            stats["wrong translation"] += (t < n) != (shifted < n)
            if residual and z % strip < lifts:
                w = z % strip
                strip_hits += 1
                delta = a+second(s+block*w)-e
                assert delta % (block*strip) == 0
                raw = delta//(block*strip) % residual
                high = (z//strip-correction) % residual
                assert raw == -y*high % residual
                assert (high == 0) == (shifted < n)
                low_mask ^= 1 << ((residual-1+raw) % residual)
                stats["different residual"] += raw != high
                stats["false survivors"] += high != 0
    assert matches == direct
    if residual:
        assert (pascal(low_mask, residual) >> (residual-1)) == matches % 2
        modulus = block*strip
        assert strip_hits == sum(tape[j] for j in range(e % modulus, 4*n*n, modulus))
        stats["strips"] += 1
    monomial = pascal((1 << n)-1, size)
    assert monomial == 1 << (n-1)
    profile = pascal(terms, size)
    assert (profile >> (size-n) & 1) == matches % 2
    assert pascal(compressed, size//n) >> (size//n-1) == matches % 2
    stats["branch tests"] += 1
    stats["aliases"] += matches-tape[e]
    return tape[e], matches


def grids():
    field = Field(3)
    stats = Counter()
    for n in (16, 32, 64, 128):
        interval = range(-n//2, n//2)
        tapes = [Counter(first(v, b)+second(t) for v in interval for t in interval) for b in (0, 1)]
        assert all(max(tape) < 4*n*n for tape in tapes)
        pos = positive(96*2*n*n+31)
        for size in ((2*n*n,) if n == 128 else (n*n//2, n*n, 4*n*n)):
            inverse = inverse_table(size)
            for t in (-n//2-1, -n//2, n//2-1, n//2):
                exponent = (size-1-n//2-t) % size
                assert (exponent & (size-n) == size-n) == (-n//2 <= t < n//2)
                stats["boundary"] += 1
            for power in range(1, n.bit_length()):
                block = 1 << power
                if n == 128 and block != 32:
                    continue
                if block**3 < size or block*block > size or n//block >= 4*block:
                    continue
                for step in (block, 2*block, 3*block):
                    for j in (-3, 0, 5):
                        if n == 128 and (step != block or j):
                            continue
                        origin = 3*n*n//4+j
                        if origin+3*step >= n*n:
                            continue
                        indices = []
                        cyclic = []
                        for i in range(4):
                            e = origin+i*step
                            pairs = [pull(n, size, block, e, branch, inverse, stats, tapes[branch])
                                     for branch in (0, 1)]
                            total, actual = map(sum, zip(*pairs))
                            assert total == pos[96*e+31]
                            if total % 2:
                                indices.append(i)
                            if actual % 2:
                                cyclic.append(i)
                        stats["word tests"] += 1
                        stats["word aliases"] += encode(field, indices, 3) != encode(field, cyclic, 3)
    print("paired grids", dict(stats))
    assert all(stats[key] for key in ("wrong secant", "wrong inverse", "wrong translation",
                                      "word aliases", "different residual", "false survivors"))


def precision():
    for p in range(1, 9):
        block = 2**p
        y = 3
        h = 2
        # Choose the constant so that the secant prediction equals one at h=2.
        secant = -1+6*block
        constant = y+secant*h
        for factor in (64, 128):
            modulus = factor*block**2
            inv = pow(y, -1, modulus)
            predicted = [(constant-secant*j)*inv % modulus for j in range(3)]
            roots = [(z-4*block*inv*(3*(j*(j-1)//2)+2*z*z)) % modulus
                     for j, z in enumerate(predicted)]
            value = roots[h]
            check = -h+6*block*h*h+y*value+8*block*value**2-constant
            assert (check % modulus == 0) == (factor == 64)
            assert (roots[2]-2*roots[1]+roots[0]) % (8*block) == 4*block
    print("precision and secant cases", 16)


def shifts():
    n, size, block = 64, 8192, 4
    field = Field(3)
    divisor = 4*block**2
    pos = positive(96*6000+31)
    tape = Counter(first(v, branch)+second(t)
                   for v in range(-n//2, n//2) for t in range(-n//2, n//2) for branch in (0, 1))
    stats = Counter()
    for origin in range(1800, 2000):
        if (96*(origin+size)+31) % 25 != 5:
            continue
        merged = [[0]*4 for _ in range(size//divisor)]
        for i in range(4):
            tag = encode(field, [i], 3)
            for degree, count in tape.items():
                delta = degree-origin-i*100
                if count % 2 and delta % divisor == 0:
                    row = merged[delta//divisor % len(merged)]
                    for k, value in enumerate(tag):
                        row[k] ^= value
            for j in range(51):
                e = origin+i*100+j*divisor
                actual = sum(tape[a] for a in range(e, max(tape)+1, size))
                assert tape[e] == pos[96*e+31]
                if j % 25 == 0:
                    assert (96*(e+size)+31) % 25 == 5 and actual == tape[e]
                    stats["protected"] += 1
                else:
                    stats["other"] += 1
                    stats["changed"] += (actual-tape[e]) % 2
        for j in range(51):
            indices = [i for i in range(4) if pos[96*(origin+i*100+j*divisor)+31] % 2]
            expected = encode(field, indices, 3)
            if j % 25 == 0:
                assert merged[j] == expected
                stats["protected words"] += 1
            stats["zero slot"] += 0 in indices
            stats["word errors"] += merged[j] != expected
    print("guarded translations", dict(stats))
    assert stats["changed"] and stats["word errors"] and stats["zero slot"]


if __name__ == "__main__":
    parameters()
    prices()
    with patch.dict(MODULI, {5: 0x5, 25: 0x9}):
        decoder()
        periods()
        address_masks()
    grids()
    precision()
    shifts()
