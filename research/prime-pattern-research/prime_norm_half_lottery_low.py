"""Low contractions on the weighted dyadic row, and a sparse high-profile test."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import comb
from operator import xor

import numpy as np

from prime_moment_row import monomial
from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_cut import phase, normalized, planes
from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_merge import unary
from theta_decode import Field


FIELD = Field(3)
MUL = [[FIELD.mul(i, j) for j in range(8)] for i in range(8)]
POW = [FIELD.power(2, i) for i in range(7)]


def physical():
    # The explicit prime progression estimate, including the extra phase modulus.
    k = 166_096_420
    d_upper = k-48_000_000
    exponent = 2*k-32-(d_upper-4)-22
    assert exponent >= 214_000_000
    assert 2*k*F(".694") < 231_000_000
    main = 2*k-28-(d_upper+163)-28
    assert main-(k+32) > 47_000_000
    level, upper = 20_000_000, 12_000_000
    assert 2*level+2*level//64+128 < 47_000_000
    assert 2*upper+128 < 47_000_000
    # Partial summation errors for 1/p and log(p)/p, plus removed gap divisors.
    assert 4*(3*45+4)*10**5 < 2**32
    assert 4*(3*45**2+8*45+16) < 2**32
    assert 2*k*10**5 < 64*2**64
    assert upper*F(".694")/2+1 < F(".31")*level*F(".693")
    assert F(".69")**2*F(".99")**2*upper/64 > 290**2
    assert F(1, 290)+F(1, 2**60) < F(1, 285)
    size = 2**23
    both = F(size-3*8192, 4*(size-1))
    assert both > F(".24")
    density = F(3, 4*231_000_000)*F(".24")*(1-F(191, 285))*(1-F(1, 2**128))
    assert density > F(1, 2**32)
    weight = F(".19")
    assert F(".5")+weight+weight/(2*(F(".5")-weight)) < 1
    bound = comb(214_000_000, 6)*weight**6/2**32
    assert bound > 2**110
    print("high positions, both-phase fraction, density, terms/2^110",
          exponent, float(both), float(density), float(bound/2**110))
    lower = 32
    assert 2*level+2*level//lower+128 < 47_000_000
    error = F(4*(3*23+4), 2**16)+F(2*k, lower*2**lower)
    assert error < F(".01")
    assert 4*(3*23**2+8*23+16) < 2**16
    assert F(".69")**2*F(".99")**2*upper/lower > 410**2
    assert F(1, 410)+F(1, 2**30) < F(1, 405)
    density = F(3, 4*231_000_000)*F(".24")*(1-F(382, 405))*(1-F(1, 2**128))
    bound = comb(214_000_000, 7)*weight**7*density
    assert bound > 2**130
    print("seven shifts, sieve error, density, terms/2^130", float(error), float(density),
          float(bound/2**130))


def projections():
    stats = Counter()
    for primary, step in ((7, 700), (49, 4900)):
        h = phase(7, primary, step, 8192, 2)
        jump = (2*pow(step//primary, -1, 7)*8192-primary) % 7
        for residue, direction in product(range(primary), range(1, 8)):
            phases = [h(2+residue+j*primary) for j in range(7)]
            assert sorted(phases) == list(range(7))
            good = [int((x & direction).bit_count() % 2) for x in POW]
            assert sum(good[x] and good[(x+jump) % 7] for x in phases) == 2
            stats["two phase panels"] += 1
    orbit = [monomial(i, 0x83) for i in range(127)]
    assert set(orbit) == set(range(1, 128)) and monomial(127, 0x83) == 1
    for masks in ((1, 0, 0), (0, 3, 0), (0, 0, 5), (1, 7, 3), (6, 51, 9)):
        values = [sum((a & orbit[i*j % 127]).bit_count()
                      for a, j in zip(masks, (1, 3, 5))) % 2 for i in range(127)]
        for rotation in range(1, 127):
            shifted = values[rotation:]+values[:rotation]
            shared = sum(a*b for a, b in zip(values, shifted))
            assert shared >= (128-3*32)//4
            stats["shift tests"] += 1
    print("projections", dict(stats))


def sieve():
    """Enumerate a product of three prime unit groups; trim by the squarefree cutoff."""
    primes = (5, 11, 17)
    mod = 5*11*17
    stats = Counter()
    for gap, cutoff in product((1, 5, 33, 96), (5, 16, 55, 187)):
        active = [p for p in primes if gap % p]
        divisors = [d for d in range(1, cutoff+1) if mod % d == 0
                    and all(d % p for p in primes if p not in active)]
        expected = sum(reduce(lambda v, p: v/(p-2), (p for p in active if d % p == 0), F(1))
                       for d in divisors)
        scale = 1
        for p in active:
            scale *= p-2
        total = allowed = 0
        for residues in product(*(range(1, p) for p in primes)):
            hit = {p for p, n in zip(primes, residues) if (n+gap) % p == 0}
            value = 0
            for d in divisors:
                term = scale
                for p in active:
                    if d % p == 0:
                        term = -term if p in hit else term//(p-2)
                value += term
            total += value*value
            if not hit:
                assert value == expected*scale
                allowed += 1
        assert F(total, 4*10*16*scale**2) == expected
        assert allowed*expected <= 4*10*16
        stats["CRT panels"] += 1
    witness = 4*5**2+3*35**2
    assert witness == 25*151 and positive(witness)[witness] > 0
    print("inert sieve", dict(stats))


def deficits(weight):
    """Compare the recurrence to an integer convolution for all deficits."""
    size = 2**12
    count = [i.bit_count() for i in range(size)]
    exact = np.convolve(np.array([int(w == weight) for w in count], dtype=np.int64),
                        np.array([1 << (12-w) for w in count], dtype=np.int64))
    coefficients = [[size]+[0]*weight]
    for n in range(1, size):
        h = n//2
        base = coefficients[h]
        prev = coefficients[h-1]
        values = [0]*(weight+1)
        for j in range(weight+1):
            if n % 2:
                values[j] = base[j]//2+(base[j-1] if j else 0)
            else:
                values[j] = base[j]+(prev[j-1]//2 if j else 0)
        coefficients.append(values)
    assert all(row[weight] == ans for row, ans in zip(coefficients, exact))
    assert max(exact[:size])*19**weight < size*100**weight
    no_borrow = [comb(w, weight)*(1 << (12+weight-w)) for w in count]
    print("deficits, max scaled, borrow errors", size, max(exact[:size]),
          sum(a != b for a, b in zip(no_borrow, exact)))


def project(items, direction):
    return reduce(xor, (word for i, word in enumerate(items) if direction >> i & 1), 0)


def shift_difference(raw, size, places):
    keep = (1 << size)-1
    result = raw
    for place in places:
        step = 1 << place
        result ^= (result << step & keep) | (result >> (size-step))
    return result


def xor_difference(raw, size, places):
    result = raw
    for place in places:
        step = 1 << place
        low = ((1 << size)-1)//((1 << step)+1)
        paired = (result ^ (result >> step)) & low
        result = paired | (paired << step)
    return result


def split_rank(channels, top, stats):
    """A row lists actual complementary products at one common shift split."""
    length = len(channels[0][0])
    scalar = [0]*length
    shift_rows = [[0]*(top+1) for _ in range(top+1)]
    for left, right in channels:
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                scalar[(i+j) % length] ^= MUL[a][b]
        for shift, row in enumerate(shift_rows):
            a = left[-shift:]+left[:-shift]
            b = right[shift:]+right[:shift]
            for bit in (1, 2, 4):
                for i in range(length):
                    if i & bit:
                        a[i-bit] ^= a[i]
                        b[i-bit] ^= b[i]
            for i in range(top+1):
                row[i] ^= MUL[a[i]][b[top-i]]
    reflected = [scalar[(top-1-i) % length] for i in range(length)]
    for direction in range(1, 8):
        projected = []
        for row in shift_rows:
            projected.append(sum(((v & direction).bit_count() % 2) << i for i, v in enumerate(row)))
        actual = rank(projected)
        target = sum(((v & direction).bit_count() % 2) << i for i, v in enumerate(reflected))
        reflected_profile = pascal(target, length) & ((1 << (top+1))-1)
        # Binomial inversion on the split rows, then expansion around one.
        for j in range(top+1):
            coefficient = reduce(xor, (projected[s] for s in range(j+1) if s & j == s))
            expanded = pascal(coefficient, length)
            assert expanded % (1 << j) == 0
            assert expanded >> j & 1 == reflected_profile >> (top-j) & 1
        assert actual >= reflected_profile.bit_count()
        stats["rank tests"] += 1
        stats["strict"] += actual > reflected_profile.bit_count()
        stats["empty row, large rank"] += 0 in projected and actual >= length//2


def rank_controls():
    stats = Counter()
    vectors = [[m >> j & 1 for j in range(4)] for m in range(16)]
    for a, b, top in product(vectors, vectors, range(4)):
        split_rank([(a, b)], top, stats)
    assert stats["strict"] and stats["empty row, large rank"]
    print("unrestricted", dict(stats))


def contraction(first, second, size, block, expected, stats):
    """Use low Pascal coordinates within each high monomial; accumulate the high tape."""
    high = size//block
    folded = [0]*high
    for low in range(block):
        lhs = [(x//block, a) for x, a in first if x & low == low]
        other = block-1-low
        rhs = [(y//block, b) for y, b in second if y & other == other]
        for i, a in lhs:
            for j, b in rhs:
                folded[(i+j) % high] ^= MUL[a][b]
    assert folded == expected[block-1::block]
    stats["paired coefficients"] += high
    return folded


def grids():
    stats = Counter()
    for gap, step in ((16384, 1400), (16384, 2800), (32768, 2800)):
        size, scale = gap//4, (step & -step)//4
        c = pow(step//(4*scale), -1, size)
        target = size-1-3*scale
        h = phase(7, 7, step, gap, 2)
        jump = (2*pow(step//7, -1, 7)*gap-7) % 7
        direct = positive(24*4*gap+7)
        origins = [e for e in range(1, 256, 4) if (24*(e+2*gap)+7) % 25 in (5, 10, 15, 20)]
        for e in origins[:3]:
            limit = gap+e+3*step
            guarded = 2*limit < 3*gap
            assert guarded == ((gap, step) != (16384, 2800))
            first, second = unary(limit)
            left = [(a//4, POW[h(a)]) for _, a in first]
            right = [((b-1)//4, POW[-h(e-b) % 7])
                     for b in normalized([b for _, b in second], limit)]
            total_shift = target-c*(e//4)
            raw = [0]*size
            naive = [0]*size
            for a, va in left:
                last = (4*a-2)*pow(gap, -1, 7) % 7
                for b, vb in right:
                    delta = 4*(a+b-e//4)
                    position = (c*(a+b)+total_shift) % size
                    u = delta*pow(gap, -1, 7) % 7
                    base = h(delta+2)
                    weight = MUL[va][vb]
                    assert POW[(base+(last < u)*jump) % 7] == weight
                    raw[position] ^= weight
                    naive[position] ^= POW[base]
                    stats["pairs"] += 1
            stats["phase errors"] += sum(x != y for x, y in zip(raw, naive))
            wanted = reduce(xor, (POW[(2*i+j) % 7] for i, j in product(range(4), range(2))
                                  if direct[24*(e+i*step+j*gap)+7] % 2), 0)
            extra = reduce(xor, (MUL[va][vb] for a, va in left for b, vb in right
                                 if a+b-e//4 in [i*(step//4)+3*size for i in range(4)]), 0)
            stats["third spill"] += bool(extra)
            assert not guarded or not extra
            assert reduce(xor, (raw[target+i*scale] for i in range(4)), 0) == wanted ^ extra
            for split in (0, 1, -1, 11):
                lhs = [((c*a+split) % size, v) for a, v in left]
                rhs = [((c*b+total_shift-split) % size, v) for b, v in right]
                block = 1
                while block <= scale:
                    folded = contraction(lhs, rhs, size, block, raw, stats)
                    high = size//block
                    bit = (4*scale//block).bit_length()-1
                    end = high.bit_length()-1
                    taps = [range(start, start+w) for w in (6, 7) for start in (bit, end-w)]
                    assert bit+7 <= end
                    if split == 0 and guarded:
                        channels = []
                        for r in range(block):
                            a = [0]*8
                            b = [0]*8
                            for i, v in lhs:
                                if i % block == r:
                                    a[(i//block) % 8] ^= v
                            for j, v in rhs:
                                if j % block == block-1-r:
                                    b[(j//block) % 8] ^= v
                            channels.append((a, b))
                        split_rank(channels, 7, stats)
                    if split == 0:
                        words = planes(FIELD, enumerate(folded), high)
                        for direction in range(1, 8):
                            shadow = project(words, direction)
                            array = pascal(shadow, high)
                            assert (shadow >> (target//block) & 1) == ((wanted ^ extra) & direction).bit_count() % 2
                            for places in taps:
                                exponent = sum(1 << i for i in places)
                                translated = shift_difference(array, high, places)
                                predicted = pascal((shadow << exponent) & ((1 << high)-1), high)
                                assert translated == predicted
                                stats["xor errors"] += translated != xor_difference(array, high, places)
                                stats[f"{len(places)} shifts"] += 1
                    block *= 2
    assert stats["phase errors"] and stats["xor errors"] and stats["third spill"]
    print("signed grids", dict(stats))


if __name__ == "__main__":
    physical()
    projections()
    sieve()
    deficits(6)
    deficits(7)
    rank_controls()
    grids()
