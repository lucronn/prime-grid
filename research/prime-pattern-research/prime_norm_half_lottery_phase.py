"""Check product coefficients, additive dimension bounds and the shortened lottery."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod

from flint import fmpz

from primitive import divide
from prime_norm_half_jump import positive
from prime_norm_half_lottery import (
    CROSS, EXTRA, K_BITS, L, LOSS, U, V, WIDTHS, moments, nested, up_root,
)
from prime_norm_half_lottery_tag import decode, exponents, phase, weighted_series
from theta_decode import Field


P = 2**22-1
ARMS = (P, *WIDTHS[1:10])


def excluded(q, size):
    """Compare the trivial Jacobi term to the whole nontrivial error, exactly."""
    return (size*(q-2))**2 > q*((q-1)**2-size)**2


def dimension():
    """The hexagonal autocorrelation bound covers both P and P+1 slots."""
    assert 2**22 < 2*P <= 2**23
    assert 2**4 < 23 <= 2**5 < 2**22
    r = (P-1)//2
    size = 3*r*(r+1)+1
    for bits in range(23, 31):
        q = 2**bits
        assert excluded(q, size) == (bits < 30)
        if bits >= 29:
            ratio = size*(q-2)/(q**.5*((q-1)**2-size))
            print("bits, hexagon size, main/error", bits, size, ratio)


def hexagons():
    """Check support, multiplicities and Jacobi prediction on tiny fields."""
    for bits, order, n, should_hit in ((4, 5, 5, False), (3, 7, 7, True),
                                       (4, 15, 11, True)):
        field = Field(bits)
        beta = field.generator(order)
        r = (n-1)//2
        points = [(i, j) for i, j in product(range(-r, r+1), repeat=2) if abs(i-j) <= r]
        size = len(points)
        assert size == 3*r*(r+1)+1
        pairs = Counter()
        for (a, b), (c, d) in product(points, repeat=2):
            i, j = a-c, b-d
            assert max(0, i, j)-min(0, i, j) < n
            pairs[field.power(beta, i), field.power(beta, j)] += 1
        assert sum(pairs.values()) == size**2 and pairs[1, 1] == size
        hits = sum(count for (x, y), count in pairs.items() if 1 ^ x == y)
        tags = {field.power(beta, j) for j in range(n)}
        assert bool(hits) == should_hit == any(a ^ b in tags for a, b in product(tags, repeat=2))
        assert excluded(2**bits, size) == should_hit
        print("toy bits, order, width, weighted hits", bits, order, n, hits)


def construction():
    """Use a 16-term block over F_512 inside the 36-dimensional orbit."""
    q = 2**18
    assert 2**9-1 == 7*73 and fmpz(73).is_prime()
    assert all(pow(2, j, 73) != 1 for j in (1, 3)) and pow(2, 9, 73) == 1
    assert gcd(q+1, 73) == 1 and 73*(q+1) > P+1
    assert 38*(q+1) % 73 == 3
    width = (P+q+1)//(q+1)
    assert width == 16
    polynomial = 2**9+3
    powers = [divide(1 << i, polynomial)[1] for i in range(74)]
    assert powers[73] == 1 and len(set(powers[:73])) == 73
    assert powers[0] ^ powers[1] == powers[9]
    tags = {powers[3*j] for j in range(width)}
    assert len(tags) == width
    assert all(x ^ y not in tags for x, y in product(tags, repeat=2))
    assert 2**10-1 == 11*93 and pow(2, 5, 11) == 10 and pow(2, 2, 11) != 1
    assert 11*(2**20+1) > P+1
    print("36-bit orbit size, subfield width, pair checks", 73*(q+1), width, width**2)


def physical():
    field = Field(22)
    factors = (3, 23, 89, 683)
    assert prod(factors) == field.order == P and all(fmpz(p).is_prime() for p in factors)
    assert field.modulus == 2**22+3 and field.generator() == 2
    assert P**2+P < 2**44
    assert field.power(2, P) == 1 and field.power(2, P//3) != 1
    stats = Counter()
    for bits in (10, 17):
        choices = 2**bits
        # Scaled m/24 contains P/3 exactly once and no 3, as at full size.
        step_unit = 2**38*(P//3)*35
        step = step_unit*(3+3*P*2**57)
        gap = 16*choices*step
        root = phase(field, gap)
        assert gcd(gap//P, P) == 1 and field.power(root, gap//P) == 2
        assert (16*choices*step_unit) % P and field.power(root, 3*(gap//P)*(P//3)) == 1
        residues = set()
        for anchor in range(3):
            origin = (P//3-1)//4 + anchor*step_unit
            c = origin % P
            assert (24*origin+7) % P == 1 and origin % 4 == 1
            residues.add(c)
            for i, width in enumerate(ARMS):
                for r in (i*choices, (i+1)*choices-1):
                    start = origin+r*step
                    assert 0 < start < gap and start % P == c
                    initial = field.power(root, start//P)
                    for j in (0, width-1):
                        degree = start+j*gap
                        tag = field.mul(initial, field.power(2, j))
                        for a in (0, min(c+1, degree), degree//3, degree):
                            left, right = exponents(a, degree-a, c, P)
                            assert field.power(root, left+right) == tag
                            stats["products"] += 1
        assert len(residues) == 3
    print("physical", dict(stats))


def masks():
    field = Field(2)
    assert field.generator() == 2
    tags = [4+field.power(2, j) for j in range(4)]
    assert tags[0] == tags[-1]
    tags[-1] = 4
    assert len(set(tags)) == 4
    assert all(a ^ b not in tags for a in tags for b in tags)
    stats = Counter()
    for row in product(range(8), range(4), range(2)):
        for i, mask in enumerate(row):
            word = 0
            for j in range(3-i):
                if mask >> j & 1:
                    word ^= tags[j]
            if mask.bit_count() in (0, 2):
                assert word not in tags and not word & 4
                continue
            if mask.bit_count() == 1:
                assert tags.index(word) == mask.bit_length()-1
                stats["singleton"] += 1
            else:
                assert word not in tags[:3-i]
                stats["odd failure"] += 1
            break
        else:
            stats["all even"] += 1
    print("stop masks", dict(stats))


def toy():
    field = Field(2)
    stats = Counter()
    for delta in (3, 12, 21):
        step = 4*delta
        gap = 8*step
        limit = 5+4*(2*delta-1)+17*step
        counts = positive(24*limit+7)
        root = phase(field, gap)
        series = [weighted_series(limit, gap, c, field) for c in range(3)]
        for a in range(2*delta):
            origin = 5+4*a
            ordinary, tagged, _ = series[origin % 3]
            rows = []
            for r in range(6):
                width = 3-r//2
                start = origin+r*step
                assert start < gap
                initial = field.power(root, start//3)
                expected = mask = 0
                for j in range(width):
                    degree = start+j*gap
                    label = 24*degree+7
                    mark = counts[label] % 2
                    prime = int(fmpz(label).is_prime())
                    assert prime <= mark
                    stats["extra marks"] += mark-prime
                    if mark:
                        expected ^= 4+field.mul(initial, field.power(2, j))
                        mask |= 1 << j
                    assert 4*ordinary[degree]+tagged[degree] == expected
                    stats["prefixes"] += 1
                    stats["wrong residue"] += series[0][1][degree] != tagged[degree]
                rows.append((mask, initial, start, width, expected))
            for selected in product((0, 1), (2, 3), (4, 5)):
                stats["paths"] += 1
                for r in selected:
                    mask, initial, start, width, word = rows[r]
                    if word & 4:
                        pick = decode(field, initial, word & 3, width)
                        if mask.bit_count() == 1:
                            assert pick == mask.bit_length()-1
                            stats["singletons"] += 1
                        if pick is not None:
                            prime = fmpz(24*(start+pick*gap)+7).is_prime()
                            stats["verified" if prime else "composite"] += 1
                        else:
                            stats["missing code"] += 1
                        break
                else:
                    stats["all even"] += 1
    assert all(stats[k] for k in ("wrong residue", "extra marks", "composite", "verified"))
    print("toy", dict(stats))


def floor(bits, widths):
    """Equation (4) by direct double sums for the disjoint rectangles."""
    rows = [moments(bits, b, False) for b in widths]
    bound = -LOSS-sum(widths)*EXTRA/L
    for i, (x, y, odd, sigma) in enumerate(rows):
        later = range(i+1, len(widths))
        tail = prod(1-rows[j][0] for j in later)
        assert tail > F(".53558")
        center = 1-prod(1-row[0] for row in rows[:i])
        variance = F(0)
        for j, k in product(later, repeat=2):
            mixed = widths[j]*widths[k]*(CROSS-(U/L)**2)
            if j == k:
                mixed += widths[j]*(V/L-CROSS)/2**bits
            variance += mixed/((1-rows[j][0])*(1-rows[k][0]))
        bound += tail*(odd-center*(y-x)-(x/2+sigma)*up_root(variance))
    return bound


def budget():
    assert 3*P < 2**24
    for bits in (10, 17):
        capacity_bits = bits+26
        slope_bits = K_BITS-capacity_bits-24
        assert 30-(slope_bits-(K_BITS-400)) <= -303
        assert F(2, 2**303) < (U/L)**2*F(1, 2**180)
        assert floor(bits, WIDTHS[:10]) == nested(bits, False, 10, disjoint=True)
        net = floor(bits, ARMS)
        assert net > F(".50")
        packed = (K_BITS+slope_bits+10*bits+7)//8
        print("origin bits, input bytes, floor", bits, packed, float(net))
    for price in (1, 23):
        terms = price*sum(ARMS)
        spare = (365-75)*86400-10800-2*546_863_877*F(".0066899224")-F(terms, 1000)
        slow = spare-80-2*761_534_917*F(".001")
        print("term charges, reader seconds", terms, int(slow), int(spare-16))


if __name__ == "__main__":
    dimension()
    hexagons()
    construction()
    physical()
    masks()
    toy()
    budget()
