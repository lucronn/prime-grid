"""Correction volume in the fused signed maps including the central tensor inputs."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from random import Random

from flint import arb, ctx

from gfn_discovery_smooth_hermite import group_cost, terminal
from gfn_discovery_smooth_quadratic import channels
from gfn_discovery_smooth_quadratic_cost import Count, GROUP
from gfn_discovery_thirteen_binary import BANK, WORD, centered, roots, weighted
from gfn_discovery_thirteen_bridge import field_relaxation
from gfn_discovery_thirteen_corrections import WORDS, correction_bits, determinants, log_bits
from gfn_discovery_thirteen_price import F, KEYS, R, SETUP, comparison, price, witness_price


def census():
    """Reconstruct the k-pair populations and tariffs from signed dimensions."""
    histogram = Counter()
    # The prior map tariff grants 96 free scalar channels, then restores 95.
    bill = Count(-96)
    signs_seen = 0
    for signs in product((0, 1, -1), repeat=len(GROUP)):
        sizes = [(q-1)//2 for q, s in zip(GROUP, signs) if s]
        twos, threes, fives = [sum(m % d == 0 for m in sizes) for d in (2, 3, 5)]
        negative = any(s < 0 and q % 4 == 1 for q, s in zip(GROUP, signs))
        size = prod(sizes)
        tri, quint = 3**threes, 5**fives
        assert size == (1 << twos)*tri*quint
        merges = (2*threes*tri//3-(tri-1))//4
        prior = (4*threes*tri//3+5*merges)*(size//tri)+(twos-negative)*size
        bill += Count(0, 2*prior)
        scalar = 1 << (twos-negative)
        accounted = 0
        for trit, n in ((0, 1), (1, (tri-1)//2)):
            if not n:
                continue
            width = (1 << trit)*quint
            split = negative and fives > 0
            if negative:
                pair = terminal(trit, fives, ("fifth",), True, .5)*2+Count(width, 2*width)*2
                held = terminal(trit+1, fives, ("fifth",), True, .5)
                assert (pair.cost(.5) < held.cost(.5)) == split
                if split:
                    bill += Count(width, 2*width)*(2*n*scalar)
            base = trit+int(negative and not split)
            copies = scalar*n*(2 if split else 1)
            directions = (quint-1)//4
            if fives:
                fibers = (quint-5)*directions
                bill += Count(0, 2*(fibers+4+4*directions)*(1 << base)*copies)
            for k, blocks in ((base, copies), (base+2, copies*directions)):
                if blocks:
                    assert k <= 3
                    terms = blocks*3**k
                    words = blocks*(1 << k)
                    histogram[split, k] += words
                    bill += Count(terms, 3*(terms-words))
                    accounted += words
        assert accounted == size
        signs_seen += 1
    assert signs_seen == 729 and histogram.total() == R
    assert bill == group_cost(GROUP, ("fifth",), True, .5)
    print("Signs, tariff, words by split and k", signs_seen, bill, sorted(histogram.items()))
    return histogram


def expanded(row):
    if len(row) == 1:
        return row
    half = len(row)//2
    x, y = expanded(row[:half]), expanded(row[half:])
    return x+y+[a+b for a, b in zip(x, y)]


def channel_checks():
    """Check the cancellation of shared, word-wrapped imaginary terms."""
    rng = Random(20261221992)
    checked = 0
    for p in BANK:
        unit = roots(p)[1]
        for k in range(4):
            width = 1 << k
            matrix, _ = channels(k, p)
            columns = [expanded([int(j == i) for i in range(width)]) for j in range(width)]
            assert list(map(tuple, matrix.tolist())) == list(zip(*columns))
            for _ in range(32):
                x = [rng.randrange(-WORD//2, WORD//2) for _ in range(width)]
                y = [weighted(rng.randrange(-WORD//2, WORD//2), unit, p) for _ in range(width)]
                offsets = [[rng.randint(-2, 2)*p for _ in x] for _ in (1, -1)]
                rows = []
                for sign, delta in zip((1, -1), offsets):
                    values = [centered(a+sign*b+d, WORD) for a, b, d in zip(x, y, delta)]
                    rows.append([centered(u, WORD) for u in expanded(values)])
                correction = expanded([a+b for a, b in zip(*offsets)])
                for a, b, c, v in zip(*rows, correction, expanded(x)):
                    assert (a+b-c-2*v) % WORD == 0
                    checked += 1
    print("Checked shared imaginary cancellations", checked)


def volumes():
    # Reflection symmetry reduces the four-word integral to two polynomials.
    h = Fraction(1, 2)
    # Same-sign triangle, integrand 3/4 - u - v + uv.
    triangle = Fraction(3, 4)*h**2/2-h**3/3+h**4/24
    # Opposite-sign square, subtract (1-2 min(u,v))^2/4.
    removal = (h*h/2-2*h**3/3+h**4/3)/2
    square = (h-h*h/2)**2-removal
    exact = 2*(triangle+square)
    assert (triangle, square, exact) == (Fraction(7, 128), Fraction(7, 64), Fraction(21, 64))
    coarse = [Fraction(1)]
    for d in (1, 2, 4):
        coarse.append(coarse[-1]**2*Fraction((1 << d)+1, 2 << d))
    tight = [Fraction(1), Fraction(3, 4), exact, exact**2*Fraction(17, 32)]
    print("Simple and refined volume caps", list(map(str, coarse)), list(map(str, tight)))
    return coarse, tight


def additional(maps, histogram, bounds, minimum, include_split):
    """Add the final forward butterflies, expansion strips and unit-cube padding."""
    # A H doubles the first norm and adds one determinant bit per two inputs.
    first, second = (row[1] for row in maps)
    gain = arb(1)/2-log_bits(arb(WORD+2*first)/(WORD+first))
    for (split, k), words in sorted(histogram.items()):
        if k < minimum or (split and not include_split):
            continue
        width = 1 << k
        used = words//(2 if split else 1)
        assert used % width == 0
        volume = bounds[k]
        saving = log_bits(arb(volume.denominator)/volume.numerator)/width
        for norm in (2*first, second):
            # At split nodes add both strips before dividing by two over the reals.
            assert (2 if split else 1)*(1+width*norm) < min(BANK)/2
            inflation = log_bits(arb(WORD+width*norm)/(WORD+norm))
            assert saving > inflation
            gain += (saving-inflation)*used/R
    return gain


def report():
    histogram = census()
    channel_checks()
    coarse, tight = volumes()
    maps = determinants()
    original = correction_bits(maps, True)
    amount = price(2, .5, restore=True)-3*WORDS-(3*F-1)*R
    assert amount == 2_519_170_864
    extra = witness_price()
    discount = field_relaxation()

    def gap(value, dots=False):
        return comparison(2, .5, value, extra, KEYS, KEYS+SETUP, dots)[1]

    print("Case, extra bits, correction sums, gaps vs fused, with dots and relaxed fields")
    for label, bounds, minimum, split in (
        ("Final butterflies", tight, 4, False),
        ("Four-word and pairs", [*tight[:3], tight[2]**2], 1, False),
        ("Eight only", tight, 3, False),
        ("Simple unsplit", coarse, 1, False),
        ("Refined unsplit", tight, 1, False),
        ("Simple including split", coarse, 1, True),
        ("Refined including split", tight, 1, True),
    ):
        improvement = additional(maps, histogram, bounds, minimum, split)
        sums = (original+improvement)/log_bits(5)
        bill = amount+.5*WORDS*float(sums)
        print(label, round(float(improvement), 9), round(float(sums), 9),
              *(round(v, 3) for v in (gap(bill), gap(bill, True), gap(bill-discount))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable sector and tensor checks")
    with ctx.workprec(128):
        report()
