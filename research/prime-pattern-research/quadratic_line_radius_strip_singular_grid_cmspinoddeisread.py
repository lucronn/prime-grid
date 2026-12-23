"""Weighted retrieval from one wider, three-selected address."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, isqrt
from random import Random

from theta_check import shift_power
from theta_decode import Field, locator, split_roots
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice import (
    B, D_BITS, HEIGHT, K, LIMIT, M, RATES, U, W,
)


def prices():
    j = 1 << 25
    edge = isqrt(8*j*j)
    size = 2*edge-(edge+1)//3-(edge-1)//3
    assert edge == 94906265 and size == 126541687
    gap = 2*(2-F(1, 1 << 75))**2-(F(edge, j)+F(1, 1 << 60))**2
    assert F(1, 1 << 24) < gap < F(1, 1 << 22)
    assert (F(edge+1, j)-F(1, 1 << 60))**2 > 8
    assert D_BITS > 2*W+7 and 3*(D_BITS-1) > HEIGHT
    assert max(D_BITS//2-U, 2*W+7-D_BITS, U+1-D_BITS)+2 < -512
    assert K-25 > D_BITS+M+6 and edge < 1 << 27
    assert (HEIGHT-27)*F(301029995663, 10**12) > 100237349
    lower = F(95*36999*size, 100*10000*HEIGHT)/F(693147181, 10**9)
    upper = F(37003, 10000*99999999)/F(2302585092, 10**9)
    second = F(105, 100)*upper**2*(size**2+3*size/F(665848, 10**7)**2)*(1+F(3, 10**12))
    tail = F(4, (LIMIT-1)**2)+F(1, 2*(LIMIT-1))+F(4, B)
    post = (1+F(1, 1 << 256))*F(1154, 1000)*tail/(1-tail)/F(159817727206008, 10**7)
    post += F(3, 1 << 64)+F(28, 1 << 96)+F(1, 1 << 120)
    assert F(141421356238, 10**11)**2 > 2
    mean = size*(F(3, 4)*F(141421356238, 10**11)*(1+F(1, B))+F(1, 1 << 1900))
    loss = mean/(1 << 36)+F(2, 1000)+F(1, 1 << 256)
    print("Lag 24 edge, selected, mean, total loss", edge, size, float(mean), float(loss))
    print("First, second, raw false, seven false, late false",
          *map(float, (lower, second, size*RATES[False], size*RATES[True], size*post)))
    baseline = (6*lower-second)/12-loss-size*post
    print("Table and 64 buckets", float(baseline), float(baseline-second/128))
    for capacity, r, rate in [(4, 2, post), (6, 2, RATES[True])]+[
            (t, 3, RATES[False]) for t in (9, 10, 11, 12)]:
        def score(z):
            return F(z*(2*r+1-z), r*(r+1))

        penalty = max(score(z)/(capacity+1-z) for z in range(1, 2*r+1))
        for z in range(2*capacity+2):
            for false in range(2*capacity+2):
                assert score(z)-penalty*false <= int(0 < z and z+false <= capacity)
        value = (2*r*lower-second)/(r*(r+1))-loss
        value -= size*(post if rate == post else post+rate*penalty)
        assert (value > F(1, 2)) == (capacity != 9)
        print("Capacity, slope, bits, floor", capacity, penalty, 28*capacity, float(value))
    for rate in (.001, 0.):
        p = HEIGHT-D_BITS-1
        z = D_BITS-2
        days = ((4*p+2*z)*.0066899224+(8*p+2*z+16)*rate)*HEIGHT/332192847/86400
        budget = 365-75-2/24-days
        print("Proof, budget, seconds per selected slot, seconds per bit",
              days, budget, budget*86400/size, budget*86400/280)
    print("Hasse input counts", [sum(comb(28, j) for j in range(1+d)) for d in (2, 3, 4)])


def check_field():
    f = Field(28)
    for j in range(1, 29):
        assert f.power(2, 1 << j) == shift_power(28, 9, 1 << j)
    return f


def tag(index):
    assert -(1 << 27) < index < 1 << 27
    return index+(1 << 27)


def moments(field, indices, limit):
    row = [0]*limit
    for index in indices:
        value = tag(index)
        square = field.mul(value, value)
        power = value
        for j in range(limit):
            row[j] ^= power
            power = field.mul(power, square)
    return row


def recover(field, odd):
    roots = split_roots(field, locator(field, odd))
    if roots is None or 0 in roots:
        return None
    indices = sorted(root-(1 << 27) for root in roots)
    return indices if moments(field, indices, len(odd)) == odd else None


def supports(field):
    rng = Random(24055)
    stats = Counter()
    for limit in (4, 6, 9, 10, 11, 12):
        for count in range(limit+1):
            positions = sorted(rng.sample(range(-94906265, 94906266), count))
            row = moments(field, positions+[17, 17, -93, -93], limit)
            assert recover(field, row) == positions
            stats["decoded"] += 1
            if count == limit:
                assert recover(field, row[:-1]) != positions
                stats["missing power"] += 1
    # A translated 3-dimensional binary subspace has vanishing power sums 1,3,5.
    pair = [list(range(-8, -4)), list(range(-4, 0))]
    assert moments(field, pair[0], 3) == moments(field, pair[1], 3)
    assert moments(field, pair[0], 4) != moments(field, pair[1], 4)
    assert tag(-(1 << 26)) % (1 << 27) == tag(1 << 26) % (1 << 27)
    print("Support tests", dict(stats))


def high_weights(field, bits, limit):
    """Boolean expansion on signed high coordinates, using a finite difference transform."""
    width = 1 << bits
    rows = [moments(field, [i if i < width//2 else i-width], limit) for i in range(width)]
    for j in range(bits):
        for i in range(width):
            if (i >> j) & 1:
                rows[i] = [a ^ b for a, b in zip(rows[i], rows[i ^ (1 << j)])]
    for i, row in enumerate(rows):
        for h, value in enumerate(row):
            assert not value or i.bit_count() <= (2*h+1).bit_count()
    return rows


def quartic_check(field):
    """Extract mixed fourth differences on the selected three-spaced subcube."""
    values = {}
    seen = 0
    for four in combinations(range(13), 4):
        difference = 0
        for size in range(5):
            for subset in combinations(four, size):
                index = 3*sum(1 << (2*j) for j in subset)
                if index not in values:
                    assert index % 3 == 0 and 0 <= index < 94906265
                    values[index] = field.power(tag(index), 15)
                difference ^= values[index]
        assert difference != 0
        seen += 1
    print("Nonzero quartics on selected subcube", seen, "evaluated tags", len(values))


def sections(field):
    bits, limit = 6, 4
    weights = high_weights(field, bits, limit)
    series = factor(63)
    stats = Counter()
    for y in range(2, 129, 2):
        if y % 3 == 0:
            continue
        answer, _, _ = coefficients(series, y)
        for stride in (2, 4, 8):
            for low in range(stride):
                indices = [(u-low)//stride for u, count in answer.items()
                           if count % 2 and u % stride == low]
                assert all(-32 <= i < 32 for i in indices)
                direct = moments(field, indices, limit)
                row = [0]*limit
                for j, weight in enumerate(weights):
                    if not any(weight):
                        continue
                    index = stride*j+stride-1
                    bit = sum(count for u, count in answer.items()
                              if (u+stride-1-low) & index == index) % 2
                    if bit:
                        row = [a ^ b for a, b in zip(row, weight)]
                assert row == direct
                stats["sections"] += 1
                kind = "empty" if not indices else "within" if len(indices) <= limit else "over"
                stats[kind] += 1
                if len(indices) <= limit and stride == 2:
                    assert recover(field, row) == sorted(indices)
                    stats["decoded"] += 1
    print("Shifted integer sections", dict(stats))


if __name__ == "__main__":
    prices()
    binary = check_field()
    supports(binary)
    quartic_check(binary)
    sections(binary)
