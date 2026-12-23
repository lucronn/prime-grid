"""Dyadic separation and guard estimates for repeated reflected products."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod

import numpy as np

from prime_reflection import signs
from prime_shared_distance import addresses
from probe import LO, HI, exp_upper


RANGES = (
    (2, 8, 7, 11, ".10"),
    (10, 28, 9, 8, ".030"),
    (30, 86, 11, 6, ".0097"),
    (88, 222, 13, 5, ".0037"),
    (224, 500, 15, 4, ".00126"),
    (502, 1024, 16, 4, ".00057"),
)


def pricing():
    width = 66_000_000
    assert 8192+width+21 < 83_048_426-2**24
    assert 8192-1596 > 103*24+16
    assert 166_096_404 < 102*1_629_000
    assert 1+2050*(1+63*HI) < 91_700
    assert 8*F("1.24") > F(22, 7)**2
    assert F(1, 2) < (1-HI*F(".422"))**2
    epsilon = F(1_629_000*91_700+1025*2**21, 2**94)
    denominator = 1-F(276, 2**94)
    risk = F(0)
    minimum = width
    covered = []
    for low, high, g, order, threshold in RANGES:
        alpha = F(threshold)
        stride = g-2
        sample = width//stride
        unit = F(1, 2**stride)+F(24*order, sample)
        base = 48*(F("1.24")/alpha)**order*(unit**order+epsilon)
        assert base < 1
        charge = base/(2*(1-base)*denominator)
        risk += charge
        best = width
        for size in range(low, high+1, 2):
            covered.append(size)
            isolated = width*size*(1-(size-1)*alpha)
            pivot = F(15, 2**(g+5))*(1-F(size-1, 2**(g+4)))
            bound = F(".422")*isolated*pivot/(g+5)
            best = min(best, bound)
        minimum = min(minimum, best)
        print("sizes, g, risk, bits", low, high, g, float(charge), int(best))
    assert covered == list(range(2, 1025, 2))
    assert minimum > 3200 and risk < F(".055311")
    assert 3**200 < 2**317
    assert 3+(2*83_048_426+1)*HI < 2**27
    assert F("12.59690")*exp_upper(F(512, 10*1129)) < F("13.2")
    for remainder, z, ratio, cap in ((0, 680, "12.59690", ".215667"),
                                     (512, 420, "13.2", ".327364")):
        assert (1+2*z*HI)**2 < 2**24
        error = 27+11+F(317, 200)*1024+remainder+2*z+24-3200
        assert error < -110
        upper = risk+6*(1+F(1, 2**100))*F(ratio)/(z*LO)
        assert upper < F(cap)
        print("r, z, combined grid risk, total cap", remainder, z, float(risk), float(upper))


def run_moment(length, g, base):
    """A fair binary word, with state equal to the capped final run length."""
    mass = [F(0)]*g
    mass[1] = F(1)
    for _ in range(1, length):
        after = [F(0)]*g
        for j in range(1, g):
            after[1] += mass[j]/2
            after[min(j+1, g-1)] += mass[j]*(base if j == g-1 else 1)/2
        mass = after
    return sum(mass)


def runs():
    count = 0
    for length, g in ((6, 2), (8, 3), (10, 4)):
        base = F(9, 5)
        total = F(0)
        for bits in product((0, 1), repeat=length):
            hits = sum(len(set(bits[j:j+g])) == 1 for j in range(length-g+1))
            total += base**hits
            count += 1
        assert total == 2**length*run_moment(length, g, base)
    print("fair-word run controls", count)
    for g, base, lam, alpha in ((6, F("1.8"), F("1.06117"), F(".293")),
                                  (10, F("1.9"), F("1.01268"), F(".18"))):
        # Positive supersolution for the run-weighted transition matrix.
        v = F(1)
        for _ in range(g-2):
            v = 2*lam*v-1
        assert (2*lam-base)*v >= 1
        # alpha is a terminating decimal. Raise to 10000 to avoid roots.
        scaled = int(10_000*alpha)-1
        assert scaled > 0
        # Convenient rational lower bounds for base^(alpha−.0001).
        lower = F("1.1878") if g == 6 else F("1.1223")
        assert lower**10_000 < base**scaled
        factor = 48*2**21*(lam/lower)**206
        assert factor < 1
        risk = lower**(g-1)*factor/(2*lam*(1-factor)*(1-F(276, 2**94)))
        force = F(1, 2**g)*(1-F(3 if g == 6 else 5, 2**g))
        bits = F(".422")*force*66_000_000*(1-(3 if g == 6 else 5)*alpha)/(g+1)
        print("entropy estimate g, risk, exponent from reference alone", g, float(risk), int(bits))


def kernel_constant(radius, stride, powers):
    terms = {0: 1}
    for index in powers:
        following = Counter()
        for at, weight in terms.items():
            for j in range(1-radius, radius):
                following[at+(j << (index*stride))] += weight*(radius-abs(j))
        terms = following
    return F(terms[0], radius**(2*len(powers)))


def moments():
    count = failed = 0
    for stride in (1, 2, 3):
        radius = 2**stride
        for powers in ((0, 1), (0, 1, 2), (0, 1, 1), (0, 0, 2)):
            distinct = sorted(set(powers))
            literal = kernel_constant(radius, stride, powers)
            stripped = kernel_constant(radius, stride, distinct)
            assert literal <= stripped == F(1, radius**len(distinct))
            failed += kernel_constant(radius, stride-1, distinct) > stripped
            count += 1
    assert failed
    print("Fejer moments, shorter stride changes", count, failed)


def rounded():
    # Exact small shifts with a long dyadic upper plateau.
    primes, nums, wheel, height = (11, 17, 23), (1, 2, 2), 15, 87
    _, _, shifts = addresses(wheel, 2**height, 8, primes, nums)
    p = prod(primes)
    count = close = 0
    for left, right in combinations(range(8), 2):
        diff = wheel*(shifts[left]-shifts[right])
        h = sum(((left >> i & 1)-(right >> i & 1))*nums[i]*(p//r)
                for i, r in enumerate(primes))
        assert abs(p*diff-(h << height)) < 6*p*wheel
        for i in range(28, 73):
            den = 1 << i
            raw = diff % den
            frac = (h << (height-i)) % p
            for g in (2, 3, 6):
                prefix = (frac << g)//p
                same = prefix in (0, 2**g-1)
                assert same == (min(raw, den-raw)*2**g <= den)
                count += 1
                close += same
    assert 0 < close < count
    print("signed dyadic comparisons, close", count, close)


def guards():
    """Verify the true mixed derivative and the minimum number of complete bins."""
    stats = Counter()
    i = j = 5
    d = i+j+1
    size, guard, g = 1 << i, 4, 2
    x = np.arange(2*size)
    y = np.arange(2*size)
    for offsets in ((0, 9, 17, 25, -5, 3), (0, 1, 2, 3, 4, 5), (0, -12, 13, 23, 6, 15)):
        high = [0, -3, 7, 9, 16, -12]
        for s in (2, 4, 6):
            for tail in combinations(range(1, 6), s-1):
                slots = (0,)+tail
                matrix = np.ones((2*size, 2*size), dtype=np.int16)
                for slot in slots:
                    matrix *= signs(x+offsets[slot], y+high[slot], d+1)[0]
                left = prod(1-2*(((x+offsets[t]) >> i) & 1) for t in slots)
                right = prod(1-2*(((y+high[t]) >> j) & 1) for t in slots)
                for adjacent in (0, 1):
                    value = matrix if not adjacent else matrix*signs(x+3, y-4, d)[0]
                    product4 = value[:size, :size]*value[size:, :size]
                    product4 *= value[:size, size:]*value[size:, size:]
                    expected = left[:size, None]*right[None, :size]*(-1)**adjacent
                    assert np.array_equal(product4, expected)
                    stats["mixed derivatives"] += size**2
                isolated = sum(all(min((offsets[t]-offsets[u]) % size,
                                       (offsets[u]-offsets[t]) % size) >= size >> g
                                   for u in slots if t != u) for t in slots)
                bins = left[:size].reshape(1 << guard, -1)
                minimum = min(np.all(bins == sign, axis=1).sum() for sign in (1, -1))
                assert 2*minimum >= isolated*((1 << (guard-g))-1)
                stats["bad without isolation"] += 2*minimum < s*((1 << (guard-g))-1)
                stats["isolated vertices"] += isolated
                high_rows = right[:size].reshape(1 << guard, -1)
                usable = sum(row.min() == row.max() for row in high_rows)
                assert usable >= (1 << guard)-s+1
                stats["panels"] += 1
    assert stats["bad without isolation"] and stats["isolated vertices"]
    print("guard checks", dict(stats))


if __name__ == "__main__":
    pricing()
    runs()
    moments()
    rounded()
    guards()

