"""Scattered digits of the actual candidate in a per-survivor vote."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_bulk import START_BITS, WHEEL_BITS
from prime_norm_window_sampler_occupancy import BLOCKS, V_MAX, WIDTH, interval
from quadratic_line_radius_strip_ternary_line import trial


LOW = 25_780_000
HIGH = 26_650_000
ORDER = 40
CALLS = 53
BITS = 972_800
DECIMAL = 292_800


def physical():
    ctx.prec = 180
    two = arb(2)
    lo, hi = interval(32)
    assert -lo.log() < arb(".5") and hi < arb(".62568")
    assert prime_density(arb(V_MAX))-two**-64 > arb("1.07e-7")
    # Condition on the first intercept. The other lines have uniform marginals.
    bad = (1 + (WIDTH-1)*arb(".626"))/20964 + (BLOCKS-1)*arb("1e-6") + two**-55
    assert bad < arb(".98")
    assert F(1, 2**41*factorial(41)) < F(1, 2**201)
    assert 32*(ORDER+1)+1-START_BITS < -201
    print("bad-grid upper at fixed survivor", float(bad))

    log2 = two.log()
    max_wheel = 110_730_949 + WHEEL_BITS*82_025
    assert 69_863_450*arb(3).log()/log2 < 110_730_949
    # Two clipped edge chunks per low class, including the 25 decimal classes.
    assert max_wheel+2*32*ORDER+4*HIGH+15 < START_BITS-201
    assert DECIMAL*arb(10).log() < BITS*log2
    assert BITS == 15_200*64
    assert CALLS*BITS//2+2-LOW == -798
    assert H//LOW == 12
    x, y = LOW*log2, HIGH*log2
    reciprocal = ((y-1/(2*y))/(x+1/(2*x))).log() - two**-LOW
    assert reciprocal > arb(".033")
    print("log2 wheel upper, reciprocal sum lower", max_wheel, float(reciprocal))

    for calls in (CALLS-1, CALLS):
        gain = F(".033")/12 * F("1.07e-7") * F(3, 5)**calls
        cost = F(".626") * F(2, 5)**calls
        assert (gain-cost > F(1, 2**78)) == (calls == CALLS)
        print("calls, prime contribution lower, composite upper, gap",
              calls, float(gain), float(cost), float(gain-cost))


def windows(base, length):
    """Two small free-digit sets and one singleton for exact character checks."""
    for free in ((0, length-1), (1, 2), ()):
        start = sum(base**i for i in range(length) if i not in free)
        yield [start + sum(v*base**i for i, v in zip(free, digits))
               for digits in product(range(base), repeat=len(free))]


def pair_count(left, right, width, base, divisor):
    """z=1 mod 3 and 1+base*z=0 mod divisor by residue histograms."""
    period = 3*divisor
    target = next(z for z in range(1, period, 3) if (1+base*z) % divisor == 0)
    lows = Counter(x % period for x in left)
    return sum(lows[(target-width*y) % period] for y in right)


def band_checks():
    stats = Counter()
    primes = (11, 13)
    for base, length in ((2, 12), (10, 4)):
        width = base**length
        for d in (1, 7):
            m = 3*d
            common = m*prod(primes)
            frequencies = sorted((a*common//p + h*common//m) % common
                                 for p in primes for a in range(1, p) for h in range(m))
            gaps = [y-x for x, y in zip(frequencies, frequencies[1:]+[frequencies[0]+common])]
            assert min(gaps)*width >= common
            assert sorted(x*width % common for x in frequencies) == frequencies
            stats["frequencies"] += len(frequencies)
            energies = []
            cells = list(windows(base, length))
            for cell in cells:
                # Parseval on each full cyclic group, omitting numerator zero at p.
                def energy(period):
                    counts = Counter(x % period for x in cell)
                    return period*sum(count**2 for count in counts.values())

                total = sum(energy(m*p)-energy(m) for p in primes)
                assert 0 <= total <= 2*width*len(cell)
                energies.append(total)
            for i, left in enumerate(cells):
                for j, right in enumerate(cells):
                    baseline = pair_count(left, right, width, base, d)
                    band = sum(m*(pair_count(left, right, width, base, d*p)-F(baseline, p))
                               for p in primes)
                    direct = F(0)
                    for x, y in product(left, right):
                        z = x+width*y
                        n = 1+base*z
                        if z % 3 == 1 and n % d == 0:
                            direct += m*sum(int(n % p == 0)-F(1, p) for p in primes)
                    assert direct == band
                    assert (min(primes)*band)**2 <= energies[i]*energies[j]
                    stats["pairs"] += len(left)*len(right)
                    stats["bands"] += 1
                    stats["nonzero"] += band != 0
    assert stats["nonzero"] > 0
    print("exact band checks", dict(stats))


def test_digits(n, base):
    """Adaptive digit reads with a repeated-position branch."""
    first = n//base**4 % base
    next_index = (first+3) % 7
    second = n//base**next_index % base
    return first, next_index, second


def miniature():
    stats = Counter()
    low = (7, 11, 13)
    high = (17, 19, 23, 29)
    offset, step, length = 101, 120, 4096
    for base, scale, classes, width in ((2, 8, 1, 2**12), (10, 1000, 25, 100)):
        modulus = step*classes//scale
        seen = set()
        for r in range(classes):
            first_z, suffix = divmod(offset+step*r, scale)
            end = first_z+modulus*len(range(r, length, classes))
            for start in range(first_z//width*width, end, width):
                whole = first_z <= start and start+width <= end
                stats["complete" if whole else "edges"] += 1
                leaves = Counter()
                for z in range(start, start+width):
                    n = suffix+scale*z
                    digits = test_digits(n, base)
                    leaves[digits] += 1
                    if z % modulus != first_z % modulus or not first_z <= z < end:
                        continue
                    x = r+classes*((z-first_z)//modulus)
                    assert n == offset+step*x and x not in seen
                    seen.add(x)
                    count = sum(n % p == 0 for p in low)
                    upper = 1-count+comb(count, 2)
                    hits = sum(n % p == 0 for p in high)
                    assert upper-int(count == 0) == comb(count, 3)
                    assert trial(n) <= upper*(1-F(hits, len(high)))
                    stats["labels"] += 1
                    stats["excess"] += upper > (count == 0)
                    stats["repeated"] += digits[1] == 4
                if whole:
                    # In an aligned auxiliary chunk, observed moving digits are fair.
                    for (_, second, _), count in leaves.items():
                        active = sum(scale <= base**j < scale*width for j in {4, second})
                        assert count*base**active == width
                        stats["leaves"] += 1
        assert seen == set(range(length))
    assert stats["excess"] and stats["repeated"]
    print("clipped-digit checks", dict(stats))


if __name__ == "__main__":
    physical()
    band_checks()
    miniature()
