"""Shared scalar channels for the nine-bit square, with free input parity."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod


N = 1 << 21
K = 4096
MAX_RISK = F(2, 10**11)
REPEATS = 8
PAD = 12 * REPEATS


def prices():
    warps = N // 32
    saving = 1024 * (641 + 591 + 1286)
    remaining = saving - 14 * warps
    assert remaining == 1660928 and F(remaining, warps) == F(811, 32)
    assert (K*159)**1344 > 2**(32*811)
    assert (N//2)//160 == 6553
    assert (2**18 - 1)**2 > 2**32 and 3**21 > 2**32
    print("Visits saved, repair, remaining", saving, 14*warps, remaining)
    for jobs in (2, 8, 16, 30, 32):
        channels = (811*jobs - 1)//1344
        assert 42*warps*channels < remaining*jobs <= 42*warps*(channels+1)
        print("Jobs, last affordable channels, gap at next",
              jobs, channels, F(42*warps*(channels+1), jobs) - remaining)


def affinity_squared(g, d, width):
    """Lower bound the squared affinity at every integer shift up to d."""
    radius = (d + 1)//2
    assert g >= 2*(width + radius)
    mass = 1 - F(3*g*g, 16*width**4)
    assert mass > 0
    ratio = prod(F((g-2*j)**2 - 4*width**2, (g+2*j+2)**2 - 4*width**2)
                 for j in range(radius))
    return mass**2 * ratio


def bounds():
    # For each pad bit the two nonzero endpoint choices must both stay positive.
    for j in range(12):
        first = min(6, j)
        a = 2 << first
        b = 2 << (j - first)
        assert a*b//4 == 1 << j
        # At 128 either sign has the correct magnitude.
        good = prod(F(256-v, 256) for v in (a, b) if v < 128)
        assert good >= F(74, 100)
    for bits in (29, 31, 32):
        results = []
        for jobs in range(2, 33):
            channels = (811*jobs - 1)//1344
            size = 2**(bits * channels)
            d = next(i for i in range(1, 160) if (K*i)**jobs >= size)
            assert (K*(d-1))**jobs < size <= (K*d)**jobs
            g = (N//2)//jobs - PAD
            table = 1 - 12*jobs * F(26, 100)**REPEATS
            affinity = affinity_squared(g, d, 4*(isqrt(g-1)+1))
            assert 0 < affinity < 1
            floor = table * affinity**jobs / (4*jobs)
            assert floor > MAX_RISK
            results.append((floor, jobs, channels, d, g))
        floor, *args = min(results)
        print("Bits, worst floor, jobs, channels, shift, random pairs",
              bits, float(floor), *args)
        print("Pair floor", float(results[0][0]))


def square(x, index):
    return sum(a*x[index-i]*(1 if i <= index else -1) for i, a in enumerate(x))


def sample(z, offset):
    """A small even input giving 8z at the last output."""
    x = [0]*16
    a, rem = divmod(z, 4)
    b, c = divmod(rem, 2)
    pairs = [(4, 4)]*a + [(4, 2*b), (2, 2*c)]
    assert len(pairs) <= 4
    for i, (u, v) in enumerate(pairs, offset):
        x[i], x[-1-i] = u, v
    assert square(x, 15) == 8*z and all(a % 2 == 0 for a in x)
    return x


def mixtures():
    """Exhaust one shared square and check the two separate channel controls."""
    rows = [(a, b, sample(a, 0), sample(b, 4)) for a, b in product(range(9), repeat=2)]
    rejected = recovered = linked = cross = 0
    for q in (11, 13, 17, 19, 23, 29, 31):
        for r, s in product(range(q), repeat=2):
            observations = {}
            for a, b, x, y in rows:
                z = [(r*u + s*v) % q for u, v in zip(x, y)]
                answer = square(z, 15) % q
                assert answer == 8*(r*r*a+s*s*b) % q
                tags = (square(x, 15) % 512, square(y, 15) % 512)
                if answer in observations:
                    assert observations[answer] != tags
                    rejected += 1
                    break
                observations[answer] = tags
            else:
                raise AssertionError((q, r, s))
        for a, b, x, y in rows:
            first = square([u+v for u, v in zip(x, y)], 15)
            second = square([u+2*v for u, v in zip(x, y)], 15)
            beta = (second-first)*pow(24, -1, q) % q
            alpha = (first*pow(8, -1, q)-beta) % q
            assert (alpha, beta) == (a, b)
            recovered += 1
            assert square([2*u for u in x], 15)*pow(32, -1, q) % q == a
            linked += 1
            cross += (square([2*u for u in x], 15)-2*square(x, 15)) % q != 0
    assert cross
    print("Failed scalar mixes, invertible pairs, linked pairs, visible cross terms",
          rejected, recovered, linked, cross)


def sign_test():
    """For a public sign pattern the low pad and translated binomial remain uniform in law."""
    count = 0
    for signs in product((-1, 1), repeat=5):
        weights = [a*b for a, b in zip((1, 2, 4, 4, 4), signs)]
        law = Counter(sum(w*b for w, b in zip(weights, bits))
                      for bits in product((0, 1), repeat=5))
        shift = sum(min(0, w) for w in weights)
        assert law == {shift+i: comb(3, i//4) for i in range(16)}
        count += 1
    print("Signed laws", count)


def overlaps():
    """Lower-round each square root by 80 binary places and compare the bounds."""
    checks = ratios = 0
    for g in range(1, 33):
        scale = 1 << 80
        counts = [comb(g, i) for i in range(g+1)]
        loss = F(g+4, 2*(g+1)**2)
        for shift in range(1, g+2):
            total = sum(isqrt((a*b) * scale**2) for a, b in zip(counts, counts[shift:]))
            direct = F(total, scale * 2**g)
            assert direct >= 1 - shift*shift*loss
            overlap = F(sum(min(a,b) for a,b in zip(counts, counts[shift:])), 2**g)
            assert overlap >= direct**2 / 2
            if g >= 12 and shift <= 6:
                assert direct**2 >= affinity_squared(g, shift, isqrt(g))
                ratios += 1
            checks += 1
    print("Overlap and central ratio bounds", checks, ratios)


def successive():
    """Two identical low-byte inputs and square tags, two different next tags."""
    for d, radix in ((484, 535255573885629324128182618837934620010063331812),
                     (538, 574094988618953658392043778029369607617131840026)):
        s, remainder = divmod(radix, d)
        assert not remainder
        u = 256 * (isqrt(s)//256 + 1)
        assert u < radix and s < u*u < 2*s and u % 256 == u*u % 512 == 0
        assert 3*F(u*u-s, s) + F(3*67, radix) + F(8017, 10**9) < F(1, 16384)
        for a in (1, 3):
            y = [a*d*(u*u-s), a] + [0]*6
            assert max(map(abs, y)) < radix
            assert square(y, 2) % 512 == a*a
            assert (y[0] + radix*y[1]) == a*d*u*u
    print("Next-step controls", 4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable packing checks")
    prices()
    bounds()
    mixtures()
    sign_test()
    overlaps()
    successive()
