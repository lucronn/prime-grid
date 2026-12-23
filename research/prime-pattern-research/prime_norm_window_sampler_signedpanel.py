"""Two-sided GRH transfer for functions of complete local occupancy records."""

from fractions import Fraction as F
from itertools import product
from math import prod

from flint import arb, ctx

from prime_norm_prefix import H
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_cubic import pi

WINDOW = 100_000
MARGIN = START_BITS-H//2-30
GUARD = 10_000


def estimate(g, bits, n):
    two = arb(2)
    ln2 = two.log()
    a, b = g*ln2, 40*ln2
    cutoff = 2**g
    mass = ((b+1/(2*b))/(a-1/(2*a))).log()
    weighted = 40-g+80/(2*a*a-1)
    mean = n*(1+two**-g)*weighted
    root = n*mass/ln2
    factor = arb(cutoff+1)/(cutoff-n)
    left = MARGIN-GUARD-bits-WINDOW-10-100
    level = ((left-root*(1+2*factor))/3).floor().unique_fmpz()
    if level <= mean:
        return 0, 0
    if level >= 2*mean:
        level = (mean*arb("1.9")).floor().unique_fmpz()
    power = (level*(arb(level)/mean).log()-level+mean)/(40*ln2)
    assert 1 < arb(level)/mean < 2
    assert 3*level+(1+2*factor)*root <= left
    assert 113_000_000+bits+WINDOW+3*int(level)+40 < H-34
    return int(level), int(power.floor().unique_fmpz())


def bounds():
    two = arb(2)
    ln2 = two.log()
    origin = 3+209_590_327*arb(3).log()/ln2
    assert 3+110_730_949+2**21+START_BITS+60 < origin-364_000
    a = 40*ln2
    theta = arb.const_euler().exp()*(a+1/(2*a))/(origin*ln2)
    assert MARGIN == 52_903_550 and theta < arb("2.15e-7")
    print("origin log2, theta upper", float(origin), float(theta))
    bits = 0
    previous = pi(2**20)
    for g in range(20, 26):
        if g > 20:
            count = pi(2**g)
            bits += g*(count-previous)
            previous = count
        probe = estimate(g, bits, 524_289)
        low, high = 20_000, 1_000_000
        while low+1 < high:
            mid = (low+high)//2
            if estimate(g, bits, mid)[1] >= 1024:
                low = mid
            else:
                high = mid
        level, exponent = estimate(g, bits, low)
        assert exponent >= 1024 > estimate(g, bits, high)[1]
        print("global, bits, 524289 level and power, support, level, exponent",
              g, bits, *probe, low, level, exponent)
        if g == 24:
            assert bits == 23_130_658 and probe[1] >= 2159
        if g == 22:
            assert low >= 786_433


def controls():
    sizes = (5, 7, 11, 13)
    costs = (3, 3, 4, 4)
    distinguished = (2, 1, 3, 2)
    checks = tails = signed = 0
    for conditioning in (False, True):
        rates = [F(k, p-int(conditioning)) for p, k in zip(sizes, distinguished)]
        for cutoff in (3, 5, 7, 9, 12):
            masks = tuple(product((0, 1), repeat=len(sizes)))
            def cost(mask):
                return sum(a*b for a, b in zip(mask, costs))
            kept = [m for m in masks if cost(m) <= cutoff]
            partial = [m for m in masks if cost(m) <= cutoff+max(costs)]
            norm = sum(prod(r/(1-r) for i, r in zip(m, rates) if i) for m in kept)
            moment = cdf = 0
            tilt = F(6, 5)
            for word in masks:
                probability = prod(r if x else 1-r for x, r in zip(word, rates))
                values = [(r-x)/(1-r) for x, r in zip(word, rates)]
                poly = sum(prod(v for b, v in zip(m, values) if b) for m in kept)
                assert (poly/norm)**2 >= int(not any(word))
                moment += probability*poly**2
                cdf += probability*int(cost(word) <= cutoff)
                upper = sum(prod((tilt**t-1)*x for x, t, i in zip(word, costs, m) if i)
                            for m in partial)
                if cost(word) > cutoff:
                    assert upper >= tilt**cutoff
                    tails += 1
                checks += 1
            assert moment == norm and cdf == norm*prod(1-r for r in rates)
    # Two independent ways to average arbitrary signed functions under survival.
    words = list(product(*(range(p) for p in sizes)))
    target = (2, 5, 4, 0)
    surviving = [x for x in words if all(a != b for a, b in zip(x, target))]
    restricted = list(product(*([a for a in range(p) if a != t]
                                for p, t in zip(sizes, target))))
    density = prod(F(p-1, p) for p in sizes)
    for mask in range(16):
        def score(word):
            return (-1)**sum(bool(mask >> j & 1) and x < distinguished[j]
                             for j, x in enumerate(word))
        assert F(sum(map(score, surviving)), len(words)) == (
            density*F(sum(map(score, restricted)), len(restricted)))
        signed += 1
    print("weighted masks, crossings, signed identities", checks, tails, signed)


if __name__ == "__main__":
    with ctx.workprec(192):
        bounds()
    controls()
