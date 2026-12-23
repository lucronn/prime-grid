"""Consecutive floor differences, short bins and wrapped affine fits to the prime row."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import factorial, gcd, isqrt, lcm, prod
from operator import xor

import numpy as np

from prime_cache_edges import actual_points
from prime_cube_compact import LOG_HI
from prime_moment_row import evaluate
from prime_row_origin import H, K_LOG, crt
from prime_row_shared import LENGTH
from prime_scalar_bands import band
from structure import primes_through
from theta_decode import Field, powers


def slot_mask(anchor, step, length, n, moving=True):
    """Return the surviving progression as a bit mask, with the strict moving cut."""
    start = max(0, 1+(n*n-anchor)//step) if moving else 0
    g = gcd(step, n)
    if start >= length or anchor % g:
        return 0
    period = n//g
    if period == 1:
        return (1 << length)-(1 << start)
    residue = -(anchor//g)*pow(step//g, -1, period) % period
    first = start+(residue-start) % period
    return sum(1 << i for i in range(first, length, period))


def floor_masks(anchor, step, length):
    """Accumulate only nonempty rows of the two consecutive floors in small chunks."""
    masks = Counter()
    for i in range(length):
        label = anchor+i*step
        end = isqrt(label-1)
        for start in range(1, end+1, 65536):
            coordinates = np.arange(start, min(start+65536, end+1), 2, dtype=np.int64)
            hits = label//coordinates - (label-1)//coordinates
            for n in coordinates[hits != 0]:
                masks[int(n)] |= 1 << i
    return masks


def norm_mask(anchor, step, length):
    labels = [anchor+i*step for i in range(length)]
    return reduce(xor, (1 << i for i, _, _ in actual_points(labels)), 0)


def collect(masks, width, tags):
    bins = Counter()
    for n, mask in masks.items():
        if n == 1:
            continue
        bins[n//width] ^= reduce(xor, (t for i, t in enumerate(tags) if mask >> i & 1), 0)
    return sum(bool(value) for value in bins.values()), reduce(xor, bins.values(), 0)


def low_cases():
    stats = Counter()
    totals = Counter()
    for length in (3, 7, 15):
        wheel = lcm(96, prod(primes_through(length+1)))
        field = Field(length.bit_length())
        for scale in (1, 5, 11, 17):
            step = wheel*scale
            count = 0
            for anchor in range(31, step, 96):
                if anchor <= length*length or gcd(anchor, wheel) > 1:
                    continue
                stats["nonunit anchors"] += gcd(anchor, step) > 1
                masks = floor_masks(anchor, step, length)
                expected = norm_mask(anchor, step, length)
                assert reduce(xor, masks.values()) == expected
                limit = isqrt(anchor+(length-1)*step)
                uncut = 0
                for n in range(1, limit+1, 2):
                    assert slot_mask(anchor, step, length, n) == masks[n]
                    uncut ^= slot_mask(anchor, step, length, n, False)
                    stats["contracted coordinates"] += 1
                stats["uncut errors"] += uncut != expected
                stats["proper hits"] += sum(mask.bit_count() for n, mask in masks.items() if n > 1)
                stats["proper coordinates"] += len(masks)-1
                for power in {3: (1,), 7: (1, 3), 15: (1, 7)}[length]:
                    root = field.power(field.generator(), power)
                    tags = powers(field, root, length)
                    for width in (1, 4, 16, 64):
                        surviving, value = collect(masks, width, tags)
                        assert value == evaluate(field, expected, root)
                        totals[width] += surviving
                    stats["phases"] += 1
                count += 1
                stats["rows"] += 1
                stats["labels"] += length
                if count == 16:
                    break
    assert stats["uncut errors"] and stats["nonunit anchors"]
    print("low cases", dict(stats), "nonzero bins over phases", dict(totals))


def toy_guards(reverse):
    primes = (11, 17, 23)
    modulus = 96*prod(primes)
    shifts = tuple(2-i if reverse else i for i in range(3))
    offsets = {p: 3+i-shifts[i] for i, p in enumerate(primes)}
    start = crt({96: 0, **offsets})
    base = crt({96: 31, **{p: -(3+i)*offsets[p] for i, p in enumerate(primes)}})
    accepted = []
    stats = Counter()
    for j in range(1, 9):
        step = start+j*modulus
        for anchor in range(base, step, modulus):
            if anchor <= 9:
                continue
            stats["proposals"] += 1
            for i, p in enumerate(primes):
                first, high = anchor+(3+i)*step, anchor+(step+shifts[i])*step
                assert first % p == high % p == 0
                if first % (p*p) == 0 or high % (p*p) == 0:
                    break
            else:
                accepted.append((anchor, step))
        if j >= 4 and len(accepted) >= 4:
            break
    assert len(accepted) >= 4
    stats["accepted"] = len(accepted)
    tags = powers(Field(2), 2, 3)
    for index, (anchor, step) in enumerate(accepted[:4]):
        low = floor_masks(anchor, step, 3)
        upper = anchor+step*step
        high = floor_masks(upper, step, 3)
        assert norm_mask(anchor, step, 3) == reduce(xor, low.values())
        assert norm_mask(upper, step, 3) == reduce(xor, high.values()) == 0
        filtered = 0
        for n, mask in high.items():
            assert mask == slot_mask(upper, step, 3, n)
            if gcd(n, modulus) == 1:
                filtered ^= mask
            else:
                stats["guard hits"] += mask.bit_count()
        stats["wrong wheel errors"] += bool(filtered)
        for i in range(3):
            label = upper+i*step
            assert isqrt(label) == step+i//2
            for e in range(i//2+1):
                assert label % (step+e) == anchor-e*(i-e) > 0
            e = 1
            while e*(e+i+1) < step-anchor:
                assert label % (step-e) == anchor+e*(e+i)
                e += 1
            stats["checked upper gaps"] += 1
        combined = low.copy()
        for n, mask in high.items():
            combined[n] ^= mask
        for width in (1, 4, 16, 64):
            raw_count, raw = collect(low, width, tags)
            joined_count, joined = collect(combined, width, tags)
            assert raw == joined
            stats["low bins", width] += raw_count
            stats["joint bins", width] += joined_count
        if index == 0:
            ordinary, true_high, aligned = band(anchor, step)
            assert ordinary == reduce(xor, low.values()) and true_high == 0
            assert aligned == ordinary ^ 6
            stats["independent aligned replay"] += 1
    print("guard rows", "reversed" if reverse else "straight", dict(stats))


def hit_counts(modulus, common):
    """Counts with distance to the nearest integer strictly above 1/8 on each subgrid."""
    first, stop = modulus//8+1, (7*modulus+7)//8
    return [(stop-1-r)//common-(first-1-r)//common for r in range(common)]


def small_triples():
    stats = Counter()
    for m in (30, 210):
        for step in (m, 11*m):
            triples = []
            for n in range(19, 301, 18):
                group = n, n+6, n+12
                modulus = prod(group)
                if gcd(modulus, m*step) > 1:
                    continue
                triples.append(modulus)
                for a in range(257):
                    for endpoint in (0, 1):
                        label = 1+m*a-endpoint
                        x, y, z = (F(label % t, t) for t in group)
                        assert (y-x+F(6*label, n*(n+6))) % 1 == 0
                        delta = x-2*y+z
                        assert (delta-F(72*label, modulus)) % 1 == 0
                        residual = delta-round(delta)
                        fits = abs(residual) <= F(1, 8)
                        # After shifting the last lift, project onto the line in sup norm.
                        line = x-residual/4, y+residual/4, z-round(delta)-residual/4
                        assert line[0]-2*line[1]+line[2] == 0
                        errors = [v-w-round(v-w) for v, w in zip((x, y, z), line)]
                        assert (max(map(abs, errors)) <= F(1, 32)) == fits
                        stats["accepted after wrap only"] += fits and abs(delta) > F(1, 8)
                        stats["no line"] += not fits
                        stats["observations"] += 1
            stats["triples"] += len(triples)
            stats["panels below four"] += len(triples) < 4
            for u, v in combinations(triples[:4], 2):
                common = gcd(u, v)
                left, right = hit_counts(u, common), hit_counts(v, common)
                for size, counts in ((u, left), (v, right)):
                    assert all(abs(4*c*common-3*size) <= 4*common for c in counts)
                pairs = sum(a*b for a, b in zip(left, right))
                joint = F(pairs, lcm(u, v))
                raw = F(sum(left), u)*F(sum(right), v)
                stats["dependent pairs"] += raw != joint
                centered = joint-F(3, 4)*(F(sum(left), u)+F(sum(right), v))+F(9, 16)
                assert abs(centered) <= F(common*common, u*v)
                stats["pairs"] += 1
    print("small triples", dict(stats))
    assert stats["no line"] and stats["accepted after wrap only"] and stats["dependent pairs"]


def bounds():
    # A first small-coordinate hit, with a second coordinate anywhere in either band.
    slots, width, minimum = LENGTH, 2**128, 2**16384
    acceptance = F(".803")
    near = 4*slots**2*(F(2**27*width*(width+1), minimum-1)+F(width, 2**400))
    assert F(2*H, 21) < 2**25
    assert 256 < 370*F(".693")
    same = 2*slots**2*(F(2**370, 2**2048)+F(1, 2**400))
    assert (same+near)/acceptance < F(1, 2**227)
    small_mean = slots*16384*(1+16384*LOG_HI+F(1, 2**400))/acceptance
    rate = 8*320*10**9
    loss = small_mean/(200000*rate)
    assert loss < F(".00096")
    assert 17800000*127 > 17645511*128
    overrun = F(".50887")-loss-F(1, 2**227)
    success = F(".263476")/(F(".263476")+overrun)
    assert overrun > F(".50790") and success < F(".342")
    print("isolation exponent, small-bit mean, loss, overrun floor, success upper",
          227, float(small_mean), float(loss), float(overrun), float(success))

    # Three-entry sieve and the centered grid moment, uniformly at a fixed slope.
    density = F(25, 32)*F(49, 54)*(1-F(192, 1000))*F(3, 38)**3
    assert 3*sum(F(8, 3)**j/factorial(j) for j in range(12)) > 38
    assert F(8**48, factorial(48)) < F(1, 2**48)
    starts = 2**2048//18-2
    retained = starts*(density-F(1, 2**48))-48*2**(31*47)
    assert retained > 2**2032
    assert (2**2048//630-2)*(density*F(35, 8)-F(1, 2**48))-48*2**(31*47) > 2**2029
    assert 2*8193*3+12288 < K_LOG
    scaled = (F(".188")+2**2048*F(2, 2**12288))/acceptance
    assert scaled < F(1, 4)
    assert 4*2*slots*F(2**1000, 4*2**2032) < F(1, 2**1010)
    assert 2*slots*2**2048*F(2, 2**8192)/acceptance < F(1, 2**6120)
    assert rate*17645511 < 2**80
    print("triple density lower, scaled centered second moment upper", float(density), float(scaled))


if __name__ == "__main__":
    bounds()
    small_triples()
    low_cases()
    toy_guards(False)
    toy_guards(True)
