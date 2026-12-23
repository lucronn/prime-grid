"""Exact slope extraction, short middle-bit omissions and adaptive branch costs."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm

import numpy as np
from flint import arb, ctx

from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import K_BITS, X_BITS
from quadratic_line_radius import H, dyadic_high_words
from quadratic_line_radius_code import Decoder
from quadratic_line_triple_sum import split_mass


INDEX = K_BITS-H-36
C = 4*8192**2


def signed_table(width, stats):
    """Lift one signed representative per odd y using the known low three bits."""
    a = width-1
    result = np.zeros(width, dtype=np.int64)
    for start in range(1, isqrt(a*a//8)+1, 2**15):
        y = np.arange(start, min(start+2**15, isqrt(a*a//8)+1), 2, dtype=np.int64)
        square = y*y
        mask = width//8-1
        root = np.zeros_like(y)
        for _ in range(mask.bit_length()):
            root = (-square-2*root*root) & mask
        x = 1+4*root
        base = (a*a-x*x-8*square)//width
        lift = ((base-1)*x+2) % 8-2
        chosen = lift < 2
        pos = base-x*lift-(width//4)*lift*lift
        assert np.all(pos % 8 == 1)
        assert np.all((x+lift*(width//2))**2+8*square+width*pos == a*a)
        np.add.at(result, pos[chosen & (pos > 0)], 1)
        stats["signed roots"] += len(y)
        stats["oriented"] += int(chosen.sum())
    return result


def mask_checks(counts, base, scale, wheel, n, decoder, stats):
    bits = base.bit_length()-1
    wheel_sq = wheel*wheel
    flags = np.zeros(n, dtype=np.uint8)
    carry_free = np.zeros(n, dtype=np.uint8)
    high_flags = np.zeros(n, dtype=np.uint8)
    half_flags = np.zeros(n, dtype=np.uint8)
    omit = np.zeros((bits-3, n), dtype=np.uint8)
    kept_bits = 3+(bits-3)//2
    width = len(counts)
    error = scale-base
    for i in range(n):
        t = 2*i+1
        m = t*t
        target = scale*m
        high, low = divmod(target, base)
        carry = high-m
        assert isqrt(high) == t and (carry, low) == divmod(error*m, base)
        assert error % 8 == target % 8 == 1
        assert low*pow(error, -1, base) % base == m % base
        norm = (width-1)**2-width*target
        direct = sum(y % 2 for x, y in ideal_points(norm))
        assert counts[target] == direct
        flags[i] = direct % 2
        guess = base*m+low
        carry_free[i] = counts[guess] % 2 if guess % wheel_sq == 0 else 0
        stats["marks"] += int(flags[i])
        stats["pairs"] += direct
        stats["carry positive"] += int(carry > 0)
        stats["labels"] += 1
        for retain, out in ((3, high_flags), (kept_bits, half_flags)):
            start = high*base+low % (1 << retain)
            matches = counts[start:start+base:1 << retain]
            if wheel_sq > 1:
                first = ((target-start) >> retain) % wheel_sq
                matches = matches[first::wheel_sq]
            out[i] = int(matches.sum()) % 2
            if retain == 3:
                stats["high pairs"] += int(matches.sum())
                stats["high odd addresses"] += int((matches % 2).sum())
            if 1 << (bits-retain) <= wheel_sq:
                assert matches.sum() == direct
                stats["protected blocks"] += 1
        for bit in range(3, bits):
            alt = target ^ (1 << bit)
            extra = int(counts[alt]) if alt % wheel_sq == 0 else 0
            omit[bit-3, i] = (direct+extra) % 2
            if wheel_sq > 1:
                assert extra == 0
        # Test every admissible protected consecutive gap including interior ones.
        for gap in range(1, min(bits-3, wheel_sq.bit_length()-1)+1):
            for shift in range(3, bits-gap+1):
                start = target & ~(((1 << gap)-1) << shift)
                good = [v for v in range(start, start+(1 << (gap+shift)), 1 << shift)
                        if v % wheel_sq == 0]
                assert good == [target]
                stats["protected gaps"] += 1

    def word(row):
        return decoder.encode(np.flatnonzero(row))

    answer = word(flags)
    stats["batches"] += 1
    stats["wheel batches"] += wheel > 1
    stats["nonzero"] += bool(answer)
    for name, row in (("high", high_flags), ("half", half_flags), ("carry-free", carry_free)):
        stats[name+" wrong"] += word(row) != answer
    for row in omit:
        stats["omit words"] += 1
        stats["omit wrong"] += word(row) != answer
        if wheel > 1:
            assert word(row) == answer
            stats["protected words"] += 1


def miniature():
    stats = Counter()
    decoder = Decoder(32)
    for k in range(5, 10):
        width = 2*4**k
        signed = signed_table(width, stats)
        four = dyadic_high_words(k, stats)
        assert np.array_equal(signed[1::8], four[1::8])
        assert signed.sum() == signed[1::8].sum()
        stats["raw pairs"] += int(signed.sum())
        stats["odd addresses"] += int((signed % 2).sum())
        for r in range(1, k-1):
            n = 2**r
            base = width//(4*n*n)
            last = 2*n-1
            limit = isqrt(base+(2*base-1)//last)
            for p in range(1, limit+1, 2):
                if p*p <= base or p*p*last*last > width-2:
                    continue
                assert n <= len(decoder.tags)
                for wheel in (1, 7):
                    if p % wheel == 0:
                        mask_checks(signed, base, p*p, wheel, n, decoder, stats)
    for name in ("carry-free wrong", "high wrong", "half wrong", "omit wrong",
                 "protected words", "protected gaps"):
        assert stats[name]
    print("Coordinate and mask checks", dict(stats))


def carries():
    # Bound (2*delta+delta²)*C for the largest u, charging the two-unit rounding.
    lo, hi = (arb(2)**(arb(v)-H-arb("21.5")) for v in
              ("755449.61765832646", "755449.61765832648"))
    lo *= 1-arb(2)**-100
    spread = (Q("138.87648354"), Q("138.87648356"))
    assert lo*(2+lo)*C > arb(spread[0].numerator)/spread[0].denominator
    assert hi*(2+hi)*C < arb(spread[1].numerator)/spread[1].denominator
    assert INDEX > 120 and X_BITS-28 > 100
    assert 139*(C-1) < 2**36
    total = 0
    unique = [0]*16384
    highest = 0
    for t in range(1, 16384, 2):
        m = t*t
        lower, upper = (s*m//C for s in spread)
        assert lower == upper and isqrt(m+upper) == t
        total += upper
        highest = max(highest, upper)
        # Remove the thresholds already counted at proper divisors of t.
        unique[t] += upper
        assert unique[t] >= 0
        for multiple in range(3*t, 16384, 2*t):
            unique[multiple] -= unique[t]
    patterns = 1+sum(unique)
    assert patterns <= 1+total and highest < 139
    print("Slope carry increments, patterns, bits, maximum", total, patterns,
          (patterns-1).bit_length(), highest)
    # Compare the divisor recurrence to literal rational breakpoints.
    for limit in (8, 16, 32, 64):
        sep = set()
        weight = [0]*limit
        for t in range(1, limit, 2):
            count = 2*t*t//7
            weight[t] += count
            sep.update(Q(a, t*t) for a in range(1, count+1))
            for multiple in range(3*t, limit, 2*t):
                weight[multiple] -= weight[t]
        assert len(sep) == sum(weight)
    print("Distinct rational breakpoints at final toy width", len(sep))


def transcript(x, y):
    cut = x >= 31
    a = y % (6 if cut else 4)
    b = x % (9 if a % 2 else 6)
    c = y >= 10+3*b
    d = x % (12 if c else 10)
    if d % 3:
        return cut, a, b, c, d, -1
    return cut, a, b, c, d, int(x >= 17+a)


def trees():
    size = 96
    leaves = defaultdict(set)
    for x, y in product(range(size), repeat=2):
        leaves[transcript(x, y)].add((x, y))
    weights = [Q(0)]*size
    short = 0
    for key, pairs in leaves.items():
        cut, a, b, c, d, final = key
        mod_x = lcm(9 if a % 2 else 6, 12 if c else 10)
        mod_y = 6 if cut else 4
        x0, y0 = next(iter(pairs))
        xs = [v for v in range(x0 % mod_x, size, mod_x) if (v >= 31) == cut
              and (final == -1 or (v >= 17+a) == final)]
        ys = [v for v in range(y0 % mod_y, size, mod_y) if (v >= 10+3*b) == c]
        assert pairs == set(product(xs, ys))
        short += len(xs) == 1
        for y in ys:
            weights[y] += Q(1, mod_x*(2 if final == -1 else 4))
    assert short and max(weights) <= 1
    print("Transcript leaves, singleton x progressions, largest path mass",
          len(leaves), short, max(weights))
    # An interior interval can split a progression into more than one part.
    for components in range(1, 24):
        for left in range(1, components+1):
            for right in range(1, components+1):
                if left+right <= components+2:
                    assert 2**left+2**right <= 2*(2**components+1)
    assert INDEX+2 < 2**27


def short_level():
    prime_floor = 2**25
    removal = 2*arb(".00003714")+arb(2)*INDEX/(25*prime_floor)
    single, pair, triple = (split_mass(bits)[0]-removal for bits in (140, 70, 46))
    assert single > arb("1.524") and pair > arb(".831") and triple > arb(".411")
    largest = arb(2)/prime_floor
    denominator = 1+single+pair*(pair-largest)/2+triple**2*(triple-3*largest)/6
    endpoint = arb(2)**(10+2*140-320)*(1+140*arb(2).log())**2
    assert denominator > arb("2.88") and 1/denominator+27*endpoint < arb(".348")
    print("Small-level normalization, cap with interval components",
          denominator.str(12), (1/denominator+27*endpoint).str(12))


def selector():
    assert INDEX == 82_292_722
    # The removed-factor price holds even for the full seed bit budget.
    extra = (arb(2)*INDEX/(25*(2**25-1))).exp()
    loss = arb("9.636613")*extra
    assert loss < arb("11.726")
    assert ((1+arb(2).sqrt()).log()/arb(2).sqrt()-arb(2)**-19)/2 > arb(".3115")
    for gap, level, upper in ((320, 140, ".45257"), (1024, 490, ".11556"),
                              (16384, 8160, ".006672"), (2_000_000, 999_960, ".00005431"),
                              (INDEX-36, 41_146_290, ".000001086")):
        main = loss/(arb(".3115")*(level-20)*arb(2).log())
        if gap == INDEX-36:
            # A pure interval transcript has no extra progression divisors.
            main /= extra
        endpoint = arb(2)**(10+2*level-gap)*(1+level*arb(2).log())**2
        assert main+endpoint < arb(upper)
        print("Unspent bits, sieve level, endpoint, cap", gap, level, endpoint.str(8),
              (main+endpoint).str(12))


if __name__ == "__main__":
    ctx.threads = 1
    miniature()
    trees()
    with ctx.workprec(128):
        carries()
        selector()
        short_level()
