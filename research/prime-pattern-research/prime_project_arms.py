"""Adaptive parity on actual dyadic subcubes, with exact sign bounds."""

from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from math import comb, factorial, lcm
from operator import xor

from prime_cube_compact import (
    CAPS, EPS, H, SLOTS, density, exceptions, marker_losses, pairs,
    prefix_data, primes_through, triangular,
)
from prime_project_sieve import timing
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube import rank


Q = SLOTS
HALF = F(1, 2)


def polynomial(row, degree):
    low, high = density(row)
    coeffs = [F(1)]
    for r in range(1, degree+1):
        term = (-2)**r
        if r % 2:
            weight = term*(1-EPS)*low**r
            coeffs[0] -= weight*exceptions(Q, r, CAPS)
        else:
            weight = term*(1+EPS)*high**r
            if r >= 4:
                factor = {4: 1100, 6: 200_000}[r]
                split = 2*factorial(r-2)
                assert F("1.012")*split*F(H, 83_047_000)**r+1 < factor
                assert r*(F(H, 83_047_000)+F(1, 2**100))**r < factor
                coeffs[0] += term*factor*exceptions(Q, r, CAPS)*high**r
        coeffs.append(weight)
    # Scale once. The same coefficients serve exact integer and interval sums.
    scale = lcm(*(v.denominator for v in coeffs))
    return [int(v*scale) for v in coeffs], scale


def sign(poly, n):
    return sum(c*comb(n, j) for j, c in enumerate(poly))


def interval_sum(poly, start, count):
    return sum(c*(comb(start+count, j+1)-comb(start, j+1)) for j, c in enumerate(poly))


def shape(poly, scale):
    first = []
    second = []
    for i in range(256):
        a, b = i*Q//256, (i+1)*Q//256
        first.append(sum(c*comb(b if c > 0 else a, j) for j, c in enumerate(poly[1:])))
        second.append(sum(c*comb(a if c > 0 else b, j) for j, c in enumerate(poly[2:])))
    assert max(first) < 0 < min(second)
    print("scaled first difference upper, second lower",
          float(F(Q*max(first), scale)), float(F(Q**2*min(second), scale)))


def progression(poly, step, count):
    # Newton expansion of the polynomial on a rescaled grid.
    values = [sign(poly, k*step) for k in range(len(poly))]
    total = 0
    for j in range(len(poly)):
        total += values[0]*comb(count, j+1)
        values = [b-a for a, b in zip(values, values[1:])]
    return total


def compare():
    for row in prefix_data(primes_through(2**20)):
        pass
    ordinary, _ = marker_losses(Q, row[0], density(row)[1])
    debit = F(".002002")+F(1, 2**35)+ordinary
    print("marginal 22-reply upper", float((1+EPS)*Q*density(row)[1]/2))
    anchor_cells(row)
    budgets = timing(0, 1, 0, labels=1)
    print("one proof and replay, acquisition seconds, stress and fast", *budgets)
    for degree in (4, 6):
        poly, scale = polynomial(row, degree)
        print("degree, constant penalty", degree, float(F(poly[0], scale)-1))
        if degree == 6:
            shape(poly, scale)
        for h in (*range(1, 9), 23):
            step = Q >> h
            total = progression(poly, step, 1 << h)
            if h <= 8:
                assert total == sum(sign(poly, k*step) for k in range(1 << h))
            else:
                assert total == interval_sum(poly, 0, Q)
            prob = 1-debit-F(total, scale*(1 << h))
            print("arms, slots, bound", h, Q-step, f"{float(prob):.12f}")
        if degree == 4:
            continue
        # Saturate arms 2..23. The first arm is shortened at its upper end.
        span = Q//2
        base = interval_sum(poly, 0, span)

        def floor_at(first):
            return 1-debit-F(base+interval_sum(poly, first, span), scale*Q)

        lo, hi = span//2, span
        assert floor_at(lo) < HALF < floor_at(hi)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if floor_at(mid) > HALF:
                hi = mid
            else:
                lo = mid
        for step in (1, 2**15):
            arm = (hi+step-1)//step*step
            n = span-1+arm
            assert floor_at(arm-step) <= HALF < floor_at(arm)
            print("step, first size, total, suffix reads, lower neighbor, floor", step,
                  arm, n, arm.bit_count()+22, float(floor_at(arm-step)), float(floor_at(arm)))
            print("per visit stress/fast seconds", *(t/n for t in budgets))
        for h in (4, 5, 6, 7, 8):
            step = Q >> h
            count = 1 << (h-1)
            fixed = progression(poly, step, count)
            for blocks in range(64, 129):
                arm = blocks*2**15
                total = fixed+sum(sign(poly, arm+i*step) for i in range(count))
                prob = 1-debit-F(total, 2*count*scale)
                if prob > HALF:
                    print("depth, first passing blocks, slots, floor", h, blocks,
                          arm+span-step, float(prob))
                    break


def arm_tree(size, arms, first, parity, wrong=False):
    """Disjoint leading arms and a descent using dyadic prefix questions."""
    base = size//2
    for j in range(1, arms+1):
        width = first if j == 1 else base
        if parity(base, width):
            while width > 1:
                half = 1 << ((width-1).bit_length()-1)
                if parity(base, half) != wrong:
                    width = half
                else:
                    base += half
                    width -= half
            return base
        base //= 2
    return None


def checks():
    for z in range(129):
        for degree in range(7):
            value = sum((-2)**r*comb(z, r) for r in range(degree+1))
            assert (value-(-1)**z)*(-1)**degree >= 0
    cases = signs = wrong = 0
    for size in (4, 8):
        depth = size.bit_length()-1
        for h in range(1, depth+1):
            for first in range(1, size//2+1):
                spans = [(size >> j, first if j == 1 else size >> j)
                         for j in range(1, h+1)]
                for pattern in range(1 << size):
                    visits = []
                    def parity(i, w):
                        visits.append(w)
                        return (pattern >> i & ((1 << w)-1)).bit_count() % 2
                    bits = [parity(*s) for s in spans]
                    walsh = sum((-1)**sum(v for j, v in enumerate(bits) if mask >> j & 1)
                                for mask in range(1 << h))
                    assert walsh == (1 << h)*(not any(bits))
                    signs += 1 << h
                    visits.clear()
                    hit = arm_tree(size, h, first, parity)
                    assert len(visits) <= depth and sum(visits) <= first+size//2-1
                    assert (hit is None) == (not any(bits))
                    assert hit is None or pattern >> hit & 1
                    bad = arm_tree(size, h, first, parity, wrong=True)
                    wrong += bad is not None and not pattern >> bad & 1
                    cases += 1
    assert wrong
    print("small schedules, Walsh signs, wrong child", cases, signs, wrong)


def norm_controls():
    from prime_cube_compact import addresses
    visits = words = opposite = missed = total = 0
    denoms = (137, 167, 263)
    p = 137*167*263
    for k in (8, 9, 10):
        x = 1 << (2*k)
        _, _, ordinary, _ = triangular(k, p)
        for mult in (48, 240):
            for b in (1, 2):
                _, lows, shifts = addresses(mult, 8*x, 128, denoms, (1, 1, b))
                for a in range(4):
                    base = 3*x//4+7+mult*a
                    assert base+mult*shifts[-1] < x
                    target = p*((base-7)//8) % x
                    raw = [pairs(base+mult*step) % 2 for step in shifts]
                    def parity(i, w):
                        nonlocal visits, opposite
                        actual = reduce(xor, (ordinary[(target-u//8) % x] for u in lows[i:i+w]), 0)
                        backward = reduce(xor, (ordinary[(target+u//8) % x] for u in lows[i:i+w]), 0)
                        assert actual == sum(raw[i:i+w]) % 2
                        opposite += actual != backward
                        visits += w
                        return actual
                    for width in (3, 4):
                        hit = arm_tree(8, 3, width, parity)
                        if hit is not None:
                            assert raw[hit]
                            total += 1
                        missed += any(raw) and hit is None
                        words += 1
    assert opposite and total and missed
    print("norm paths, visits, opposite sign, found, missed", words, visits, opposite, total, missed)


def anchor_cells(row):
    pi_lo = F("3.14")
    log_hi = H*F(".69315")
    log_lo = (H-1)*F(".69314")
    endpoint = (log_hi/(8*pi_lo)+1/(4*pi_lo)+6/log_lo+
                log_hi/2*(1/(2*pi_lo)+3/log_lo))
    assert 2*endpoint < 2**26
    high = density(row)[1]
    for bits in (74, 395, 396, 397):
        growth = F(2**20, 2**20-1)**(bits//20)
        cap = high*F(H, H-1)*growth+F(1, 2**(449-bits-26))*(1+F(1, 2**100))
        bound = Q*cap/2
        assert (bound < HALF) == (bits <= 396)
        print("view bits, output ceiling, penalty per predicted one",
              bits, float(bound), float(1-2*bound))


def independent_sets():
    points = range(8)
    independent, clean = {}, {}
    for size in range(3, 7):
        independent[size] = {s for s in combinations(points, size) if rank(s) == size}
    for size in range(3, 6):
        clean[size] = {s for s in independent[size]
                       if all(rank(s+(v,)) == size+1 for v in points if v not in s)}
    for mask in range(256):
        n = mask.bit_count()
        def active(sets):
            return sum(all(mask >> x & 1 for x in s) for s in sets)
        upper = 1-2*n+4*comb(n, 2)
        for r in (3, 5):
            upper += 2**r*(2*active(independent[r+1])-active(clean[r]))
        lower = 1-2*n+4*comb(n, 2)-8*comb(n, 3)
        lower += 16*active(clean[4])-32*active(independent[5])
        assert lower <= (-1)**n <= upper
    print("independent subset controls", 256)


def scan(pattern, length, sparse):
    winner, parity = None, 0
    processed = 0
    for i in range(length+1):
        if sparse and i < length and not pattern >> i & 1:
            continue
        if i > processed and not parity and winner is not None:
            block = 1 << (winner ^ processed).bit_length()
            if i >= (processed//block+1)*block:
                winner = None
        if i == length:
            return winner
        parity ^= pattern >> i & 1
        processed = i+1
        start = processed & (processed-1)
        if winner is None or winner >= start:
            if not parity:
                winner = None
            elif winner is None:
                winner = i


def ordered_scans():
    checked = 0
    for length in (2, 4, 8, 16):
        for pattern in range(1 << length):
            if length == 16 and 4 < pattern.bit_count() < 12:
                continue
            expected = None
            if pattern.bit_count() % 2:
                pos, width = 0, length
                while width > 1:
                    width //= 2
                    if (pattern >> pos & ((1 << width)-1)).bit_count() % 2 == 0:
                        pos += width
                expected = pos
            assert scan(pattern, length, False) == scan(pattern, length, True) == expected
            checked += 1
    print("ordered and sparse presentations", checked)


def valuation(word, length):
    value = 0
    while length > 1:
        length //= 2
        low = word & ((1 << length)-1)
        high = word >> length
        if low == high:
            value += length
            word = low
        else:
            word = low ^ high
    return value+(not word)


def orbit_checks():
    controls = mismatches = states = 0
    for k in (6, 7, 8, 9):
        _, _, raw, _ = triangular(k, 1)
        q = 1 << (k-1)
        for cut in (8, 16, 32):
            length = len(raw)//cut
            start = cut//2-1
            word = sum(1 << i for i, b in enumerate(raw[start::cut]) if b)
            expect = 5*q//cut-1
            if cut == 8:
                mismatches += valuation(word, length) != expect
                continue
            for delta in (1, 6, 12):
                assert valuation(word, length) == expect
                word ^= ((word << delta) & ((1 << length)-1)) ^ (word >> (length-delta))
                expect += delta & -delta
                assert valuation(word, length) == expect
                controls += 1
    assert mismatches == 4
    for length in (2, 4, 8, 16):
        for word in range(1 << length):
            order = length-valuation(word, length)
            period = 1 << (max(0, order-1)).bit_length()
            assert word == (((word << period) & ((1 << length)-1)) ^ (word >> (length-period)))
            states += 1
    print("orbit checks, cut-eight counterexamples, small cyclic states", controls, mismatches, states)


if __name__ == "__main__":
    checks()
    norm_controls()
    independent_sets()
    ordered_scans()
    orbit_checks()
    compare()
