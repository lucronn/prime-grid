"""Guarded cosine products, logarithmic derivatives, and binary-square controls."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from random import Random

from flint import acb, arb, ctx

from prime_norm_window_binary import BinarySquare, upper_tail
from prime_norm_window_heat import Row, count_signed, select, word
from prime_norm_window_turns import WIDTHS, constant, positive, proof, trial


def cosine(z):
    return (acb(z).sqrt()/4).cos_pi()


def odd_factor(m, x, eps):
    """Return the normalized determinant and the Lorentzian sum on one fiber."""
    a = m-x*x
    root = acb(a, eps).sqrt()
    denominator = (root/4).cos_pi()
    determinant = cosine(a-eps).real*cosine(a+eps).real / abs(denominator)**2
    logarithm = arb.pi()*(root/4).tan_pi()/(8*root)
    return determinant, eps*logarithm.imag


def compressed(m, eps):
    weight = arb(1)
    resolvent = arb(0)
    for x in range(1, isqrt(m)+1, 2):
        factor, term = odd_factor(m, x, eps)
        weight *= factor
        resolvent += term
    return weight, resolvent


def fiber_test():
    stats = Counter()
    for m, eps in product((5, 13, 21, 37, 61, 85, 125, 221, 325, 845), (Fraction(1, 2), Fraction(1, 128))):
        for x in range(1, isqrt(m)+6, 2):
            size = 2*isqrt(m)+4
            determinant, resolvent = odd_factor(m, x, arb(eps.numerator)/eps.denominator)
            rational = Fraction(1)
            total = Fraction(0)
            for y in range(1, size+1, 2):
                d = x*x+4*y*y-m
                summand = eps**2/(d*d+eps**2)
                rational *= 1-2*summand
                total += summand
                stats["central"] += not d
            # For y>size, d>3y². Include even y in the tail majorant.
            error = eps**2/(27*size**3)
            direct = arb(rational.numerator)/rational.denominator
            trace = arb(total.numerator)/total.denominator
            bound = arb(error.numerator)/error.denominator
            assert abs(resolvent-trace) < bound
            assert abs(determinant-direct) < 2*bound
            assert determinant*rational.numerator > 0
            stats["fibers"] += 1
            stats["negative radicand"] += x*x > m
            stats["wrong normalization"] += abs(resolvent*2-trace) > bound
    assert stats["central"] and stats["wrong normalization"]
    print("Euler", dict(stats))


def endpoint_counts(m, g):
    all_above = all_below = 0
    boundary = False
    for x in range(1, isqrt(m+g)+1, 2):
        for offset in (-g, g):
            a = m+offset-x*x
            if a < 0:
                continue
            y = isqrt(a)//2
            if y % 2 and 4*y*y == a:
                boundary = True
            if offset > 0:
                all_above += (y+1)//2
            else:
                all_below += (y+1)//2
    return boundary, all_above-all_below


def endpoints():
    stats = Counter()
    for m in range(5, 301, 8):
        for g in (1, 3, 7, 8, 9, 16, 17):
            if g >= m:
                continue
            boundary, count = endpoint_counts(m, g)
            value = arb(1)
            for x in range(1, isqrt(m+g)+1, 2):
                value *= cosine(m-g-x*x).real*cosine(m+g-x*x).real
            if boundary:
                assert value.contains(0)
                stats["endpoint zero"] += 1
                continue
            assert (-1)**count*value > 0
            exact = positive(m, 4)
            stats["signs"] += 1
            if g < 8:
                assert count == exact
                stats["guarded"] += 1
            stats["wrong wide"] += (count-exact) % 2
    assert stats["endpoint zero"] and stats["wrong wide"]
    print("endpoint signs", dict(stats))


def packets(hist, square):
    """Select toy panels by gap and carry constraints only."""
    clean = []
    stats = Counter()
    for n in range(13, square.limit-48, 8):
        if hist[n] > 8 or any(hist[n+1:n+10]):
            continue
        left = sum(hist[n-j] << j for j in range(1, 10))
        if left % 1024 == 0 and upper_tail(hist, n) < Fraction(1, 1024):
            clean.append(n)
    allowed = set(clean)
    runs = [Row(n, (last-n)//2, 2) for n in clean for last in clean
            if last > n and (n+last)//2 in allowed
            and hist[n]+hist[last]+hist[(n+last)//2] <= 8]
    assert runs
    random = Random(5129)

    @lru_cache(None)
    def read(n):
        d, t = compressed(n, arb(2)**-128)
        exact = hist[n]//8
        assert abs(d-(-1)**exact) < arb(2)**-90
        assert abs(t-exact) < arb(2)**-90
        assert int(square.floor_at(n-3) % 2) == exact % 2
        stats["sites"] += 1
        stats["x visits"] += (isqrt(n)+1)//2
        return d, t

    for _ in range(48):
        rows = [random.choice(runs)]+[Row(random.choice(clean), 8, 1) for _ in range(2)]
        labels = word(rows, 1)
        whole = square.integer_part(labels)
        expected = int(whole % 1024)//8
        packed = sum(w*read(n)[1] for n, w in labels)
        assert abs(packed-expected) < arb(1)/4
        mask = 0
        for bit in range(7):
            factors = [read(n)[0] for n, w in labels if w >> bit & 1]
            value = prod(factors, start=arb(1))
            assert abs(abs(value)-1) < arb(1)/8
            mask |= int(value < 0) << bit
            stats["combined products"] += 1
        assert mask == expected
        assert select(rows, mask, 1) == select(rows, expected, 1)
        stats["packets"] += 1
        stats["overlap"] += len(set(n for n, w in labels)) < len(labels)
        stats["lost carries"] += int(whole % 128)//8 != expected
    print("joint square", dict(stats))


def selector_test():
    random = Random(2845)
    depth = 4
    step = 56*3**depth
    origin = constant(3**depth, 7)
    stats = Counter()

    @lru_cache(None)
    def read(n):
        count = positive(n, 4)
        value, trace = compressed(n, arb(2)**-128)
        assert abs(trace-count) < arb(1)/8 and abs(value-(-1)**count) < arb(1)/8
        stats["evaluations"] += 1
        stats["multiplicities"] += count > 1
        return count, value

    for _ in range(96):
        rows = [Row(origin+step*random.randrange(85), step*random.randrange(1, 5), d)
                for d in (3, 2, 1)]
        labels = word(rows, 5)
        packed = sum(w*read(n)[0] for n, w in labels)
        assert all(sum(read(row.start+j*row.step)[0] for j in range(row.width)) < 32 for row in rows)
        recovered = 0
        for k in range(9):
            value = prod((read(n)[1] for n, w in labels if w >> (5*k) & 1), start=arb(1))
            assert abs(abs(value)-1) < arb(1)/8
            recovered |= int(value < 0) << (5*k)
        chosen, n = select(rows, recovered, 5)
        assert (chosen, n) == select(rows, packed, 5)
        stats["row "+str(chosen+1)] += 1
        stats["repetitions"] += len({n for n, w in labels}) < len(labels)
        if n:
            answer = proof(n, depth)
            assert answer == trial(n)
            stats["proof" if answer else "rejected"] += 1
        else:
            stats["empty"] += 1
    assert all(stats[key] for key in ("proof", "rejected", "empty", "repetitions"))
    print("selections", dict(stats))


def physical():
    assert sum(WIDTHS) < 2**23
    with ctx.workprec(192):
        loss = arb(2)**(59-256)/arb(6032).sqrt()
        assert 8*loss < arb(2)**-200
        assert 8*loss*arb(2)**192 < arb(2)**-8
        print("sign loss upper log2", float(loss.log()/arb(2).log()))


if __name__ == "__main__":
    with ctx.workprec(352):
        physical()
        endpoints()
        fiber_test()
        limit = 600000
        packets(count_signed(limit+48), BinarySquare(limit))
        selector_test()
