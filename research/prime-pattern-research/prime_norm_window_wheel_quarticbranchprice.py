"""Coverage-adjusted arc multipliers, with exact tree and stationary-point checks."""

from functools import cache
from itertools import product
from math import comb, exp, log, log2, prod
from time import process_time

from flint import arb, ctx, fmpz_mat

import prime_norm_window_wheel_quarticlocalarcs as arcs

from prime_norm_window_wheel_quarticlocalarcs import LOW, HIGH, collisions, primes


def phi(n, p, start):
    value = 0
    while start < n:
        value += collisions(n, start)
        start *= p
    return value


def first_level(p):
    return 2 if p == 2 else p-(1 if p % 4 == 1 else -1)


def critical():
    """An interior maximum must occur strictly inside a linear piece of Phi."""
    ctx.prec = 128
    circles = segments = inside = exceptions = 0
    worst = 0
    for n in range(3, 129, 2):
        pairs = comb(n, 2)
        for p in sorted(set(primes(n)) | {n}):
            circles += 1
            start = phi(n, p, 1)
            assert start == pairs+phi(n, p, p)
            ln = arb(p).log()
            ratio = pairs/ln
            for j in range(n//p, n):
                # j=floor(n/t) on n/(j+1)<t<n/j.
                segments += 1
                scale = 1
                constant = derivative = 0
                while scale <= j:
                    level = j//scale
                    constant += n*level
                    derivative += scale*comb(level+1, 2)
                    scale *= p
                critical_point = ratio/derivative
                if critical_point > p or critical_point*j > n or critical_point*(j+1) < n:
                    continue
                assert critical_point < p and critical_point*j < n
                assert critical_point*(j+1) > n
                inside += 1
                excess = constant-start + ratio*(critical_point.log()-1)
                if excess > 0:
                    assert n == p == 3 and j == 1 and critical_point > 2
                    exceptions += 1
                    continue
                assert excess < 0
                worst = max(worst, float(excess)) if worst else float(excess)
    assert exceptions == 1
    print("Comparisons, pieces, stationary, corrected, closest negative",
          circles, segments, inside, exceptions, worst)


@cache
def combine(costs, child, n):
    return tuple(min(costs[k-j]+child[j] for j in range(k+1)) for k in range(n+1))


def subsets(p, depth, n):
    """Minimum collision energy for each leaf support, including infinite continuations."""
    m = first_level(p)
    size = m*p**(depth-1)
    zero = (0,)+(10**6,)*n
    full = tuple(phi(k, p, p) for k in range(n+1))

    @cache
    def below(mask, height):
        if not mask:
            return zero
        if height == 0:
            return full
        width = p**(height-1)
        costs = zero
        for j in range(p):
            part = (mask >> (j*width)) & ((1 << width)-1)
            sub = below(part, height-1)
            costs = combine(costs, tuple(v+comb(k, 2) for k, v in enumerate(sub)), n)
        return costs

    width = size//m
    base = phi(n, p, m)
    pairs = comb(n, 2)
    best = max(m**pairs*p**base, p**(pairs+phi(n, p, p)))
    unpriced = ties = 0
    for mask in range(1, 1 << size):
        costs = zero
        for j in range(m):
            child = below((mask >> (width*j)) & ((1 << width)-1), depth-1)
            branch = tuple(v+comb(k, 2) for k, v in enumerate(child))
            costs = combine(costs, branch, n)
        lhs = mask.bit_count()**pairs*p**costs[n]
        rhs = (size//m)**pairs*best
        assert lhs <= rhs
        unpriced += int(size**pairs*p**costs[n] > rhs)
        ties += int(lhs == rhs)
        if mask == (1 << size)-1:
            assert costs[n] == base
        if mask == (1 << width)-1:
            assert costs[n] == pairs+phi(n, p, p)
    assert ties
    combine.cache_clear()
    return (1 << size)-1, unpriced, ties


def trees():
    counts = [0, 0, 0]
    for p, depth in ((2, 3), (3, 2), (5, 1), (7, 1), (13, 1)):
        for n in (3, 5, 7, 9):
            totals = subsets(p, depth, n)
            counts = [a+b for a, b in zip(counts, totals)]
    print("Supports, errors ignoring cost, ties", counts)


def branches(n, degree, selected, base):
    """Keep the old dual rows at the untouched primes, then impose each new cylinder."""
    if not selected:
        yield (), base
        return
    old, denominator, index = base
    dimension = 2*degree+1
    dual = (old.inv()*denominator).transpose().tolist()
    prior = {p: (e, v) for p, e, v in arcs.local_orders(degree)}
    moduli = []
    tables = []
    for p in selected:
        assert n % p
        roots = [(x, y) for x in range(p) for y in range(p) if (x*x+y*y-n) % p == 0]
        assert len(roots) == first_level(p)
        old_power, old_order = prior.get(p, (0, 0))
        # The control uses d=2 and each selected p exceeds 2d.
        assert p > 2*degree
        modulus = p**(2*degree)
        moduli.append(modulus)
        denominator = denominator//p**old_power*modulus
        index *= p**(comb(dimension, 2)-old_order)
        tables.append(roots)
    multiplier = prod(moduli)
    common = [[int(v)*multiplier for v in row] for row in dual]
    for residues in product(*tables):
        generators = common.copy()
        for p, m, root in zip(selected, moduli, residues):
            center = arcs.lift(n, p, m, *root)
            for k in range(dimension):
                t = p*k
                inv = pow(1+t*t, -1, m)
                point = arcs.mul(center, ((1-t*t)*inv, 2*t*inv), m)
                values = arcs.harmonic(*point, degree)
                generators.append([(v % m)*(denominator//m) for v in values])
        hnf = arcs.basis(generators, denominator)
        assert hnf.det() == index
        rational = (hnf.inv()*denominator).transpose().tolist()
        assert all(v.denominator == 1 for row in rational for v in row)
        scaled = arcs.basis([[int(v) for v in row] for row in rational], denominator)
        assert abs(scaled.det())*index == denominator**dimension
        yield residues, (scaled, denominator, index)


def matched():
    cases = [(n, expected) for a in (8, 9)
             for n, _, _, expected in arcs.fixtures(a).values()]
    options = [(), (5,), (13,), (5, 13)]
    for order in (options, options[::-1]):
        for selected in order:
            arcs.universal.cache_clear()
            start = process_time()
            panels = visited = extra = 0
            setup = 0
            for n, expected in cases:
                prep = process_time()
                base = arcs.transport(n, 2)
                found = set()
                for residues, data in branches(n, 2, selected, base):
                    setup += process_time()-prep
                    hits, report = arcs.sweep(n, 2, lambda: data, True)
                    setup += report[-2]
                    panels += 1
                    visited += report[1]
                    for point in hits:
                        x, y = point
                        if any((x % p, y % p) != root for p, root in zip(selected, residues)):
                            extra += 1
                            continue
                        assert point not in found
                        found.add(point)
                    prep = process_time()
                assert found == expected
            print("Split, branches, visits, discarded, setup, total", selected, panels,
                  visited, extra, round(setup, 6), round(process_time()-start, 6))


def prices():
    split = [p for p in primes(2**17) if p % 4 == 1]
    logbranches = sum(log2(p-1) for p in split)
    upper = sum(log(p/(p-1)) for p in split)
    print("Primes, log2 branches, common upper", len(split), logbranches, exp(upper))
    for d in (1, 2, 3, 8, 64, 1024, 65535):
        n = 2*d+1
        pairs = comb(n, 2)
        gain = upper
        for p in split:
            if p > n:
                break
            loss = (phi(n, p, p-1)-phi(n, p, p))*log(p)/pairs
            assert 0 <= loss < log(p/(p-1))
            gain -= loss
        print("Degree, multiplier, saved, bits", d, exp(gain),
              1-exp(-gain), gain/log(2))
    print("First and last exponents", LOW, HIGH)


if __name__ == "__main__":
    critical()
    trees()
    prices()
    matched()
