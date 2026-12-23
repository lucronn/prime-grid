"""Phase cutoffs and ordered or maximum selection with general additive scores."""

from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import asin, comb, lcm, pi, prod, sin, sqrt

import numpy as np
from flint import arb, ctx, fmpz_mat

from prime_norm_half_lottery_anchors import unary
from prime_norm_half_lottery_tails import folded_product
from prime_norm_half_lottery_votes import sign_approx, unit_ratio


def harmonic_panels():
    # Numerical controls only. The estimates at the physical scale use inequalities.
    grid = np.linspace(0, 1, 8193)
    ratios = []
    for budget in (25, 27, 35):
        for j in range(1, 257):
            angle = j*pi/8
            if j % 8 == 0:
                # A term with zero endpoint mass contributes no Jensen weight.
                assert abs(sin(angle)) < 2e-14
                continue
            kernel = np.exp(-.5*(budget*np.sin(angle*grid)/sin(angle))**2)
            scaled = 2*np.trapezoid(kernel, grid)*budget/sqrt(2*pi)
            assert scaled < 1.000001
            ratios.append(scaled)
    print("single-jump integrals", len(ratios), "largest ratio", max(ratios))


def phase_tables():
    panels = [
        ((0, 1), (0, 3, 3), (-5, 0, 2, 4)),
        ((-7, 0, 7), (17, 17, 17), (-1, 9)),
        tuple((0, 3**j) for j in range(7)),
        ((0,)*63+(10000,), (0, 1), (2, 3, 5)),
    ]
    stats = Counter()
    for panel in panels:
        for t in (0, .015, .091, .37, .93, pi):
            values = [np.array(row, dtype=float) for row in panel]
            phases = [np.mean(np.exp(1j*t*v)) for v in values]
            variance = sum(1-abs(m)**2 for m in phases)
            jumps = [np.subtract.outer(v, v) for v in values]
            weights = [2*np.sin(t*d/2)**2/d.size for d in jumps]
            assert abs(variance-sum(w.sum() for w in weights)) < 1e-11
            stats["variance checks"] += 1
            if variance < 1e-9:
                continue
            for u in (.02, .125, .55, .91, 1):
                approx = 0
                for d, weight in zip(jumps, weights):
                    keep = weight > 1e-24
                    quotient = np.sin(t*d[keep]*u/2)**2/np.sin(t*d[keep]/2)**2
                    approx += sum(weight[keep]*np.exp(-variance*quotient/2))/variance
                actual = abs(prod(np.mean(np.exp(1j*t*u*v)) for v in values))
                assert actual <= approx+1e-10
                stats["Jensen"] += 1
        # The characteristic function over a block is computed under one common input.
        for scale in (-.5, 1., 1.5):
            a = b = joint = 0.
            for table in panel:
                first = np.array(table)*.13
                second = np.roll(first[::-1], 1)*scale
                a += np.var(np.exp(1j*first))
                b += np.var(np.exp(1j*second))
                joint += np.var(np.exp(1j*(first+second)))
            assert sqrt(joint) <= sqrt(a)+sqrt(b)+1e-12
            stats["joint phases"] += 1
    for gap in (1, 13, 2**20, 2**60):
        for n, p in ((4, .5), (1024, .5), (100000, .0001), (200000, .01)):
            sigma = gap*sqrt(n*p*(1-p))
            peak = 4*n*p*(1-p)
            if peak < 25**2:
                stats["exact inversions"] += 1
                if n == 4 and comb(n, 2)/2**n > .42/sigma:
                    stats["false atom estimates"] += 1
                continue
            cutoff = 2*asin(25/sqrt(peak))/gap
            assert abs(peak*sin(cutoff*gap/2)**2-625) < 1e-9
            assert peak*sin(cutoff*gap/4)**2 < 625
            stats["first crossings"] += 1
    print("phase panels", dict(stats))


@lru_cache(maxsize=None)
def gates(x):
    value = float(sign_approx(x))
    kernel = (1. if x == 0 else sin(pi*float(x))/(pi*float(x)))**2
    return (1+value)/2, (1+value+kernel)/2, (1+float(sign_approx(x-1)))/2


def gate_integrals():
    stats = Counter()
    nodes, weights = np.polynomial.legendre.leggauss(96)
    u = (nodes+1)/2
    shifted = (1-u)*np.cos(pi*u)+np.sin(pi*u)/pi
    for gap in (1, 4, 11):
        for n in (4, 8, 12):
            probs = np.array([comb(n, j) for j in range(n+1)])/2**n
            for width in (2, 5, 12):
                for offset in (-2, 0, 1):
                    threshold = gap*(n//2)+offset
                    support = [Fr(2*(gap*j-threshold)+1, 2*width) for j in range(n+1)]
                    direct = 0.
                    for x, probability in zip(support, probs):
                        _, plus, earlier = gates(x)
                        assert plus+1e-11 >= int(x > 0)
                        assert x > 0 or earlier < .006
                        assert plus+1e-11 >= earlier
                        direct += probability*(plus-earlier)
                    mean = float(support[n//2])
                    phase = (1-u)*np.cos(2*pi*u*mean)/2+shifted*np.cos(2*pi*u*(mean-.5))
                    integral = float(weights @ (phase*np.cos(pi*gap*u/width)**n))
                    assert abs(direct-integral) < 2e-10
                    stats["gate expectations"] += 1
    print("Fourier checks", dict(stats))


def root_sign(a, b):
    """Exact sign of a+b sqrt(2), including zero."""
    if not b or a*b >= 0:
        return int(a+b > 0)-int(a+b < 0)
    value = a if a*a > 2*b*b else b
    return 1 if value > 0 else -1


def integerize(rows, signs):
    # The intercept and three binary coordinates have independent columns.
    constraints = [[s*x for x in row] for row, s in zip(rows, signs)]
    for active in combinations(constraints, 4):
        matrix = fmpz_mat(active)
        det = int(matrix.det())
        if det == 0:
            continue
        values = []
        for j in range(4):
            replaced = [row[:j]+[1]+row[j+1:] for row in active]
            values.append(int(fmpz_mat(replaced).det())*(1 if det > 0 else -1))
        if all(sum(x*v for x, v in zip(row, values)) >= abs(det) for row in constraints):
            assert max(map(abs, values)) <= 16
            return values
    raise AssertionError("no feasible vertex")


def real_comparisons():
    rows = [(1, *bits) for bits in product((0, 1), repeat=3)]
    stats = Counter()
    panels = [
        ((0, 1, -1, 0), (0, 0, 0, 0)),
        ((-1, 1, 0, 0), (0, 0, -1, 1)),
        ((-1, 1, 2, 4), (1, -2, 3, -4)),
        ((-10**30, 1, 10**30, 2), (0, 0, 0, 0)),
        ((1, 0, 0, 0), (0, 0, 0, 0)),
        ((0, 0, 0, 0), (0, 0, 0, 0)),
    ]
    for left, right in panels:
        signs = [root_sign(sum(x*y for x, y in zip(row, left)),
                           sum(x*y for x, y in zip(row, right))) for row in rows]
        stats["ties"] += signs.count(0)
        for tie in (-1, 1):
            desired = [s or tie for s in signs]
            values = integerize(rows, desired)
            for row, target in zip(rows, desired):
                assert sum(a*b for a, b in zip(row, values))*target > 0
                stats["directions"] += 1
    print("integer comparisons", dict(stats))


def source_panel():
    stats = Counter()
    for r in range(2, 6):
        pairs = list(combinations(range(r), 2))
        for choices in product((0, 1), repeat=len(pairs)):
            losses = [0]*r
            for pair, choice in zip(pairs, choices):
                losses[pair[choice]] += 1
            assert losses.count(0) <= 1
            stats["orientations"] += 1
            stats["no source"] += 0 not in losses
    for values in product(range(3), repeat=4):
        h = [1.]*4
        g = [1.]*4
        gaps = 0.
        for i, j in combinations(range(4), 2):
            x = Fr(2*(values[i]-values[j])+1, 6)
            for a, z in ((i, x), (j, -x)):
                middle, plus, _ = gates(z)
                h[a] *= middle
                g[a] *= plus
                gaps += plus-middle
            if values[i] == values[j]:
                stats["same-sign conflicts"] += 1
                assert gates(x)[0]+gates(x)[0] > 1
        winner = values.index(max(values))
        assert g[winner] >= 1-1e-12 and sum(h) <= 1+1e-12
        c = 1/(1+pi)
        assert sum(g) <= 1+gaps*((1+c)**3-1)/(3*c)+1e-12
        stats["weighted groups"] += 1
    print("pair winners", dict(stats))


def cyclic_control():
    xs, ys = unary(600)
    periods = (7, 11, 13, 14, 21, 7)
    words = [folded_product(xs, ys, q) for q in periods]
    wheel = 6
    blocks = {7: (0, 3, 4, 5), 11: (1,), 13: (2,)}
    stats = Counter()
    for a in range(lcm(*periods)):
        totals, changed = [], []
        for s in (0, 1, 4, 7):
            def score(k, x):
                return (words[k] >> ((x+s) % periods[k])) & 1

            direct = sum(score(k, a) for k in range(len(periods)))
            reduced = 0
            for p, indices in blocks.items():
                x = a % wheel+wheel*((a//wheel) % p)
                local = sum(score(k, x) for k in indices)
                stats["multivalued"] += local > 1
                reduced += local
            assert reduced == direct
            totals.append(direct)
            changed.append(direct-score(3, a)+score(3, a+wheel))
            stats["scores"] += 1
        stats["inconsistent shift"] += totals.index(max(totals)) != changed.index(max(changed))
    assert stats["inconsistent shift"]
    print("overlapping periods", dict(stats))


def polygon_enumeration(size, denominator, forward):
    """Maximize the row products less total edge excess, scaled to integers."""
    d = denominator
    vertices = [(d, 0), (d+1, 1), (d+1, d-1)]
    if not forward:
        vertices += [(y, x) for x, y in vertices]
    edges = list(combinations(range(size), 2))
    cases = len(vertices)**len(edges)
    x, y = np.array(vertices, dtype=np.int64).T
    indices = np.arange(cases)
    rows = np.ones((size, cases), dtype=np.int64)
    excess = np.zeros(cases, dtype=np.int64)
    for i, j in edges:
        indices, option = np.divmod(indices, len(vertices))
        rows[i] *= x[option]
        rows[j] *= y[option]
        excess += x[option]+y[option]-d
    return int(max(rows.sum(axis=0)-excess*d**(size-2))), cases


def separated_bound(r, d):
    best = 0
    for live in range(1, r+1):
        total = 0
        for j in range(live):
            # j incoming special edges. Remaining active rows lose to this row.
            # b outgoing edges to inactive rows have been made special.
            candidates = []
            for a, b in product((0, j), (0, r-live)):
                score = (d-1)**a*(d+1)**(live-1-j+b)*d**(r-live-b)
                cost = (2*j+(d-2)*a+2*b)*d**(r-2)
                candidates.append(score-cost)
            total += max(candidates)
        best = max(best, total)
    return best


def tournament_controls():
    for d in (4, 5):
        tested = 0
        valid = []
        for r in range(2, 13):
            price = separated_bound(r, d)
            baseline = d**(r-1)
            if r <= 5:
                value, cases = polygon_enumeration(r, d, r == 5)
                assert value == price
                tested += cases
            star = (d+1)**(r-1)+(1-2*(r-1))*d**(r-2)
            assert (price <= baseline) == (star <= baseline)
            if price <= baseline:
                valid.append(r)
            elif r == max(valid)+1:
                print("failed star", d, r, Fr(star, baseline))
        print("polygon", d, "tested", tested, "valid", valid)
    tested = 0
    for margins in product((-3, -1, 0, 2, 7), repeat=5):
        first = next((i for i, x in enumerate(margins) if x >= 0), len(margins))
        transformed = [(2*x+1)*16**(4-i) for i, x in enumerate(margins)]+[0]
        assert first == transformed.index(max(transformed))
        tested += 1
    print("priority reductions", tested)


def general_unit_ratio():
    high, low = arb(2)**47, arb(2)**42
    supply = (high-low)/high.log()-high.sqrt()*high.log()-low.sqrt()*low.log()
    unmatched = low+arb(33000000)/42-supply
    assert 0 < unmatched < low
    ratio = arb(".110454")/3*arb("1.782")*high.log()*(1+1/(2*high.log()**2))
    return ratio*(unmatched/(high-1)).exp()


def group_bounds(budget, inflation):
    best_ordered, best_maximum = None, None
    root = (2*arb.pi()).sqrt()
    prime = arb("1.30289e-8")
    for r in range(2, 13):
        expected = 2*1024*32767*prime*(1+arb(2)**-100)+2*(r-1)*prime/arb(".11")
        factor = expected*inflation
        if budget >= 25*r:
            weights = [arb(".994")**(-i) for i in range(r)]
            excess = arb("1.5")*root*r/budget
            ordered = factor*(weights[-1]+sum(weights)*excess)/r+arb(2)**-70
            if best_ordered is None or ordered < best_ordered[0]:
                best_ordered = (ordered, r)
        if budget >= 25*(r-1):
            multiplier = arb(1)
            if r > 8:
                c = arb(1)/5
                multiplier = ((1+c)**(r-1)-1)/(c*(r-1))
            maximum = factor*(arb(1)/r+multiplier*root*(r-1)**2/(2*budget))+arb(2)**-70
            if best_maximum is None or maximum < best_maximum[0]:
                best_maximum = (maximum, r)
            if r == 5:
                print("five-row check", budget, maximum)
    print("unconditional", budget, "D", inflation, "ordered", best_ordered,
          "maximum", best_maximum)
    assert best_ordered[0] < arb(".5") and best_maximum[0] < arb(".5")


def prices():
    log2 = arb(2).log()
    pi0 = arb.pi()
    root = (2*pi0).sqrt()
    for j in range(50):
        leak = (arb(j+1)/100).sin_pi()**2/(6*pi0**2*(1+arb(j)/100)**3)
        assert leak < arb(".006")
    assert 1/(6*pi0**2*arb("1.5")**3) < arb(".006")
    fold = (3/pi0)*(24/arb(23)+(pi0-1)*25*(-arb(25)**2*(arb(23)/48)**2/2).exp()/root)
    assert fold < 1
    print("single jump fold factor", fold)
    x = arb(2)**36
    ratio = arb(".110454")/3*arb("1.782")*36*log2
    ratio *= (1+1/(2*(36*log2)**2))*(arb(2)**66/(x*(x-1))).exp()
    print("dense unit inflation", ratio)
    order = 320000
    degree = order//2
    assert 2**66 <= order*2**48
    assert 2*3*2**34 < degree*2**20
    slack = 221461780-32160360-166096420-29-27-2-68*order
    assert slack > 1000000
    assert Fr(360**2, 1-2*Fr(1, 2**22)) < 129601
    bits = (degree-129601)**2/(4*degree*log2)
    assert bits > 2000
    print("expanded slack and phase norm bits", slack, bits)
    assert 42+64 < 107 and 22*2**107 < 2**112
    assert 4*(1+log2*arb(2)**113)+4 < arb(2)**116
    critical = (arb(5).sqrt()-1)/3
    assert 1-4*critical+3*critical**2+3*critical**3 > 0
    assert 6*2**42 <= 120000*2**28
    general_slack = 221461780-33000000-166096420-29-27-2-92*240000
    assert general_slack > 280000
    assert Fr(312**2, 1-2*Fr(1, 2**22)) < 97345
    general_bits = (120000-97345)**2/(480000*log2)
    assert general_bits > 1540 and 12*116+100 < 1540-45
    print("general slack and phase norm bits", general_slack, general_bits)
    group_bounds(312, general_unit_ratio())
    group_bounds(360, ratio)
    group_bounds(420, unit_ratio(46))
    marginal = arb("1.30289e-8")/arb(".11")
    for budget, inflation in ((270, unit_ratio(49)), (270, ratio), (360, ratio), (420, unit_ratio(46))):
        best_ordered, best_maximum = None, None
        for r in range(2, 13):
            count = 2*((3800000+r-1)//r)*r
            factor = count*marginal*inflation
            if budget >= 25*r:
                per = arb(1)/r+arb("1.5")*root*r/budget
                ordered = factor*per/arb(".994")**(r-1)
                if best_ordered is None or ordered < best_ordered[0]:
                    best_ordered = (ordered, r)
            if budget >= 25*(r-1):
                c = 1/(1+pi0)
                derivative = ((1+c)**(r-1)-1)/(c*(r-1))
                maximum = factor*(arb(1)/r+derivative*root*(r-1)**2/(2*budget))
                if best_maximum is None or maximum < best_maximum[0]:
                    best_maximum = (maximum, r)
        print("budget", budget, "D", inflation, "ordered", best_ordered, "maximum", best_maximum)
    for budget, initial, inflation, deep_level in (
        (420, 8388634, unit_ratio(46), 52000000),
        (360, 32160360, ratio, 50000000),
    ):
        overhead = 105*440000 if budget == 420 else 68*order
        assert 166096762-initial-2*deep_level-overhead-28 > 700000
        gap = root/budget+arb(2)**-70
        shallow = marginal*inflation
        deep = 3*inflation/(arb(".11")*deep_level*log2)
        print("minimum lists", budget, arb(".5")/shallow-7600000*gap,
              arb(".5")/deep-7600000*gap)


if __name__ == "__main__":
    ctx.prec = 96
    harmonic_panels()
    phase_tables()
    gate_integrals()
    real_comparisons()
    source_panel()
    cyclic_control()
    tournament_controls()
    prices()
