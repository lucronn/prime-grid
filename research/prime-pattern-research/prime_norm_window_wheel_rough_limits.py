"""Mask-only prediction limits for independently sampled affine panels."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod

import prime_norm_window_wheel_buchstab as draw
from prime_norm_window_wheel_caps import N, PL, PU


LEFT, RIGHT = draw.MINIMUM, 18_000_000
QUOTA = 8
PAD = D("1e-35")


def analytic():
    c = D(".5593")
    assert 1+D(2).ln()-3*c > (c-D(".5"))/4
    assert (1+D("1.5").ln())/D("2.5") > c
    assert (1+D(2).ln())/3 > c
    assert 1/D("1.5") > D("1.5").ln()
    ratio = D((draw.H-1)*(LEFT-1))/((draw.H+1)*(LEFT+1))
    assert ratio > D(".99999979")
    assert c*ratio*(-D("1e-10")).exp()*(1-D(2)**-68) > D(".55901")
    assert (draw.H-1)/(LEFT+1) < 32
    assert (draw.H-1)/(RIGHT+1) > 18
    step = 1024
    low = [0.0]*step+[1.0]*(step+1)
    for j in range(step, 32*step):
        low.append(low[-1]+low[j]/(j+1))
    check = min(low[j]*step/(j+1) for j in range(3*step, 33*step))
    assert check > .559
    print("lower delay check", check, "minimum argument ratio", ratio)


def inputs(g, bits):
    length = N//g
    u = D(draw.H+1)/(bits-1)
    low = D(".559")*u*PL
    high = D(".568")*u*PU+D(2)**-1000
    all_hits = length*high
    pairs = comb(length, 2)*draw.PADDING*high**2
    head_mass = length*low-pairs
    one_rank = low-(length-1)*draw.PADDING*high**2
    multiple = 2*comb(length, 2)*draw.PADDING*PU*high
    assert low > 2*(length-1)*draw.PADDING*high**2
    assert 0 < multiple < all_hits/2 < D(".5")
    assert 0 < PU/one_rank < D(".5")
    assert 0 < length*PU < head_mass < all_hits
    return head_mass, PU/one_rank, multiple, all_hits


def ceiling(g, left, right, policy):
    head, rho, _, _ = inputs(g, right)
    if policy == "ordered":
        return draw.stopped(g, QUOTA, head, (N//g)*PU)+PAD
    _, _, multiple, hits = inputs(g, left)
    miss = (1-multiple)**g
    if policy == "unlimited":
        return 1-miss*(1-rho)**QUOTA+PAD
    assert policy in ("finite", "budget")
    singles = hits-2*multiple
    if policy == "budget":
        singles = min(singles, ((N//g)*PU-multiple)/rho)
    rate = singles/(1-multiple)
    return 1-miss*(1-draw.stopped(g, QUOTA, rate, rate*rho))+PAD


def recurrence(g, b, policy):
    head, rho, multiple, hits = inputs(g, b)
    if policy == "ordered":
        clean = (N//g)*PU
        empty, other = 1-head, head-clean
        multiple = 0
    elif policy in ("finite", "budget"):
        singles = hits-2*multiple
        if policy == "budget":
            singles = min(singles, ((N//g)*PU-multiple)/rho)
        other = singles*(1-rho)
        empty = 1-singles-multiple
    else:
        return 1-(1-multiple)**g*(1-rho)**QUOTA
    miss = [D(1)]*(QUOTA+1)
    for _ in range(g):
        miss = [(1-multiple)*miss[0]]+[
            empty*miss[c]+other*miss[c-1] for c in range(1, QUOTA+1)]
    return 1-miss[-1]


def cover(g, policy):
    pieces = []
    def search(left, right):
        bound = ceiling(g, left, right, policy)
        if bound < D(".5"):
            pieces.append((left, right, bound))
            return None
        if left == right:
            return left
        middle = (left+right)//2
        cross = search(left, middle)
        if cross is None:
            cross = search(middle+1, right)
        return cross

    first = search(LEFT, RIGHT)
    assert first and pieces and pieces[0][0] == LEFT and pieces[-1][1] == first-1
    assert all(a[1]+1 == b[0] for a, b in zip(pieces, pieces[1:]))
    assert max(x[2] for x in pieces) < D(".5")
    previous, current = [ceiling(g, b, b, policy) for b in (first-1, first)]
    assert previous < D(".5") <= current
    for b in (first-1, first, LEFT, RIGHT):
        assert abs(ceiling(g, b, b, policy)-recurrence(g, b, policy)) < D("1e-32")
    print(g, policy, "last excluded", first-1, "upper", f"{previous:.14f}",
          "next", f"{current:.14f}", "pieces", len(pieces),
          "at minimum", f"{ceiling(g, LEFT, LEFT, policy):.9f}")
    return first


def miniature():
    tally = Counter()
    for length in range(1, 5):
        for values in product(range(3), repeat=length):
            # 2 is prime. A deeper cutoff can remove only a composite (1).
            hits = [i for i, v in enumerate(values) if v]
            primes = [i for i, v in enumerate(values) if v == 2]
            tally["panels"] += 1
            tally["edge"] += len(hits) == 1 and hits[0] in (0, length-1)
            tally["multi primes"] += len(primes) >= 2
            for order in permutations(range(length)):
                before = [j for j in order if values[j]]
                tally["composite before prime"] += bool(primes and values[before[0]] == 1)
                for remove in range(1 << length):
                    after = [j for j in before if values[j] == 2 or not (remove >> j & 1)]
                    assert not after or before
                    if before and values[before[0]] == 2:
                        assert after[0] == before[0]
                    tally["subset checks"] += 1
    # Multi-panel, non-identical rank orders, all caps and deletions.
    # A=empty, B=bad, C=clean. Each pair below lists possible shallow/deep states.
    transitions = [(0, 0), (1, 0), (1, 1), (1, 2), (2, 2)]
    for path in product(transitions, repeat=4):
        before, after = ([x[j] for x in path if x[j]] for j in range(2))
        for quota in (1, 2, 3, 4):
            assert 2 not in before[:quota] or 2 in after[:quota]
            tally["fixed order"] += 1
    # On a singleton-only policy removing one composite can create a bad
    # singleton before the prime, thereby spending the only allowed attempt.
    def singleton_only(panels):
        for panel in panels:
            hits = [v for v in panel if v]
            if len(hits) == 1:
                return hits[0] == 2
        return False
    assert singleton_only([(1, 1), (2, 0)]) and not singleton_only([(0, 1), (2, 0)])
    assert min(tally.values()) > 0
    print(tally)


def distributions():
    # States are ordinary miss, clean singleton, bad singleton, granted multi prime.
    rows = 0
    for denominator in (4, 6):
        for h in range(1, denominator):
            for d in range(h//2+1):
                mass = F(h, denominator)
                rho = F(1, 3)
                scores = []
                for j in range(d+1):
                    multi = F(j, denominator)
                    one = mass-2*multi
                    prob = [1-one-multi, one*rho, one*(1-rho), multi]
                    wins = 0
                    for path in product(range(4), repeat=3):
                        single = [x for x in path if x in (1, 2)]
                        if 3 in path or 1 in single[:2]:
                            wins += prod(prob[x] for x in path)
                    chance = one/(1-multi)
                    computed = 1-(1-multi)**3
                    if chance:
                        computed += (1-multi)**3*draw.stopped(3, 2, chance, chance*rho)
                    assert wins == computed and wins <= 1-(1-multi)**3*(1-rho)**2
                    scores.append(wins)
                    rows += 1
                assert scores == sorted(scores)
    # Opposite outcomes in two panels can beat the independent ceiling.
    assert 1 > 1-(1-F(1, 2))**2
    print("finite-control laws", rows)


def endpoint_controls():
    rho = F(3, 8)
    checks = strict = 0
    for values in product([F(j, 8) for j in range(4)], repeat=3):
        best = 1-prod(1-p for p in sorted(values, reverse=True)[:2])
        revealed = 0
        for flags in product((0, 1), repeat=3):
            mass = prod(p/rho if f else 1-p/rho for p, f in zip(values, flags))
            revealed += mass*(1-(1-rho)**min(2, sum(flags)))
        assert best <= revealed
        checks += 1
        strict += best < revealed
    assert strict
    print("posterior controls, strict", checks, strict)


if __name__ == "__main__":
    analytic()
    miniature()
    distributions()
    endpoint_controls()
    for count in (192, 256):
        cuts = [cover(count, policy) for policy in ("unlimited", "finite", "budget", "ordered")]
        assert cuts[0] <= cuts[1] <= cuts[2] <= cuts[3] < draw.crossover(count, QUOTA, False)
