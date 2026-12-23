"""Pooled probability and maximum visits at the 40-bit information set."""

from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import combinations
from math import prod


getcontext().prec = 60
N = 2766
LIVE = 5394290
CAP = D(".002")
THRESHOLD = D(".500087571661")
UPPER = D("1.2")
U = 1/D(131070)
LOSS = (D(".0040042001") + D(LIVE)/(2**23 * 131071)
        + 2*UPPER**2*U/(1-U) + D(N*(N+1))/(2**129))


def guaranteed(density, h, sharpen=False):
    rate = D("1.781072417990197")*40*density/333192839
    mass = LIVE*rate
    assert mass <= UPPER and CAP*UPPER < D(".25")
    assert CAP > 2*UPPER/N
    # Inclusion in a random union of the disjoint zero-path blocks
    # has size uniform(0..1023) + one fair bit + h times a fair bit.
    mean = D(1024+h)/2
    variance = D(1024**2-1)/12 + D(1+h*h)/4
    curvature = (mean*(N-mean)-variance)/(N*(N-1))
    contribution = 2*curvature*(CAP*UPPER-UPPER**2/N)
    if sharpen:
        center = h*mass/N
        coefficient = (1-(1+2*center)*(-2*center).exp())/center**2
        large = 512+h
        base_variance = D(1024**2-1)/12+D(".25")
        second = (large*(N-large)-base_variance)/(N*(N-1))
        contribution -= (2-coefficient)*second*(CAP*UPPER-UPPER**2/N)/2
    a = (-2*mass/N).exp()
    miss = (1-a**1024)*(1+a)*(1+a**h)/(4096*(1-a))
    return 1-miss-contribution-LOSS-D("1e-40")


def product_bound(density, h, cap):
    # Apply the sign-product inequality to the two sizes of the
    # first group, using the conservative whole-event debit.
    mass = LIVE*D("1.781072417990197")*40*density/333192839
    ratio = 1-2*(1-cap)*mass/N
    miss = (1-ratio**1024)*(1+ratio)*(1+ratio**h)/(4096*(1-ratio))
    return 1-miss-LOSS-D("1e-40")


def price():
    print("Total non-variance debit", LOSS)
    assert D(2**21)*UPPER/LIVE < D(".5")
    print("21-reply equal-rate upper", D(2**21)*UPPER/LIVE)
    for density in (D(1), D(".99")):
        low, high = 0, 1024
        while low+1 < high:
            mid = (low+high)//2
            if guaranteed(density, mid) >= THRESHOLD:
                high = mid
            else:
                low = mid
        assert guaranteed(density, low) < THRESHOLD <= guaranteed(density, high)
        # Change of the exponential term alone dominates the maximum
        # possible increase of the variance allowance in one step.
        a = (-2*LIVE*D("1.781072417990197")*40*density/(N*333192839)).exp()
        assert (1-a)*a**2047/2 > CAP*UPPER/(N-1)
        print("Density h predecessor, chosen, full", density, high,
              *(str(guaranteed(density, h))[:18] for h in (low, high, 1024)))
        while guaranteed(density, high-1, True) >= THRESHOLD:
            high -= 1
        print("Sharper h, predecessor, chosen", high,
              *(str(guaranteed(density, h, True))[:18] for h in (high-1, high)))
        if density == D(".99"):
            trimmed = high
    for density in (D(1), D(".99")):
        principal = guaranteed(density, trimmed, True)
        product = product_bound(density, trimmed, CAP)
        row_cap = D(2030)*UPPER/LIVE
        assert min(principal, product) > THRESHOLD
        print("Trimmed variance, product, cell-cap product", density,
              *(str(x)[:18] for x in (principal, product, product_bound(density, trimmed, row_cap))))
    full = 2047*N+2029
    best = (trimmed+1023)*N+2029
    assert best*20 <= 19*full < 19*5700000
    for visits in (full, best):
        print("Visits, saved vs 23, saved vs full", visits, 1-visits/7650755, 1-visits/full)
        for reserve in (D("5193105.156"), D("5482862.615")):
            seconds = 31557600-reserve-10
            print("Budget, per call, per visit", seconds, seconds/22, seconds/visits)


def descend(groups, rows, active, width):
    # Select a row by probing full-width cylinders, then only
    # surviving cells on that row. The very last block is implicit.
    calls = visits = 0
    for group in groups[:-1]:
        calls += 1
        visits += len(group)*width
        if sum(active[i].bit_count() for i in group) % 2:
            break
    else:
        group = groups[-1]
    while len(group) > 1:
        split = len(group)//2
        calls += 1
        visits += split*width
        if sum(active[i].bit_count() for i in group[:split]) % 2:
            group = group[:split]
        else:
            group = group[split:]
    row = group[0]
    live = rows[row]
    while len(live) > 1:
        split = len(live)//2
        calls += 1
        visits += split
        if (sum(live[:split]) & active[row]).bit_count() % 2:
            live = live[:split]
        else:
            live = live[split:]
    return bool(active[row] & live[0]), calls, visits


def controls():
    # Four distinct sparse supports on five columns, plus an omitted row.
    rows = [[1 << j for j in line] for line in
            ((0, 1, 3, 4), (1, 4), (0, 1, 2), (1, 2, 3, 4), (0, 1))]
    count = successes = claimed = failures = 0
    for h in (1, 2):
        groups = [tuple(range(h)), (2,), (3,)]
        for code in range(1 << sum(map(len, rows))):
            active = []
            for line in rows:
                active.append(sum(bit for j, bit in enumerate(line) if (code >> j) & 1))
                code >>= len(line)
            odd = any(sum(active[i].bit_count() for i in group) % 2 for group in groups)
            hit, calls, visits = descend(groups, rows, active, 5)
            assert not odd or hit
            assert calls <= 4 and visits <= (h+1)*5+3
            successes += hit
            claimed += odd
            failures += not hit and any(active[i] for group in groups for i in group)
            count += 1
    assert successes > claimed > failures > 0
    overflow = [[1 << j for j in range(5)]]
    assert descend([(0,)], overflow, [16], 5) == (True, 3, 4)
    assert not descend([(0, 1), (2,), (3,)], rows, [1, 2, 0, 0, 0], 5)[0]
    print("Small supports, hits, guaranteed, missed nonempty", count, successes, claimed, failures)

    # Exact fixed-size moment and even-sign identity on heterogeneous rows.
    weights = list(map(Fraction, ("1/32", "1/20", "1/10", "1/15", "1/7", "1/9")))
    n = len(weights)
    total = sum(weights)
    spread = sum(x*x for x in weights)-total**2/n
    for k in range(n+1):
        sums = [sum(choice) for choice in combinations(weights, k)]
        avg = k*total/n
        assert sum((z-avg)**2 for z in sums)/len(sums) == spread*k*(n-k)/(n*(n-1))
        if k:
            center = D(avg.numerator)/avg.denominator
            at_mean = (-2*center).exp()
            coefficient = (1-(1+2*center)*at_mean)/center**2
            for z in sums:
                point = D(z.numerator)/z.denominator
                delta = point-center
                bound = at_mean*(1-2*delta)+coefficient*delta**2
                assert (-2*point).exp() <= bound+D("1e-50")
    blocks = (weights[:2], weights[2:4], weights[4:])
    signs = [prod(1-2*x for x in group) for group in blocks]
    direct = prod((1+s)/2 for s in signs)
    expansion = sum(prod(pick) for k in range(4) for pick in combinations(signs, k))/8
    assert direct == expansion
    # A concentrated admissible total defeats the pooled-only inference.
    rate = D("1.16")/2000
    odd = (1-(1-2*rate)**2000)/2
    assert 2048*odd/N < D(".34")
    assert LIVE*D("1.781072417990197")*40/333192839 < 1.16
    print("Single heavy row, odd block detection", 2048*odd/N)


if __name__ == "__main__":
    price()
    controls()
