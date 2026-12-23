"""Reprice a randomly ordered whole cohort from archived width guarantees."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import floor, gcd
from pathlib import Path

import gfn_wave_prefix_audit as audit


K = 1 << 22
TAIL = D("1e-12")
RANK_DIGEST = "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"


def subset_check():
    widths = (17, 13, 8, 6, 2, 1)
    full = 18
    cases = failures = 0
    for states in product(range(3), repeat=len(widths)):
        live = [w for w, s in zip(widths, states, strict=True) if s]
        paid = [w for w, s in zip(widths, states, strict=True) if s == 2]
        spent = full * len(paid) - sum(paid)
        for cap in range(len(paid), len(widths) + 1):
            failures += spent * len(widths) > cap * (full * len(widths) - sum(widths))
            for pivot in widths:
                excess = sum(max(0, pivot - w) for w in live)
                assert spent <= (full - pivot) * cap + excess
                cases += 1
    assert failures
    print("Subset inequalities and failed average controls", cases, failures)
    samples = 0
    for mask in product((0, 1), repeat=len(widths)):
        live = [w for w, y in zip(widths, mask, strict=True) if y]
        for cap in range(len(widths) + 1):
            size = min(cap, len(live))
            totals = [sum(paid) for paid in combinations(live, size)]
            assert len(live) * sum(totals) == len(totals) * size * sum(live)
            samples += len(totals)
    print("Uniform paid subsets across masks and caps", samples)


def lift_check():
    # Strike each row on x + a*y = b for independent uniform coordinates.
    # Parallel disjoint rows and intersecting rows give both covariance signs.
    rows = ((0, 0), (0, 1), (1, 0), (2, 0), (3, 1))
    widths = (11, 8, 6, 3, 1)
    columns = (4, 6)
    masks = {}
    signs = set()
    neighbors = 0
    for k in columns:
        masks[k] = [tuple((x + a*y) % k != b for a, b in rows)
                    for x, y in product(range(k), repeat=2)]
        for i, (a, _) in enumerate(rows):
            assert sum(not mask[i] for mask in masks[k]) == k
            row_sum = 0
            for j, (other, _) in enumerate(rows):
                if i == j:
                    continue
                hits = sum(not mask[i] and not mask[j] for mask in masks[k])
                assert hits <= gcd(a - other, k)
                signs.add((hits > 1) - (hits < 1))
                row_sum += gcd(a - other, k) - 1
            neighbors = max(neighbors, row_sum)
    assert {-1, 1} <= signs
    first, last = columns
    inflation = 1 + Fraction(neighbors, first - 1)
    paths = 0
    for pivot in widths:
        weights = [max(0, pivot - w) for w in widths]
        variance = inflation * sum(w*w for w in weights) / 2
        increment = Fraction(sum(weights), first)
        initial = Fraction(sum(weights) * (first - 1) * (last - 1), first * last)
        levels = []
        for mask in masks[first]:
            remaining = [w * y for w, y in zip(weights, mask, strict=True)]
            level = Fraction(sum(remaining) * (last - 1), last)
            assert level - initial <= increment
            finals = [sum(w*y for w, y in zip(remaining, end, strict=True))
                      for end in masks[last]]
            assert sum(finals) == level * len(finals) and max(finals) - level <= increment
            conditional = sum((s - level)**2 for s in finals) / len(finals)
            levels.append((level, conditional))
            paths += len(finals)
        assert sum(s for s, _ in levels) == initial * len(levels)
        before = sum((s - initial)**2 for s, _ in levels) / len(levels)
        assert all(before + after <= variance for _, after in levels)
    print("Two-column paths, maximum neighbor sum", paths, neighbors)


def upper_mean(size):
    deficit = D(".030772943192") * max(size, 430000)
    early = size - D(".412062186205") * max(0, size - deficit)
    return early - D(".0472") * max(0, early - D("17654.4"))


def mean_layers(counts, widths, rates):
    """Layer bounds for the positive and negative parts of a centered width."""
    ranks = audit.ranks
    anchors = [(m, -b.ln() - ranks.BASE)
               for m, b in zip(ranks.COUNTS, rates, strict=True)]

    def lower_mean(size):
        if not size:
            return D(0)
        loss = min(cost * max(m, size) for m, cost in anchors) / size
        survival = (-min(D("1.216"), ranks.BASE + loss)).exp()
        return size * D(floor(survival * 10**10 - D("1e-30"))) / 10**10

    upper = [upper_mean(t) for t in [0, *counts]]
    lower = [lower_mean(counts[-1] - t) for t in [0, *counts]]
    return [(w, b-a, c-d) for w, (a, b), (c, d) in
            zip(widths, pairwise(upper), pairwise(lower), strict=True)]


def price_ceiling(inputs, cap, credit):
    """Necessary first-moment inequality for the randomized paid list."""
    _, fees, count, rate, _, layers = inputs
    ranks = audit.ranks
    full = (fees.overhead + ranks.carry.MIXED * ranks.MIXED +
            ranks.carry.PLAIN * ranks.PLAIN) / ranks.MIXED
    short = ranks.shortage(cap, count, rate)

    def margin(center):
        signed = sum((w - center) * (upper if w >= center else lower)
                     for w, upper, lower in layers)
        return signed + full * short + center * count * len(layers) * TAIL

    low, high = 0, layers[0][0]
    while high - low > 1:
        mid = (low + high) // 2
        if margin(mid) < 0:
            high = mid
        else:
            low = mid
    assert margin(high) < 0 <= margin(low)
    years = ((cap * high - credit) * ranks.MIXED + 6 * 86400) / ranks.YEAR
    print("Vacancies, ceiling per job, adjacent margins, extra years upper, below 25",
          round(short, 9), high, round(margin(low), 6), round(margin(high), 6),
          round(years, 9), years < 25)


def pivot_limits(counts, widths):
    """Bound a nonnegative weighted deficit over the entire final list."""
    assert (1 << 24) * K == 1 << 46 and (1 << 24) * (1 << 55) == 1 << 79
    assert 1 - (-D("1.062268191059") / 2).exp() > D(".412062186205")
    assert 1 - (-D(".09674630136322") / 2).exp() > D(".0472")
    assert (1 + D(34912) / (K - 1)) / 2 < D(".505")
    layers = [upper_mean(counts[-1] - t) for t in [0, *counts]]
    sizes = [b - a for a, b in pairwise([0, *counts])]
    log_risk = -TAIL.ln()
    limits = []
    for pivot in widths:
        weights = [max(0, pivot - w) for w in widths]
        mass = sum(n*w for n, w in zip(sizes, weights, strict=True))
        squares = sum(n*w*w for n, w in zip(sizes, weights, strict=True))
        mean = sum((b - a) * m for (a, b), m in
                   zip(pairwise([0, *weights]), layers[:-1], strict=True))
        assert mean == sum(w * (a - b) for w, (a, b) in
                           zip(weights, pairwise(layers), strict=True))
        z = log_risk * mass / (3 * K)
        bound = mean + z + (z*z + D("1.01") * squares * log_risk).sqrt()
        limit = min(mass, floor(bound))
        assert mass == 0 or D("1e-25") < bound - floor(bound) < 1 - D("1e-25")
        limits.append((pivot, limit, mean, mass, squares))
    return limits


def discovery(cap, density, count, rate):
    """Whole-list price-independent score before the new tail charge."""
    ranks = audit.ranks
    incident = ranks.incidents
    starts, slow = incident.capacities(cap, incident.PAIRED)
    limits = starts + 5000, slow
    p = D("1.781072417990198") * 79 * density * (-audit.HAIRCUT).exp() / ranks.HEIGHT
    dummy = p * D(".06").exp()
    shortage = ranks.shortage(cap, count, rate)
    debit = (incident.RESIDUAL + D(256) / ((1 << 55) - 1) + D("1e-19") + D("3.6e-8")
             + D("8e-9") + D("1e-5") + D("1e-8") + D("1e-30") + D("16e-9")
             + audit.RISK + audit.GROUP_EXTRA)
    result = -debit
    previous = D(0)
    last_delivery = D(1)
    for gap in reversed(incident.GAPS):
        k = cap - gap
        assert 81*k <= incident.slow_limit(k)
        delivery = 1 - incident.pressure(k, incident.PAIRED, limits, D(1))[0]
        tilt = ranks.exposure(k) / k
        assert 0 < tilt < D(".06")
        miss = (1 - p * tilt.exp())**k
        chord = miss * ((1 - dummy)**(-k) - 1) / k
        hit = 1 - miss - min(dummy, chord) * shortage
        assert previous <= hit <= 1 and 0 <= delivery <= last_delivery
        result += (hit - previous) * delivery
        previous, last_delivery = hit, delivery
    return result, limits


def reprice(inputs, density, cap, required, old_score, old_price):
    groups, fees, count, rate, pivots, _ = inputs
    risk = len(pivots) * TAIL
    rows = [discovery(n, density, count, rate) for n in range(cap - 1, cap + 2)]
    scores = [s - risk for s, _ in rows]
    assert scores[0] < required <= scores[1] < rows[1][0] <= scores[2]
    assert abs(rows[1][0] - old_score) < D("1e-16")
    minimum = pivots[-1][0]
    previous, _ = audit.price(cap, cap * minimum, rows[1][1][0], groups, fees, 5)
    assert abs(previous - old_price) < D("1e-9")
    print("Density, previous price, adjacent adjusted scores", density, round(previous, 10),
          *(round(s, 16) for s in scores))
    for n, (_, (retries, slow)) in zip((cap, cap + 1), rows[1:], strict=True):
        best = max(pivots, key=lambda row: n * row[0] - row[1])
        pivot, limit, mean, mass, squares = best
        bits = n * pivot - limit
        total, blocks = audit.price(n, bits, retries, groups, fees, 6)
        saved = previous - total
        if n == cap:
            assert abs(saved - ((bits - n*minimum)*audit.ranks.MIXED - 86400)
                       / audit.ranks.YEAR) < D("1e-39")
            price_ceiling(inputs, n, bits)
        print("Cap, pivot, limit, mean, sum, squares", n, pivot, limit,
              round(mean, 8), mass, squares)
        print("Bits, per job, blocks, retries, slow", bits, round(D(bits)/n, 6),
              blocks, retries, slow)
        print("Total, net years, percent, speedup, passes 80", round(total, 10),
              round(saved, 10), round(100*saved/previous, 9), round(previous/total, 10),
              saved >= 80)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 55
        subset_check()
        lift_check()
        source = Path(__file__).with_name("gfn_wave_quantile.txt")
        assert sha256(source.read_bytes()).hexdigest() == RANK_DIGEST
        counts, widths = audit.ranks.read_endpoints()
        assert (len(widths), counts[-1], widths[0], widths[-1]) == (256, 3129803, 898489, 118580)
        with redirect_stdout(None):
            fees = audit.ranks.tariff(4, audit.ranks.carry.prices())
            groups = audit.ranks.late_limits()
            rates = audit.ranks.mean_floors()
        rate = rates[-1]
        assert rate == D(".5397586675") and audit.ranks.PLAIN > audit.ranks.MIXED
        assert audit.ranks.carry.MIXED > widths[0]
        assert groups == [1571536, 1018496, 564638, 228533, 81762, 23780]
        inputs = (groups, fees, counts[-1], rate, pivot_limits(counts, widths),
                  mean_layers(counts, widths, rates))
        reprice(inputs, D(1), 1572256, D(".500088250030704"), D(".5000883230928346"),
                D("113036.2054484612"))
        reprice(inputs, D(".99"), 1588129, D(".500088407581535"), D(".5000884319127850"),
                D("114160.4581087157"))
