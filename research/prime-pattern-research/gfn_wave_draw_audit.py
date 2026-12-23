"""Independent layer integrals and cost replay for the random whole-list trim."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import accumulate, combinations, pairwise, permutations, product
from math import factorial, floor
from pathlib import Path

from gfn_wave_weighted import RANK_DIGEST, audit, discovery


ranks = audit.ranks
GRID = range(445000, 510001, 25)
TRIM = 320000000 - 898489
EARLY = D("1.10616559472751")
LATE = D(".101087296434")
QUARTER = D(".008053088075")
REMAINDER_DENOMINATOR = 2 * ((1 << 22) - 1)


def order_checks():
    """Check the squared error and all ordered hit counts with integer totals."""
    widths = (19, 13, 10, 7, 1)
    center, full = 12, 29
    reserve = full - max(widths)
    masks = orders = biased = 0
    for n in range(1, 6):
        for live in combinations(widths, n):
            total = sum(center - w for w in live)
            square = sum((center - w)**2 for w in live)
            for cap in range(1, 6):
                t = min(cap, n)
                errors = []
                for selected in combinations(live, t):
                    numerator = n * sum(center - w for w in selected)
                    errors.append(numerator - t*total)
                    d = -(-max(0, numerator) // (t*reserve))
                    length = min(t, max(0, cap-d))
                    losses = [[0]*cap for _ in range(t+1)]
                    for ordered in permutations(selected):
                        assert length*full - sum(ordered[:length]) <= cap*(full-center)
                        # Every subset of h hit identities has the same distribution.
                        for h in range(1, t+1):
                            first = min(ordered.index(w) for w in selected[:h])
                            if first >= length:
                                for checkpoint in range(first, cap):
                                    losses[h][checkpoint] += 1
                        orders += 1
                    assert max(map(max, losses))*cap <= d*factorial(t)
                    # Put the only hit last in the fixed order.
                    biased += length < t and d < cap
                assert sum(errors) == 0
                assert (n-1)*sum(e*e for e in errors) == len(errors)*t*(n-t)*(n*square-total**2)
                masks += 1
    assert biased
    print("Mask-cap pairs, orders, biased failures", masks, orders, biased)


def variance_checks():
    """Use primitive rows (1,i), translated targets and signed coefficients."""
    targets = (0, 0, 0, 1, 1)
    weights = (-7, -1, 2, 5, 11)
    neighbors = max(sum(abs(i-j)-1 for j in range(5) if j != i) for i in range(5))
    signs = set()
    active = [weights]
    for k in (4, 6):
        masks = [tuple((x+i*y) % k != b for i, b in enumerate(targets))
                 for x, y in product(range(k), repeat=2)]
        for i, j in combinations(range(5), 2):
            covariance = sum(not row[i] and not row[j] for row in masks) - 1
            assert abs(covariance) <= abs(i-j)-1
            signs.add((covariance > 0) - (covariance < 0))
        following = []
        for signed in active:
            outcomes = [tuple(w*y for w, y in zip(signed, mask, strict=True)) for mask in masks]
            sums = [sum(outcome) for outcome in outcomes]
            variance = k**2 * sum(v*v for v in sums) - sum(sums)**2
            assert variance <= k**2 * (k-1+neighbors) * sum(w*w for w in signed)
            following.extend(outcomes)
        active = following
    assert {-1, 1} <= signs
    paths = len(active)
    sums = [sum(row) for row in active]
    variance = paths * sum(x*x for x in sums) - sum(sums)**2
    diagonal = sum(paths * sum(x*x for x in col) - sum(col)**2 for col in zip(*active))
    assert 3*variance <= (3+neighbors)*diagonal
    assert 4*diagonal <= paths**2 * sum(w*w for w in weights)
    print("Signed lift paths, final variance and diagonal numerators", paths, variance, diagonal)


def upper(t):
    early = t - max(0, t - D(".030772943192") * max(t, 430000)) * D(".412062186205")
    return min(early, D(".9528") * early + D(".0472") * D("17654.4"))


def excess(t, losses):
    return min(t * D(".60433"), min(cost * max(t, m) for m, cost in losses))


def deficit(t):
    early = min(D(t) / 2, D(".015386471596") * max(t, 430000))
    late = min(D(t) / 2, 3600000 * D(".002452"))
    return EARLY * early + LATE * late


@dataclass(frozen=True)
class GridPoint:
    generic_gap: D
    centered_gap: D
    variance: D


def integrate(points, values, start):
    """Integral of right-continuous step values between consecutive endpoints."""
    terms = ((b - a) * f for (a, b), f in zip(pairwise(points), values[:-1], strict=True))
    return list(accumulate(terms, initial=start))


def grid(counts, widths, rates):
    n = counts[-1]
    mass = [b-a for a, b in pairwise([0, *counts])]
    first = sum(w*m for w, m in zip(widths, mass, strict=True))
    second = sum(w*w*m for w, m in zip(widths, mass, strict=True))
    spread = second - D(first)**2 / n
    losses = [(m, -p.ln() - D(".61167")) for m, p in zip(ranks.COUNTS, rates, strict=True)]
    penalties = [excess(t, losses) for t in counts]
    lower = []
    for t, loss in zip(counts, penalties, strict=True):
        rate = (-D(".61167") - loss/t).exp()
        lower.append(D(t) * floor(rate * 10**10) / 10**10)
    remainder = D(1) / REMAINDER_DENOMINATOR
    negative = [e + t * (QUARTER + remainder)
                for e, t in zip(penalties, counts, strict=True)]
    suffixes = [n - before for before in [0, *counts[:-1]]]
    high = [upper(t) for t in reversed(suffixes)]
    positive = [deficit(t) for t in reversed(suffixes)]
    ascending = widths[::-1]
    # Integrate contributions from either side up to each archived width.
    plus = integrate(ascending, high, D(0))[::-1]
    plus_bias = integrate(ascending, positive, D(0))[::-1]
    minus = integrate(widths, lower, D(0))
    minus_bias = integrate(widths, negative, D(0))
    half = (EARLY + LATE) / 2
    base = (-half).exp()
    assert half.exp() - 1 < D("1.38") * half
    assert (1 + D(34912) / ((1 << 22) - 1)) / 4 < D(".253")
    result = {}
    j = len(widths) - 2
    for x in GRID:
        while widths[j] < x:
            j -= 1
        assert widths[j] >= x >= widths[j+1]
        offset, distance = x - widths[j+1], widths[j] - x
        t = n - counts[j]
        gross = plus[j+1] + offset * upper(t)
        savings = -minus[j] + distance * lower[j]
        debit = plus_bias[j+1] + offset * deficit(t)
        benefit_loss = -minus_bias[j] + distance * negative[j]
        raw = n*x - first + D("1.38")*debit + benefit_loss
        centered = raw * base if raw < 0 else raw
        variance = D(".253") * (n*x*x - 2*x*first + second)
        result[x] = GridPoint(savings - gross, -centered, variance)
    print("Rows, width sum, square sum and spread", n, first, second, round(spread, 6))
    return result, spread, plus


def weighted_limits(counts, widths, means):
    """Invert the one-sided exponent at integer deficit values."""
    log_risk = D(10**12).ln()
    rows = [b-a for a, b in pairwise([0, *counts])]
    limits = []
    mass = squares = size = 0
    prior = widths[-1]
    for width, multiplicity, mean in reversed(list(zip(widths, rows, means, strict=True))):
        change = width - prior
        squares += 2 * change * mass + change**2 * size
        mass += change * size
        size += multiplicity
        prior = width
        step = D(mass) / (3 << 22)
        variance = D(".505") * squares
        lo, hi = floor(mean), mass + 1
        while hi - lo > 1:
            mid = (hi + lo) // 2
            gap = mid - mean
            if gap**2 > 2 * log_risk * (variance + step * gap):
                hi = mid
            else:
                lo = mid
        limits.append((width, lo))
    return limits


def sampling(cap, n, rate, spread):
    shortage = ranks.shortage(cap, n, rate)
    return (cap + 1) * spread * (upper(n) - cap + shortage) / cap**2


def untrimmed_limit(counts, widths, rates, reference, pivot_limits, fees, ceiling):
    """Recheck the old full-sample sensitivity before allowing trims."""
    n = counts[-1]
    vacancy = ranks.shortage(reference, n, rates[-1])
    full = ranks.carry.MIXED + (fees.overhead + ranks.carry.PLAIN*ranks.PLAIN) / ranks.MIXED
    witnesses = [(t, -b.ln() - D(".61167")) for t, b in zip(ranks.COUNTS, rates, strict=True)]
    suffixes = [n - before for before in [0, *counts[:-1]]]
    live = []
    for size in suffixes:
        rate = (-D(".61167") - excess(size, witnesses)/size).exp()
        live.append(D(size)*floor(rate * 10**10 - D("1e-30")) / 10**10)

    def necessary(x):
        margin = full*vacancy + x*n*D("256e-12")
        for i, (large, small) in enumerate(pairwise(widths)):
            margin += max(0, large-max(small, x)) * upper(counts[i])
            margin -= max(0, min(large, x)-small) * live[i+1]
        return margin

    assert necessary(ceiling) < 0 <= necessary(ceiling-1)
    previous = max(reference*w-limit for w, limit in pivot_limits)
    waived = ((reference*ceiling-previous)*ranks.MIXED + 6*86400) / ranks.YEAR
    print("Untrimmed ceiling, possible further years upper", ceiling, round(waived, 9))


def expected_jobs(gap, variance):
    def hinge(g):
        return ((g*g + variance).sqrt() - g) / (2 * TRIM)

    tail = variance / (variance + gap**2) if gap > 0 else D(1)
    return hinge(gap) + tail, hinge(gap - TRIM)


def passes(allowance, gap, variance):
    # Hinge(g) <= q iff q >= 0 and 4 r q (g + r q) >= V.
    budget = allowance * TRIM
    shifted = 4 * budget * (gap - TRIM + budget) >= variance
    tail = variance / (variance + gap*gap) if gap > 0 else D(1)
    residue = budget - TRIM * tail
    ordinary = residue >= 0 and 4 * residue * (gap + residue) >= variance
    return ordinary or shifted


def replay(inputs, density, base_cap, floor_score, expected_price):
    points, spread, limits, n, rate, groups, fees = inputs
    rows = {k: discovery(k, density, n, rate) for k in range(base_cap-1, base_cap+18)}
    added = {k: sampling(k, n, rate, spread) for k in rows}
    unit = fees.overhead + ranks.carry.MIXED * ranks.MIXED + ranks.carry.PLAIN * ranks.PLAIN
    retry = fees.retry + D("1.05") * ranks.carry.SPAN * ranks.PLAIN
    premium = ranks.carry.L * (ranks.PLAIN - ranks.MIXED)
    assert unit > 320000000 * ranks.MIXED
    for offset, target in enumerate((floor_score, rows[base_cap][0])):
        reference = base_cap + offset
        bits = max(reference * w - limit for w, limit in limits)
        old_starts = rows[reference][1][0]
        old, old_blocks = audit.price(reference, bits, old_starts, groups, fees, 6)
        assert abs(old - expected_price[offset]) < D("1e-9")
        assert rows[reference-1][0] - D("256e-12") < target <= rows[reference][0] - D("256e-12")
        print("Density, old cap, credit, score target, price", density, reference, bits,
              round(target, 16), round(old, 10))
        for mode in ("generic_gap", "centered_gap"):
            choices = []
            for cap in range(reference-1, reference+17):
                raw, (starts, slow) = rows[cap]
                allowance = (raw - target) * cap
                if allowance <= 0:
                    continue
                viable = [x for x, point in points.items()
                          if passes(allowance, getattr(point, mode), point.variance + added[cap])]
                if not viable:
                    continue
                x = max(viable)
                price, blocks = audit.price(cap, cap*x, starts, groups, fees, 7)
                choices.append((price, cap, x, blocks, starts, slow))
            price, cap, x, blocks, starts, slow = min(choices)

            def score(k, credit):
                point = points[credit]
                jobs = expected_jobs(getattr(point, mode), point.variance + added[k])
                return rows[k][0] - min(jobs) / k

            side = [score(cap, y) for y in (x-25, x, x+25)]
            neighbors = [score(k, x) for k in (cap-1, cap, cap+1)]
            assert side[2] < target <= min(side[:2])
            saved = old - price
            direct = ((reference-cap)*unit + (cap*x-bits)*ranks.MIXED
                      + (old_blocks-blocks)*premium + (old_starts-starts)*retry - 86400)
            assert abs(saved - direct / ranks.YEAR) < D("1e-39")
            gap = getattr(points[x], mode)
            jobs = expected_jobs(gap, points[x].variance + added[cap])
            print(mode, "cap, x, blocks, retries, slow", cap, x, blocks, starts, slow)
            print("Mean margin, survival variance, sample variance, two job costs",
                  round(gap, 6), round(points[x].variance, 3), round(added[cap], 3),
                  *(round(v, 12) for v in jobs))
            print("Credit neighbors", *(round(s, 16) for s in side))
            print("Cap neighbors", *(round(s, 16) for s in neighbors))
            print("Price, saving, percent, speedup, above 5", round(price, 10),
                  round(saved, 10), round(100*saved/old, 9), round(old/price, 10), saved > 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable audit checks")
    with localcontext() as context:
        context.prec = 53
        order_checks()
        variance_checks()
        source = Path(__file__).with_name("gfn_wave_quantile.txt")
        assert sha256(source.read_bytes()).hexdigest() == RANK_DIGEST
        counts, widths = ranks.read_endpoints()
        with redirect_stdout(None):
            rates = ranks.mean_floors()
            fees = ranks.tariff(4, ranks.carry.prices())
            groups = ranks.late_limits()
        grid_points, spread, positive = grid(counts, widths, rates)
        limits = weighted_limits(counts, widths, positive)
        for cap, ceiling in ((1572256, 507444), (1588129, 507496)):
            untrimmed_limit(counts, widths, rates, cap, limits, fees, ceiling)
        inputs = grid_points, spread, limits, counts[-1], rates[-1], groups, fees
        replay(inputs, D(1), 1572256, D(".500088250030704"),
               (D("112927.7026923167"), D("112927.7733954706")))
        replay(inputs, D(".99"), 1588129, D(".500088407581535"),
               (D("114049.8825119286"), D("114049.9532135647")))
