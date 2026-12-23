"""Uniform whole-list pricing using signed width, sampling variance and prefix trims."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, permutations, product
from math import ceil, gcd

from flint import ctx

import gfn_wave_prefix_law as prefix
from gfn_wave_prefix_law import ranks, shared


SIZE = 3_129_803
JUMP = 1 << 22
GRID = range(445_000, 510_001, 25)
UNIT = shared.P - 898_489
CHARGES = (
    (1_572_256, 749860, 464119244948, "113036.2054484612", "112927.7026923167", "112927.7733954706"),
    (1_588_129, 757251, 475782818074, "114160.4581087157", "114049.8825119286", "114049.9532135647"),
)


def sample_checks():
    widths = (17, 14, 12, 5, 1)
    full, credit = 27, 11
    subsets = ordered = comparisons = fixed_failures = 0
    for flags in product((0, 1), repeat=len(widths)):
        live = [w for w, keep in zip(widths, flags, strict=True) if keep]
        if not live:
            continue
        n = len(live)
        mean = F(sum(live), n)
        spread = sum((w-mean)**2 for w in live)
        for cap in range(1, 6):
            size = min(cap, n)
            estimates = []
            for sample in combinations(live, size):
                estimate = n*(credit-F(sum(sample), size))
                estimates.append(estimate)
                trim = max(0, ceil(estimate/(full-max(widths))))
                limit = min(size, max(0, cap-trim))
                subsets += 1
                orders = list(permutations(sample))
                for order in orders:
                    assert sum(full-w for w in order[:limit]) <= cap*(full-credit)
                    ordered += 1
                for marks in range(size+1):
                    winners = set(sample[-marks:]) if marks else set()
                    first = [next((j for j, w in enumerate(order) if w in winners), size)
                             for order in orders]
                    for k in range(1, cap+1):
                        losses = sum(limit <= hit < min(k, size) for hit in first)
                        assert cap*losses <= trim*len(orders)
                        fixed_failures += limit <= first[0] < min(k, size) and trim < cap
                        comparisons += 1
            target = n*(credit-mean)
            assert sum(estimates) == target*len(estimates)
            variance = F(n*(n-size), size*(n-1))*spread if n > 1 else 0
            assert sum((x-target)**2 for x in estimates) == variance*len(estimates)
    assert fixed_failures
    print("Subsets, orders, prefixes, biased-order failures",
          subsets, ordered, comparisons, fixed_failures)


def signed_checks():
    # Two columns of affine equations, including opposite covariance signs.
    rows = ((0, 0), (0, 1), (1, 0), (2, 0), (3, 1))
    sizes = (4, 6)
    masks = []
    signs = set()
    bound = F(0)
    for k in sizes:
        values = [tuple((x+a*y) % k != b for a, b in rows)
                  for x, y in product(range(k), repeat=2)]
        masks.append(values)
        for i, (a, _) in enumerate(rows):
            excess = 0
            for j, (b, _) in enumerate(rows):
                if i == j:
                    continue
                joint = sum(not v[i] and not v[j] for v in values)
                signs.add((joint > 1)-(joint < 1))
                assert abs(joint-1) <= gcd(k, a-b)-1
                excess += gcd(k, a-b)-1
            bound = max(bound, F(excess, k-1))
    assert {-1, 1} <= signs
    first, last = masks
    s = F(3, 4)*F(5, 6)
    cases = 0
    for weights in product((-1, 0, 1), repeat=len(rows)):
        baseline = sum(weights)*s
        diagonal = sum(w*w for w in weights)*s*(1-s)
        squares = 0
        for a in first:
            for b in last:
                total = sum(w*x*y for w, x, y in zip(weights, a, b, strict=True))
                squares += (total-baseline)**2
        assert squares <= (1+bound)*diagonal*len(first)*len(last)
        cases += 1
    print("Signed variance checks, column paths", cases, cases*len(first)*len(last))


def upper(t):
    compatible = max(0, t-D(".030772943192")*max(t, 430000))
    early = t-D(".412062186205")*compatible
    return early-D(".0472")*max(0, early-D("17654.4"))


def inputs():
    with redirect_stdout(None):
        witness = shared.prefix_floors()
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    counts = [m for m, _ in ranks.ranks(32)]
    raw = ranks.DATA.read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    widths = [int(prefix.HEIGHT)-1-ranks.length(16*int(d)) for d in raw.split()]
    assert len(widths) == len(counts) == 256 and counts[-1] == SIZE
    assert widths[0] == 898489 and shared.P < shared.carry.MIXED
    assert bill.overhead > 0 and shared.RATES[1] > shared.RATES[0] > 0
    groups = [shared.final.limits(t) for t in (1642053, 1062879, 587870, 236528, 83482, 23780)]
    assert groups == [1571536, 1018496, 564638, 228533, 81762, 23780]
    return counts, widths, witness, bill, groups


def weighted_replay(counts, widths):
    """Compute deficit masses via differences of cumulative upper means."""
    upper_tail = [upper(SIZE-t) for t in [0, *counts]]
    days = D(10**12).ln()
    weights = [(w, end-start, left-right) for w, (start, end), (left, right)
               in zip(widths, pairwise([0, *counts]), pairwise(upper_tail), strict=True)]
    results = []
    for pivot in widths:
        mass = sum((pivot-w)*m for w, m, _ in weights if w < pivot)
        second = sum((pivot-w)**2*m for w, m, _ in weights if w < pivot)
        mean = sum((pivot-w)*u for w, _, u in weights if w < pivot)

        def passes(amount):
            gap = amount-mean
            return gap > 0 and gap*gap > days*(D("1.01")*second+2*gap*mass/(3*JUMP))

        lo, hi = 0, mass+1
        while hi-lo > 1:
            mid = (lo+hi)//2
            if passes(mid):
                hi = mid
            else:
                lo = mid
        assert not passes(lo) and (lo == mass or passes(lo+1))
        results.append((pivot, lo))
    return results


def profile(counts, widths, witness):
    early, late = D("1.10616559472751"), D(".101087296434")
    quarter = D(".008053088075")
    half = (early+late)/2
    baseline = (-half).exp()
    loss = quarter+D(1)/(2*(JUMP-1))
    assert (half.exp()-1)/half < D("1.38")
    assert ranks.BASE < half+loss < 2*half+loss < D("1.216")
    assert (1+D(34912)/(JUMP-1))/4 < D(".253")
    rates = ranks.floors(counts, witness)
    anchors = [(m, -b.ln()-ranks.BASE) for m, b in zip(ranks.SURVIVORS, witness, strict=True)]
    # Negative signed weights form prefixes. Positive weights form suffixes.
    losses = [D(0)]
    lower_prefix = [D(0)]
    for t, rate in zip(counts, rates, strict=True):
        penalty = min(max(t, m)*z for m, z in anchors)
        losses.append(min((D("1.216")-ranks.BASE)*t, penalty)+t*loss)
        lower_prefix.append(rate*t)
    deficits = []
    upper_suffix = []
    for before in [0, *counts]:
        t = SIZE-before
        d1 = min(D(t)/2, D(".015386471596")*max(430000, t))
        d2 = min(D(t)/2, D(".002452")*3600000)
        deficits.append(early*d1+late*d2)
        upper_suffix.append(upper(t))
    multiplicity = [b-a for a, b in pairwise([0, *counts])]
    mass = sum(n*w for n, w in zip(multiplicity, widths, strict=True))
    squares = sum(n*w*w for n, w in zip(multiplicity, widths, strict=True))
    spread = squares-D(mass)**2/SIZE
    def differences(sequence):
        return [b-a for a, b in pairwise(sequence)]

    rows = list(zip(widths, differences(upper_suffix), differences(lower_prefix),
                    differences(deficits), differences(losses), strict=True))
    inflation = D("1.38")
    points = []
    for x in GRID:
        generic = signal = D(0)
        for w, upper_change, lower_change, deficit_change, loss_change in rows:
            if x > w:
                generic -= (x-w)*upper_change
                signal -= (x-w)*deficit_change*inflation
            else:
                generic -= (w-x)*lower_change
                signal += (w-x)*loss_change
        raw = SIZE*x-mass+signal
        centered = raw*baseline if raw < 0 else raw
        variance = D(".253")*(squares-2*x*mass+SIZE*x*x)
        points.append((x, -generic, -centered, variance))
    print("Mass, second moment, centered squares", mass, squares, round(spread, 4))
    return points, spread


def score(density, cap, rate):
    model = shared.final
    p = model.campaign.budget.models.prime_rate(density)*(-prefix.CUT).exp()
    dummy = p*model.DUMMY.exp()
    risk = (model.RECOVERY.RESIDUAL+model.campaign.budget.TAIL+D("1e-19")
            +model.campaign.pool.DEBIT+model.mass.DEBIT+model.DEBIT
            +model.EXTRA_RISK+shared.EXTRA+D("1e-30")+prefix.ERROR+prefix.GROUP)
    (retries, _), checkpoints = prefix.checkpoints(cap)
    gap = SIZE*rate-cap
    short = ((gap**2+SIZE*model.VARIANCE).sqrt()-gap)/2
    value = -risk
    for k, weight, exposure in checkpoints:
        assert 0 < exposure < model.DUMMY*k
        value += weight*max(shared.hit_bounds(k, p, dummy, exposure, short, D(0)))
    return value, retries, short


def reprice(ref, info, rate, bill, groups, limits, points, spread):
    base, pivot, limit, old_total, same, higher = info
    scores = {c: score(ref.density, c, rate) for c in range(base-1, base+17)}

    def price(c, bits, days):
        jobs = shared.Campaign(ref.density, c, c, scores[c][1], scores[c][0], bits,
                               3*c, shared.final.wave.upper_blocks(c, groups), bill)
        return jobs.price(*shared.RATES).total+days*shared.final.DAY

    previous = price(base, 118580*base, 5)
    assert abs(previous-D(old_total)) < D("1e-8")
    risk = D("256e-12")
    assert scores[base-1][0]-risk < ref.required <= scores[base][0]-risk
    assert scores[base][0]-risk < scores[base][0] < scores[base+1][0]-risk
    references = []
    for c, comparison in ((base, same), (base+1, higher)):
        credit, h, cut = max((c*w-cost, w, cost) for w, cost in limits)
        assert (h, cut) == (pivot, limit)
        total = price(c, credit, 6)
        assert abs(total-D(comparison)) < D("1e-8")
        references.append(total)
        print("Weighted cap, pivot, bound, bits, score, years", c, h, cut, credit,
              round(scores[c][0]-risk, 16), round(total, 10))

    def estimate(c, point, mode):
        x, _, _, var = point
        gap = point[mode]
        nominal, _, shortage = scores[c]
        sample = spread*(c+1)*(upper(SIZE)-c+shortage)/c**2
        v = var+sample
        tail = v/(v+gap**2) if gap > 0 else D(1)
        ordinary = ((v+gap**2).sqrt()-gap)/(2*UNIT)+tail
        shifted = ((v+(gap-UNIT)**2).sqrt()-gap+UNIT)/(2*UNIT)
        debit = min(ordinary, shifted)/c
        return nominal-debit, gap, v, ordinary, shifted

    for mode in (1, 2):
        for required, reference in zip((ref.required, scores[base][0]), references, strict=True):
            offers = []
            for c in scores:
                lo, hi = -1, len(points)
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if estimate(c, points[mid], mode)[0] < required:
                        hi = mid
                    else:
                        lo = mid
                if lo < 0:
                    continue
                x = points[lo][0]
                offers.append((price(c, c*x, 7), c, lo))
            total, c, j = min(offers)
            x = points[j][0]
            values = estimate(c, points[j], mode)
            before = estimate(c-1, points[j], mode)[0]
            after = estimate(c, points[j+1], mode)[0]
            assert max(before, after) < required <= values[0]
            assert reference-total > 5
            print("Mode, target, cap, credit, total, saved, %, ratio",
                  mode, round(required, 16), c, x, round(total, 10), round(reference-total, 10),
                  round(100*(reference-total)/reference, 9), round(reference/total, 10))
            print("C-1, selected, x+25, gap, variance, trim bounds",
                  round(before, 16), round(values[0], 16), round(after, 16),
                  *(round(v, 8) for v in values[1:]))
            print("Starts, blocks", scores[c][1], shared.final.wave.upper_blocks(c, groups))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        sample_checks()
        signed_checks()
        counts, widths, witness, bill, groups = inputs()
        limits = weighted_replay(counts, widths)
        points, spread = profile(counts, widths, witness)
        for ref, info in zip(prefix.OLD, CHARGES, strict=True):
            reprice(ref, info, witness[-1], bill, groups, limits, points, spread)
