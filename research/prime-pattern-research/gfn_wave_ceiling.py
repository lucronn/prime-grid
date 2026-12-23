"""Optimistic joint price and discovery limits for refined shift-four widths."""

from bisect import bisect_left, bisect_right
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, pairwise
from math import isqrt
from pathlib import Path

import gfn_prefix_recovery as recovery
from gfn_cell_budget import carry, tariff
from gfn_inverse_price import Campaign
from gfn_shift_four import ENDS
from gfn_valuation_order import length
from gfn_wave_final_audit import HEIGHT, exposure, late_limits
from gfn_wave_shared_audit import mean_floors
from gfn_wave_slots import WIDTHS, COUNTS, PREFIXES, YEAR


LOW = 52_097_788_600
POCKET = 320_000_000
RATES = D("6.48008869930816857"), D("6.51993273160819188")
MAXIMUM = 1_610_000
MINIMUM = 1_540_000
DEBIT = (D(".0030042202") + D(256)/((1 << 55)-1) + D("1e-19") + D("3.6e-8")
         + D("8e-9") + D("1e-5") + D("1e-8") + D("16e-9") + D("1e-30"))
TARGETS = (231422, 466561, 701760, 936732, 1172088, 1407019)
X_HASH = "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"
Y_HASH = "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"


def axis(first, last, prime, cutoff, expected):
    # Divide out each allowed prime over a short interval, retaining the last divisor.
    residues = list(range(first, last+1))
    largest = [0]*len(residues)
    for p in range(2, prime+1):
        if any(p % q == 0 for q in range(2, isqrt(p)+1)):
            continue
        for j in range((-first) % p, len(residues), p):
            largest[j] = p
            while residues[j] % p == 0:
                residues[j] //= p
    selected = []
    for i, residue in enumerate(residues):
        v = first+i
        if v % 3 and v % 16 and residue == 1 and (largest[i], v) <= (prime, cutoff):
            selected.append(v)
    assert len(selected) == 2400
    assert sha256(b"".join(v.to_bytes(8, "little") for v in selected)).hexdigest() == expected
    return selected


def counts(left, right, top):
    j = len(right)
    total = 0
    for x in left:
        while j and x*right[j-1] > top:
            j -= 1
        total += j
    assert total == sum(bisect_right(left, top//y) for y in right)
    return total


def anchors():
    raw = Path(__file__).with_name("gfn_wave_quantile.txt").read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    sets = raw.splitlines()
    assert len(sets) == len(ENDS)
    prior = 0
    result = {}
    for row, end, count, rank in zip(sets, ENDS, COUNTS, PREFIXES, strict=True):
        points = list(map(int, row.split()))
        assert len(points) == 32 and points[-1] == end
        assert all(lo < hi for lo, hi in pairwise(points))
        for j, cut in enumerate(points, 1):
            # The earlier quantile construction ranks from the right endpoint.
            result[cut] = rank-((32-j)*(count-prior)+31)//32
        assert result[end] == rank
        prior = count
    assert len(result) == 256
    return result


def profile(rank, parts, known=None):
    """Allow every pre-cut raw product up to the corresponding census cap."""
    result = []
    start = LOW-1
    prior = raw = previous_rank = 0
    for end, limit, width, final_rank in zip(ENDS, COUNTS, WIDTHS, PREFIXES, strict=True):
        assert HEIGHT-1-length(16*end) == width
        lower = start
        group = {z for z in known or () if start < z <= end}
        points = sorted(group)
        current_rank, current_raw = previous_rank, raw
        cuts = {start+(end-start)*j//parts for j in range(1, parts+1)}
        for cut in sorted(group | cuts):
            pairs = rank(cut)
            upper = current_rank+pairs-current_raw
            if cut in group:
                assert current_rank < known[cut] <= upper
                current_rank, current_raw = known[cut], pairs
                upper = current_rank
            elif group:
                next_cut = points[bisect_right(points, cut)]
                upper = min(upper, known[next_cut]-1)
            bound = min(limit, prior+upper-previous_rank)
            assert bound <= min(limit, prior+pairs-raw)
            if not result or bound > result[-1][0]:
                result.append((bound, HEIGHT-1-length(16*(lower+1))))
            lower = cut
        assert result[-1][0] == limit
        start, prior, raw = end, limit, pairs
        previous_rank = final_rank
    return result


@dataclass
class Budget:
    sizes: list
    widths: list
    logs: list
    cumulative: list

    def at(self, k):
        j = bisect_left(self.sizes, k)
        bits, log = self.cumulative[j]
        extra = k-(self.sizes[j-1] if j else 0)
        return bits+extra*self.widths[j], log+extra*self.logs[j]


def early(m):
    d = D(".015386471596")
    return m-D(".412062186205")*max(0, m-2*d*max(m, 430000))


def late(m):
    return m-D(".0472")*max(0, m-D("17654.4"))


def capped(m):
    return late(early(m))


def supply_checks():
    cutoff = 2*D(".015386471596")*430000
    join = cutoff+(D("17654.4")-cutoff)/(1-D(".412062186205"))
    assert cutoff < join < 430000
    marks = [0, cutoff-1, cutoff, cutoff+1, join-1, join, join+1, 429999, 430000,
             430001, *COUNTS]
    assert marks == sorted(marks)
    for m, n in pairwise(marks):
        assert D(".54")*m <= capped(m) <= m
        assert 0 < capped(n)-capped(m) <= n-m+D("1e-45")
    assert MAXIMUM < capped(COUNTS[-1]) < COUNTS[-1]
    for a in marks:
        for b in marks:
            assert late((D(a)+b)/2)+D("1e-45") >= (late(a)+late(b))/2
    print("Mean breakpoints and paired Jensen checks", len(marks), len(marks)**2)


def budget(rows, bound, exact=True):
    sizes, widths, logs, cumulative = [], [], [], [(0, D(0))]
    for n, width in rows:
        stop = bound(D(n))
        span = stop-(sizes[-1] if sizes else 0)
        assert span >= 0 and (not widths or width <= widths[-1])
        lift = -(1-D(width)/HEIGHT).ln() if exact else D(width)/HEIGHT
        bits, log = cumulative[-1]
        cumulative.append((bits+span*width, log+span*lift))
        sizes.append(stop)
        widths.append(width)
        logs.append(lift)
    return Budget(sizes, widths, logs, cumulative)


def clipping_checks():
    # Scale widths and height together and choose a strict upper derivative factor.
    checks = overstated = 0
    w = (9, 6, 4, 1)
    height = D(3000)
    f = [-(1-v/height).ln() for v in w]
    for limits in combinations_with_replacement(range(6), 3):
        for targets in combinations_with_replacement(range(6), 3):
            loss = sum((a-b)*max(0, t-m) for (a, b), t, m in
                       zip(pairwise(w), targets, limits, strict=True))
            overstated += loss > 0
            for k in range(1, 6):
                def total(prefix, rates):
                    boundaries = (0, *(min(k, t) for t in prefix), k)
                    return sum(v*(b-a) for (a, b), v in zip(pairwise(boundaries), rates, strict=True))

                assert total(targets, w)-total(limits, w) <= loss
                assert total(targets, f)-total(limits, f) <= D(loss)/(height-w[0])+D("1e-48")
                checks += 1
    assert 0 < overstated < checks//5
    print("Small clipping cases, overstated profiles", checks, overstated)


@cache
def reserves(n):
    return recovery.capacities(n, recovery.PAIRED)[0]+5000


def pressure_floor():
    # This initial positive summand appears in every single-incident risk bound.
    p = 1-(-recovery.pool.ONE).exp()
    return 318*recovery.pool.ONE**3/6*sum(p**j for j in range(recovery.ATTEMPTS))


def verify_constants(p, top):
    max_log = -(1-D(top)/HEIGHT).ln()
    slope = (D(".10413824981602")+D(".43909591818812")*D(".002452"))/2
    assert max_log+slope < D(".056")
    assert D(".056").exp()*HEIGHT/(HEIGHT-top) < D(".06").exp()
    a = p*D(".06").exp()
    assert 1-a*MAXIMUM/2 > D(".60")
    assert (-p*MINIMUM).exp()*(1+D(".056")/(1-a)) < D(".60")
    assert D(".056")/(1-a) < 1
    assert carry.MIXED > POCKET+top and RATES[1] > RATES[0] > 0


def crossing(profile, p, target, high):
    def score(k):
        q = p*((exposure(k)+profile.at(k)[1])/k).exp()
        return (1-pressure_floor())*(1-(1-q)**k)-DEBIT

    lo, hi = MINIMUM, high
    assert score(lo) < target <= score(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if score(mid) >= target:
            hi = mid
        else:
            lo = mid
    assert score(lo)+D("1e-20") < target < score(hi)-D("1e-20")
    return lo, score(lo), score(hi)


def cases(profiles, bill, groups, rates, density, required, original, published):
    p = D("1.781072417990198")*79*density/HEIGHT
    top = profiles[1][0][1]
    verify_constants(p, top)
    baseline = budget(zip((*TARGETS, original, original), WIDTHS, strict=True), D, False)

    def price(n, width):
        moved = 3*n+sum(min(n, group) for group in groups)
        plan = Campaign(density, n, n, reserves(n), required, width, 3*n, moved, bill)
        return plan.price(*RATES).total+D(3*86400)/YEAR

    actual = price(original, baseline.at(original)[0])
    assert abs(actual-published) < D("1e-8")
    assert price(MAXIMUM, MAXIMUM*top) > actual
    ref, _, _ = crossing(baseline, p, required, original)
    relaxed = price(ref, baseline.at(ref)[0])
    print("Density, original, relaxed jobs and savings", density, round(actual, 10), ref,
          round(actual-relaxed, 10))
    base = D(".61167")
    gaps = [(-r.ln()-base, count) for r, count in zip(rates, COUNTS, strict=True)]

    def interpolated(n):
        cost = base+min(g*max(1, m/n) for g, m in gaps)
        return n*(-min(D("1.216"), cost)).exp()

    previous_tight = 0
    for name, bound in (("all", D), ("mean", capped), ("certificate", lambda n: n*D(".54")),
                        ("interpolated", interpolated)):
        previous = 0
        for parts, intervals in profiles.items():
            if name == "interpolated" and parts != "merged":
                continue
            pro = budget(intervals, bound)
            assert pro.sizes[-1] > MAXIMUM
            jobs, below, above = crossing(pro, p, required, original)
            bits, _ = pro.at(jobs)
            total = price(jobs, bits)
            widths = price(ref, pro.at(ref)[0])
            saved = actual-total
            assert previous < total < actual
            assert relaxed > widths >= total and ref >= jobs
            previous = total
            print("Envelope, cuts, jobs floor index, bracketing scores", name, parts,
                  jobs, round(below, 14), round(above, 14))
            print("Width, height, floor price, ceiling saving, %, ratio", *(
                round(v, 9) for v in (relaxed-widths, widths-total, total, saved,
                                      100*saved/actual, actual/total)))
        assert previous_tight < total
        previous_tight = total
        print("Can rule out 0.1% by this bound", saved*1000 < actual)


def study():
    clipping_checks()
    supply_checks()
    left = axis(237380, 247387, 1619, 241231, X_HASH)
    right = axis(219470, 228725, 2017, 221870, Y_HASH)
    assert left[0]*right[0] == LOW
    @cache
    def rank(cut):
        return counts(left, right, cut)

    profiles = {n: profile(rank, n) for n in (1, 8, 64)}
    profiles["merged"] = profile(rank, 64, anchors())
    print("Endpoint upper widths", profiles[1])
    print("Nonempty intervals", [len(rows) for rows in profiles.values()])
    with redirect_stdout(None):
        rates = mean_floors()
        bill = replace(tariff(4, carry.prices()), screen=D("1517.5431112106"))
        groups = late_limits()
    assert rates[-1]+D("1e-10") < D(".54")
    assert bill.overhead > 0 and bill.retry > 0 and recovery.INTERVALS == 318
    print("Required pressure, debit", pressure_floor(), DEBIT)
    cases(profiles, bill, groups, rates, D(1), D(".500088250030704"), 1569989, D("112759.1923044002"))
    cases(profiles, bill, groups, rates, D(".99"), D(".500088407581535"), 1585854, D("113882.7491929982"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable controls")
    with localcontext() as decimal:
        decimal.prec = 55
        study()
