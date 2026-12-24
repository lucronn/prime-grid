"""What does a top-decile lift buy at a fixed inventory and delivery target?"""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

import gfn_family_four_even_margin as primary
import gfn_family_four_even_margin_check as check
from gfn_family_four_even_order import RANKS
from gfn_family_join_height import first_loss


audit = check.audit
WINDOWS = 388_736_063_997
TOTAL = 4_093_353*80//169
TOP = TOTAL//10
GAPS = audit.recovery.MASS.gaps


def costs(path, ranks):
    assert tuple(sha256(x.read_bytes()).hexdigest() for x in ranks) == RANKS
    counts, _ = audit.census(path, ranks)
    premium = D(primary.RATIO.numerator)/primary.RATIO.denominator
    menu = check.ranked_classes(counts, premium)
    assert counts.total() == 4_093_353 and len(menu) == 337
    all_rows, high, low = [], [], []
    source = previous = 0
    for price, key in menu:
        source += counts[key]
        end = source*80//169
        first = end//10-previous//10
        all_rows.append((price, end-previous))
        high.append((price, first))
        low.append((price, end-previous-first))
        previous = end
    assert previous == TOTAL and sum(size for _, size in high) == TOP
    print("Stock, high, premium", TOTAL, TOP, premium)

    def reserve(rows):
        funding = check.prefix_price(rows)
        return check.quote(WINDOWS, check.PANEL, premium, funding)

    return reserve(all_rows), reserve(high+low)


@cache
def weights(n):
    """Independent reconstruction from the risk on each supported prefix."""
    grants, bounds = audit.risks(n)
    assert grants == check.retry_count(n)
    previous = D(1)
    answer = []
    for gap, risk in zip(GAPS, bounds, strict=True):
        assert first_loss() <= risk <= previous
        answer.append((previous-risk, n-gap))
        previous = risk
    assert all(abs(u-v) < D("1e-43") and i == j
               for (u, i), (v, j) in zip(answer, primary.risks(n), strict=True))
    return answer


def delivered(cdf, n, debit):
    return sum(w*cdf(k) for w, k in weights(n))-debit


def first_quota(cdf, debit):
    """The incident terms can jump. Exclude earlier n with a common upper bound."""
    lo, hi = 1_400_000, audit.CAP
    threshold = (audit.TARGET+debit)/(1-first_loss())
    assert cdf(lo) < threshold <= cdf(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if cdf(mid) < threshold:
            lo = mid
        else:
            hi = mid
    assert (1-first_loss())*cdf(lo)-debit < audit.TARGET
    for n in range(hi, audit.CAP+1):
        score = delivered(cdf, n, debit)
        if score >= audit.TARGET:
            before = delivered(cdf, n-1, debit)
            assert before < audit.TARGET
            print("First full quota, first allowed by gross bound, previous and selected",
                  n, hi, round(before, 16), round(score, 16))
            return n
    raise ValueError("Insufficient supply")


def shifts(M, center, change):
    """Expand the squared distance in the first three falling factorials."""
    x = M-center-1
    unit = change/(center-1)**2
    return (unit*x**2, unit*(1-2*x)*(M-2), unit*(M-2)*(M-3))


def small_check():
    """Enumerate every hidden set and every list on two small inventories."""
    trials = 0
    for M, m, center in ((7, 2, 5), (8, 3, 6)):
        p = F(1, M)
        alpha = F(m, M)
        change = m*p/50
        tilt = shifts(M, center, change)
        outcomes = []
        marginals = [F(0)]*M
        for h in range(M+1):
            weight = p**h*(1-p)**(M-h)
            multiplier = 0
            if 1 <= h <= 3:
                var = h*alpha*(1-alpha)*(M-h)/(M-1)
                multiplier = tilt[h-1]/(comb(M, h)*weight*var)
            mass = F(0)
            for true in combinations(range(M), h):
                top = sum(i < m for i in true)
                prob = weight*(1+multiplier*(top-h*alpha))
                assert prob >= 0
                mass += prob
                for i in true:
                    marginals[i] += prob
                outcomes.append((set(true), prob))
            assert mass == comb(M, h)*weight
        assert marginals == [p+change/m]*m+[p-change/(M-m)]*(M-m)
        for k in range(1, M+1):
            for query in combinations(range(M), k):
                hits = sum(w for true, w in outcomes if not true.isdisjoint(query))
                j = sum(i < m for i in query)
                imbalance = F(j, m)-F(k-j, M-m)
                correction = imbalance*change*F(center-k, center-1)**2
                assert hits == 1-(1-p)**k+correction
                trials += 1
    print("Exact subset checks", trials)


def adverse(p, lift, center):
    """Show feasibility and evaluate the best possible prefix in the correlated law."""
    alpha = D(TOP)/TOTAL
    delta = TOP*p*(lift-1)
    tilt = shifts(TOTAL, center, delta)
    factors = []
    for h, shift in enumerate(tilt, 1):
        mass = comb(TOTAL, h)*p**h*(1-p)**(TOTAL-h)
        variance = h*alpha*(1-alpha)*(TOTAL-h)/(TOTAL-1)
        slope = shift/(mass*variance)
        factors.append(min(1-h*alpha*slope, 1+h*(1-alpha)*slope))
    assert min(factors) > 0 and abs(sum(tilt)-delta) < D("1e-52")
    print("High expected excess, minimum multiplier by count", delta, *map(float, factors))

    def best(k):
        j = min(k, TOP)
        imbalance = D(j)/TOP-D(k-j)/(TOTAL-TOP)
        return 1-(1-p)**k+imbalance*delta*((D(center)-k)/(center-1))**2

    for n in (center-1, center):
        added = D(0)
        for w, k in weights(n):
            assert TOP < k < TOTAL
            correction = D(0)
            for h, shift in enumerate(tilt, 1):
                # Condition on missing the list. Then all marks are in the lower tier.
                variance = h*alpha*(1-alpha)*(TOTAL-h)/(TOTAL-1)
                empty = D(comb(TOTAL-k, h))/comb(TOTAL, h)
                correction += empty*h*alpha*shift/variance
            assert abs(best(k)-(1-(1-p)**k)-correction) < D("1e-52")
            added += w*correction
        print("Adverse quota and extra delivery", n, added)
    return best


def independent_cdf(p, lift):
    upper = p*lift
    lower = p-TOP*(upper-p)/(TOTAL-TOP)
    assert 0 < lower <= p <= upper < 1

    def probability(k):
        first = min(k, TOP)
        return 1-(1-upper)**first*(1-lower)**(k-first)

    return probability


def required_lift(p, reference, ranked, debit, percent):
    """Find the first lift in millionths paying for a given total saving."""
    limit = reference*(100-percent)/100-86_400_000
    lo, hi = 1_400_000, audit.CAP
    assert ranked(lo) <= limit < ranked(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if ranked(mid) <= limit:
            lo = mid
        else:
            hi = mid
    cap = lo

    def law(ppm):
        return independent_cdf(p, 1+D(ppm)/10**6)

    lo, hi = 0, 4_000_000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if delivered(law(mid), cap, debit) >= audit.TARGET:
            hi = mid
        else:
            lo = mid
    # A change in retry grants could make a cheaper, smaller quota pass first.
    assert first_quota(law(lo), debit) > cap >= first_quota(law(hi), debit)
    print("Saving %, affordable jobs, least extra ppm", percent, cap, hi)


def run(path, ranks):
    small_check()
    cheap, ranked = costs(path, ranks)
    bits = 46+D(WINDOWS).ln()/D(2).ln()
    p = D("1.781072417990198")*bits/333192839
    debit = D(".0030142203")+D(256)/((WINDOWS << 22)-1)
    print("Bits, p, total expected, fixed debit", bits, p, TOTAL*p, debit)
    base = first_quota(lambda k: 1-(1-p)**k, debit)
    assert base == audit.quota(WINDOWS, 0)[0]
    reference = cheap(base)
    print("Base jobs, grants, T4-years", base, check.retry_count(base), reference/audit.YEAR_MS)
    for lift in map(D, ("1.005648", "1.02949", "1.04570", "1.10")):
        print("Lift", lift)
        jobs = first_quota(independent_cdf(p, lift), debit)
        paid = ranked(jobs)+86_400_000
        assert paid >= cheap(jobs)
        print("Independent jobs saved, percent, retry grants, cheapest and ranked T4-years, "
              "order penalty, net years saved, %, speedup", base-jobs,
              float(100*(1-D(jobs)/base)), check.retry_count(jobs),
              *(float(t/audit.YEAR_MS) for t in (cheap(jobs), paid, paid-cheap(jobs), reference-paid)),
              float(100*(1-paid/reference)), float(reference/paid))
        worst = first_quota(adverse(p, lift, base), debit)
        assert worst == base
    for percent in (1, 5):
        required_lift(p, reference, ranked, debit, percent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all price and probability checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("ranks", type=Path, nargs=2)
    args = parser.parse_args()
    with localcontext(prec=64):
        run(args.live, args.ranks)
