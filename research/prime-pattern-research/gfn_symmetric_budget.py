"""Conditional 79-bit supply, discovery odds and proof budget on the smooth GFN grid."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import prod
from random import Random

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_doubled_screen as screen
import gfn_height_gain as height
import gfn_prefix_recovery as recovery
import gfn_prime_dependence as models
import gfn_survival_product as units
import gfn_symmetric_carry as carry
import gfn_symmetric_grid as grid
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR, archived_rates
from gfn_private_prefix import screen_terms
from structure import primes_through


COUNTS = (*range(500_000, 3_500_001, 500_000), 3_800_000)
ALPHA = D(".46")
VARIANCE = D(2)
MIXED = D(".005390360982187437")
PLAIN = D(".005554901164078655")
BOUNDARY = 683*D(".019006243")+684*D(".004154600")
TAIL = D(256)/((1 << 55)-1)
JOINT = D("101044.622457"), D("102046.501290")


@dataclass(frozen=True)
class Supply:
    counts: tuple = COUNTS
    alpha: D = ALPHA
    variance: D = VARIANCE
    threshold: D = D(".522")
    proposals: int = 262144


FULL = Supply()


def harmonic_positions(seed, proposals):
    """Sample the 40-to-79-bit harmonic measure and bound its total mass."""
    rng = Random(seed)
    positions = []
    for _ in range(proposals):
        base = 1 << rng.randrange(16, 55)
        k = rng.randrange(base, 2*base)
        if rng.randrange(k) < base and fmpz((k << 24)+1).is_prime():
            positions.append(k)
    upper = units.interval(len(positions), proposals)[1]
    print("Position digest, upper", grid.digest(positions), upper)
    return positions, upper


def sign_checks(live, *, fresh, position_seed=20261222002, supply=FULL):
    proposals = supply.proposals if fresh else units.DRAWS
    samples = 16 if fresh else 32
    positions, upper = harmonic_positions(position_seed if fresh else 20261221478, proposals)
    if not fresh:
        assert grid.digest(positions) == "03899625e749cbeb4534be897b8c4f671023fdadb6c3dd2f1fce17d4587a108f"
        assert upper == D(".038046")
    floor = (-supply.threshold*39*upper-D(1)/(2*((1 << 16)-1))).exp()
    risk = units.RISK/2+len(supply.counts)*D(-26).exp()
    print("Draws, prime hits, survival floor, risk", proposals, len(positions), float(floor), float(risk))
    assert floor > supply.alpha and risk < units.RISK
    ranks = np.random.default_rng(position_seed+1 if fresh else 20261222001)
    checksum = sha256()
    target = int(8000*supply.threshold)
    assert target == 8000*supply.threshold and target >= 4000 and 8000 % samples == 0
    for c in supply.counts:
        idx = ranks.integers(0, c, (len(positions), samples), dtype="<u4")
        checksum.update(idx.tobytes())
        sums = []
        for k, row in zip(positions, live[idx].tolist(), strict=True):
            q, sign = (k << 24)+1, 1-2*(k & 1)
            if fresh:
                sums.append(sum(mp.jacobi(d, q) == sign for d in row))
            else:
                sums.append(sum(mp.jacobi(q, d) == sign for d in row))
        # Sum x - x^2 with a common denominator of 8000^2.
        first = sum(sums)
        second = sum(v*v for v in sums)
        scale = 8000//samples
        bound = sum((target-scale*v)*(8000-target+scale*v) for v in sums)
        print("Prefix, endpoint D, first, second, log lower", c, live[c-1],
              first, second, bound/8000**2)
        assert bound >= 26*8000**2
    print("Prefix rank digest", checksum.hexdigest())


def covariance():
    # For each minor gcd g charge (g-1)/(k-1)^2 even at composite positions.
    stop = (1 << 16)-2
    small = D(0)
    for g in range(2, 17):
        high = int(mp.iroot(grid.HIGH//5, g)[0])
        low = int(mp.iroot(grid.LOW//5, g)[0])
        neighbors = units.totient(g)*((high-low+5)//3)-1
        small += D(neighbors*(g-1))/(stop-g+1)

    def count(primes, bound):
        if not primes:
            return 1
        term = primes[0]
        total = 0
        while term <= bound:
            total += count(primes[1:], bound//term)
            term *= primes[0]
        return total

    support = primes_through(37)[2:]
    assert prod(support[:-1]) <= grid.HIGH < prod(support)
    sizes = [count(support[1:i], grid.HIGH//5) for i in range(2, len(support))]
    large = D(max(sizes)*255)/(stop-255)
    assert small+large < D(".884")
    print("Support ceilings, small and large rows", sizes, float(small), float(large))


def screen_price(base, overhead, *, batches=6, axes=3782):
    direct, density = screen_terms()
    factor = max(D(1), D(axes**2)/screen.lookup.PAIRS)
    passes = D(3686)/screen.SAMPLES+(-screen.SAMPLING_RISK.ln()/(2*screen.SAMPLES)).sqrt()
    calls = 126+passes*(base+batches*110-18)+factor*direct
    old_unit = 4*D(str(screen.BAND))*screen.AXES/(1 << 38)
    early = D("1.05")*(screen.FIRST-256)*overhead
    high = (screen.STOP-screen.FIRST)*(D(".25")*overhead+D(".8")*density*calls/screen.bounded.BASE)
    return old_unit*(early+high)/YEAR


def controls():
    # Worst slice prices 40 - gap and quota 4 with targets 1, 2, 3.
    cases = trims = 0
    gaps = [12, 8, 4, 0]
    targets = [1, 2, 3]
    cap = 4*40-4*sum(targets)
    for flags in product((0, 1), repeat=8):
        selected = [gaps[i//2] for i, live in enumerate(flags) if live][:4]
        counts = [sum(flags[:i]) for i in (2, 4, 6)]
        deficit = [max(0, t-c) for t, c in zip(targets, counts, strict=True)]
        while sum(40-w for w in selected) > cap:
            selected.pop()
            trims += 1
        loss = 4-len(selected)
        assert loss <= max(0, 4-sum(flags))+1+4*sum(deficit)/28
        assert sum(selected) >= 4*(sum(targets)-sum(deficit)-3*loss)
        cases += 1
    assert trims
    print("Small lists and trims", cases, trims)

    # Carry the same list across two rate changes, with and without missing jobs.
    cases = failures = 0
    for mixed, new in ((D(".006"), D(94)), (D(".0049"), D(125))):
        for occupied in range(7):
            for widths in combinations_with_replacement((10, 12, 20, 30, 40), occupied):
                cap = 100*occupied-sum(widths)*MIXED
                actual = occupied*new-sum(widths)*mixed
                new_cap = 6*new-transferred_discount(6, D(100), cap, new, mixed)
                assert actual <= new_cap+D("1e-48")
                failures += actual > 6*new-(600-cap)*mixed/MIXED+D("1e-48")
                cases += 1
    assert (cases, failures) == (924, 252)
    print("Transfer cases and failures of the single mixed-step ratio", cases, failures)


def cycle(n, rate, widths, primary, supply=FULL):
    mean = supply.alpha*supply.counts[-1]
    lost = 1+order.hinge(n, mean, supply.variance)
    price_gap = width = D(0)
    cheapest = primary-MIXED*widths[0]
    for c, a, b in zip(supply.counts[:-1], widths[:-1], widths[1:], strict=True):
        target = min(n, int(supply.alpha*c))
        short = order.hinge(target, supply.alpha*c, supply.variance)
        lost += short*(a-b)*MIXED/cheapest
        price_gap += target*(a-b)
        width += (target-short)*(a-b)
    gap = n*widths[-1]+price_gap
    cap = n*primary-gap*MIXED
    width += n*widths[-1]-lost*widths[0]
    assert 0 < width <= gap <= n*height.SPAN
    p = models.prime_rate(rate)
    miss = (1-p)**n
    maximum = n*height.SPAN
    gain = (1-(-p*maximum/(height.HEIGHT*(1-p))).exp())*width/maximum
    fill = 1-lost/n
    gross = (1-miss)*fill+miss*gain
    caps = recovery.capacities(n, recovery.PAIRED)
    delivered, _ = recovery.delivery(n, p, fill, gross, recovery.PAIRED, caps)
    score = delivered-recovery.RESIDUAL-TAIL-D("1e-19")
    return score, cap, caps, lost, width, fill, gross


def transferred_discount(n, primary, cap, revised, mixed):
    """A missing job and a shorter job can change in price by different ratios."""
    return (n*primary-cap)*min(revised/primary, mixed/MIXED)


def quote(widths, price, rate, reference, fees, *, supply=FULL, include_matched=False):
    initial, retry, _, _, original, _, terminal = fees
    primary = initial-original+MIXED*carry.MIXED+PLAIN*carry.PLAIN+318*BOUNDARY

    @cache
    def offer(n):
        return cycle(n, rate, widths, primary, supply)

    n = 1_654_000 if rate == 1 else 1_671_000
    p = models.prime_rate(rate)
    for _ in range(4):
        step = (FLOOR-offer(n)[0])/(p*(1-p)**n)
        n += int(step.to_integral_value(rounding="ROUND_CEILING"))
    previous = offer(n-1)[0]
    score, cap, (retries, slow), lost, width, fill, gross = offer(n)
    assert previous < FLOOR <= score
    assert 9*n <= recovery.slow_limit(n)
    with redirect_stdout(None):
        old_mixed, old_plain = archived_rates()["paired"]
    refund = 3*terminal*(retries-recovery.TERMINAL)+carry.SPAN*(old_plain-old_mixed)*(retries-slow)
    repeats = retries*(retry+D("1.05")*BOUNDARY)-D("1.05")*refund
    # Allow three new terminal copies even on each of the extra wide paths.
    fixed = 7200+100*YEAR+41*(3_045_904+3*terminal)+164*carry.window_price(terminal)
    years = price+(cap+repeats+fixed)/YEAR
    saved = reference-years
    print("Rate, jobs and caps", rate, n, retries, slow)
    print("Before, score, gross, lost, width, fill",
          *(round(x, 13) for x in (previous, score, gross, lost, width, fill)))
    print("Primary max, initial, retries and fixed years",
          *(round(x, 8) for x in (primary, cap/YEAR, repeats/YEAR, fixed/YEAR)))
    print("Total, saved, %, speedup, primary margin %, screen margin %, 100 ms per export",
          *(round(x, 9) for x in (years, saved, 100*saved/reference, reference/years,
                                 100*saved*YEAR/cap, 100*saved/price,
                                 years+(318*n+D("1.05")*retries)*684/(10*YEAR))))
    # Replace every charged step at the more recent phase peaks.
    mixed, plain = D(".0062248931"), D(".0061468673")
    updated = 683*D(".023203218")+684*D(".004154600")
    intervals = 318*n+D("1.05")*retries
    budget = n*(initial-original+carry.MIXED*mixed+carry.PLAIN*plain)
    budget += repeats-D("1.05")*retries*BOUNDARY+intervals*updated+fixed
    budget += D("1.05")*carry.SPAN*((mixed-old_mixed)*(retries-slow)+(mixed-old_plain)*slow)
    matched = price+budget/YEAR
    peak_job = initial-original+carry.MIXED*mixed+carry.PLAIN*plain+318*updated
    discount = transferred_discount(n, primary, cap, peak_job, mixed)/YEAR
    print("Matched peaks, full width and fixed-list ceilings", round(matched, 8), round(matched-discount, 8))
    if include_matched:
        return years, matched, n, retries
    return years


def evaluate(endpoints):
    widths = [carry.MIXED-order.length(int(x)) for x in endpoints]
    assert len(widths) == len(COUNTS) and all(a > b for a, b in zip(widths, widths[1:]))
    assert widths[-1] >= 0
    print("Minimum gaps by slice", widths)
    price = screen_price(31977, D(7564)/screen.AXES)
    stress = screen_price(31977, D(3782**2)/screen.lookup.PAIRS)
    print("Projected screen at axis and pair ratios", round(price, 9), round(stress, 9))
    fees = carry.prices()
    for rate, reference in zip((D(1), D(".99")), JOINT, strict=True):
        years = quote(widths, price, rate, reference, fees)
        print("Pair traffic total and passing gates", round(years-price+stress, 8),
              years < reference, years-price+stress < reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all inventory, charge and probability checks")
    with localcontext() as context:
        context.prec = 60
        controls()
        covariance()
        table = grid.program()
        live = grid.census(*table, grid.primitive(table[0]))
        sign_checks(live, fresh=False)
        sign_checks(live, fresh=True)
        evaluate(live[np.asarray(COUNTS)-1])
