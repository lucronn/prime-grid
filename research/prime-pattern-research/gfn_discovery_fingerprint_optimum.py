"""Choose a nominal depth from the incumbent cutoff through 83 bits.

Keep all 15 full 42-bit block deadlines and rank 3,418,894 for the partial
block. Use the simultaneous supply event from gfn_discovery_fingerprint_depth.
Only the two endpoint bills use exact sums. Interior bills are upper bounds.
"""

from argparse import ArgumentParser
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from math import ceil

import gfn_discovery_fingerprint_depth as depth
from gfn_discovery_parity_tariff import EARLY, MARGIN, YEAR
from gfn_discovery_resident_price import WINDOWS, blocks, prefix


LAST = depth.EXTENDED
OLD = depth.SCHEDULES[1, WINDOWS]
NEW = depth.SCHEDULES[1, LAST]
DAY_SECONDS = 86_400
BITS = blocks.depth.depth
# Every admitted power has >=332192807 bits before division by 2W, W<2^381.
# The observed upper height is 332825253 bits and v2(d) <= 9.
MIXED, PLAIN = blocks.RATES
MIN_MS = MIXED*332_192_424+(PLAIN-MIXED)*((9 << 21)-1)
MAX_MS = MIXED*332_825_253


def windows():
    yield WINDOWS
    # Exact ceil of the 16th root, with a direct integer bracket.
    for j in range(82*16+4, 83*16+1):
        power = 1 << (j-44*16)
        w = ceil(D(power)**(D(1)/16))
        assert (w-1)**16 < power <= w**16
        yield w


def job_floor(target, bits):
    """Necessary jobs J(b) from gfn_discovery_depth_floor.md, at this target."""
    recovery = blocks.RECOVERY
    grid = blocks.depth.GRID
    mean = recovery.pool.ONE*grid.INFLATION
    p = 1-(-mean).exp()
    first = recovery.INTERVALS*mean**3/6*sum(p**i for i in range(recovery.ATTEMPTS))
    # All nonnegative delivery weights together are at most 1-first.
    # Even with full supply and no later loss, -log(1-cb) <= cb/(1-cb).
    c = D("5.345470278820122e-9")
    debit = D(".0030142203")
    assert c >= grid.PROBABILITY and debit <= grid.DEBIT
    hazard = -(1-(target+debit)/(1-first)).ln()
    return hazard*(1/(c*bits)-1)


def quota(w, target, density=D(1)):
    """Check the complete recovery score at the crossing and its predecessor."""
    if density not in depth.PREFIXES:
        raise ValueError("Expected one of the three calibrated yield multipliers")
    if w in (WINDOWS, LAST):
        jobs = depth.SCHEDULES[density, w][0]
        score, grants = depth.delivery(jobs, density, w)
        assert depth.delivery(jobs-1, density, w)[0] < target <= score
        return jobs, grants, score

    # Only the marginal probability and the unscreened tail debit vary with
    # the cutoff. Use the same recovery routine with the physical depth.
    assert WINDOWS < w < LAST
    grid = blocks.depth.GRID
    recovery = blocks.RECOVERY
    p = grid.PROBABILITY*density*BITS(w)

    def evaluate(n):
        fill = 1-blocks.loss(n)/n
        grants = recovery.capacities(n, recovery.MASS)[0]+5000
        gross = fill*(1-(1-p)**n)
        score, _ = recovery.delivery(n, p, fill, gross, recovery.MASS,
                                     (grants, grants), grid.INFLATION)
        return score-grid.DEBIT-D(3)/((w << 22)-1), grants

    # The lower bound's gap varies with yield and the number of recovery
    # blocks. Search upward to the first crossing within the inventory.
    first = ceil(job_floor(target, density*BITS(w)))
    assert evaluate(first-1)[0] < target
    for jobs in range(first, depth.prefix.SIZE42+1):
        score, grants = evaluate(jobs)
        if score >= target:
            return jobs, grants, score
    raise ValueError("No quota within the 42-bit inventory reaches the delivery target")


def power_bounds(n):
    """Upper bound using only phase sums from the two verified endpoints."""
    assert NEW[0] <= n <= OLD[0]
    distance = OLD[0]-NEW[0]
    added = n-NEW[0]
    removed = OLD[0]-n
    # The repeated ceiling adds one fixed final-block peak per job.
    repeated = blocks.amount((added*OLD[2]+removed*NEW[2])//distance, n)
    assert (OLD[2]-NEW[2]) % distance == 0
    # The last block takes the costliest n-1,500,000 keys through the same
    # rank, disjoint from earlier blocks. Adding jobs extends a sorted suffix.
    lower = blocks.amount(NEW[3], NEW[0])
    upper = blocks.amount(OLD[3], OLD[0])
    assert MIN_MS*distance <= upper-lower <= MAX_MS*distance
    distinct = min(lower+MAX_MS*added, upper-MIN_MS*removed)
    assert distinct <= repeated
    return repeated, distinct


def charges(n, grants, work, slowdown=D(1)):
    case = blocks.depth.budget(D(1), n, grants, EARLY, prefix.FEES)
    return blocks.bill(case, work, prefix.STEPS, extra=True, slowdown=slowdown)


def plans():
    assert OLD[1] == NEW[1] == 3_418_894 and NEW[0] > 1_500_000
    assert 0 < PLAIN <= MIXED and MIN_MS <= MAX_MS
    limits = prefix.limits(OLD[0])
    assert len(limits) == 16 and limits[-1][1] == OLD[1]
    assert OLD[1]-limits[-2][1] >= limits[-1][0]
    # The extended .48 floor covers exactly the old sampled ranks.
    used = 0
    for count, rank in limits:
        used += count
        assert 12*rank >= 25*(used+blocks.MARGIN)
    target = blocks.delivery(OLD[0], D(1), WINDOWS)[0]
    result = []
    for w in windows():
        jobs, grants, score = quota(w, target)
        work = power_bounds(jobs)
        pilot, full = charges(jobs, grants, work)
        assert full > pilot
        # One prior sign-sample day and one extra day beyond the old sample.
        samples = D(DAY_SECONDS)*(1+((w << 22) > depth.LOW))/YEAR
        slow = max(charges(jobs, grants, work, D("1.05")))
        result.append(depth.Plan("depth", w, jobs, grants, score, full+samples, slow+samples))
    assert result[-1].windows == LAST
    assert round(result[0].costs(depth.RATE, depth.SETUP, True)[0], 6) == D("95750.485438")
    assert round(result[-1].costs(depth.RATE/2, depth.SETUP, True)[0], 6) == D("94713.599445")
    return result, target


def regret(menu, target, setup):
    """Bound the gap to any supported integer cutoff under this fixed policy.

    Use the chord of the two non-screen costs in 1/b, plus the exact raw
    screen cost and continuous batch setup. Test the grid's actual upper
    bills directly against the chord. Bound all feasible bills below it.
    """
    left, right = menu[0], menu[-1]
    b0, b1 = BITS(left.windows), BITS(right.windows)
    assert b1 == 83 and left.jobs == OLD[0] and right.jobs == NEW[0]
    for point in (left, right):
        gap = point.jobs-job_floor(target, BITS(point.windows))
        assert D("4.82") < gap < D("4.96")

    # J and the interpolated count are both affine in 1/b. Thus a feasible
    # count is short of the latter by <4.96 jobs anywhere on the interval.
    # The distinct expense is concave (decreasing increments). The exact
    # unrounded retry count is affine plus sqrt(affine), see retry_counts
    # in gfn_aligned_octet_frontier.py. Its chord loses at most one grant
    # on rounding. For counts below NEW[0], charge the maximum marginal.
    fixed = charges(0, 0, (D(0), D(0)))[1]
    grant = charges(0, 1, (D(0), D(0)))[1]-fixed
    job = charges(1, 0, (MAX_MS, MAX_MS))[1]-fixed
    pool = blocks.RECOVERY.pool
    p = 1-(-pool.ONE).exp()
    z = -pool.RISK.ln()
    # At n >= NEW[0]-5, drop the positive constant inside the square root.
    slope = (318*p+318*z*p/(2*z*p*318*(NEW[0]-5)).sqrt())/(1-p)
    assert 0 < slope < 2 and 0 < grant and 0 < job
    below = 5*(job+2*grant)+grant+D(DAY_SECONDS)/YEAR
    assert below < D(".30")

    scale = (left.base-right.base)/(1/b0-1/b1)
    excess = []
    previous = b0
    for row in menu:
        b = BITS(row.windows)
        assert 0 <= b-previous <= D(".06250000001")
        excess.append(row.base-left.base-scale*(1/b-1/b0))
        previous = b
    # At an interior minimum, the setup + screen derivative is scale/b².
    # Within half a grid step it increases by at most 2^step. At a boundary
    # we can take that endpoint exactly. Batch rounding costs < setup/YEAR.
    step = D(".03125000001")
    curvature = scale*(2/b0**3+D(2).ln()*D(2)**step/b0**2)
    discretization = curvature*step**2/2
    assert discretization < D(".410") and max(excess) < D(".55")
    return below+max(excess)+discretization+setup/YEAR


def report(menu, setup, rates):
    # Find the thresholds both separately and at one common cutoff.
    def milliseconds(limit):
        return (limit*1000).quantize(D("1e-9"), rounding=ROUND_FLOOR)

    savings = tuple(map(D, ("0", ".005", ".01")))
    limits = {saving: {} for saving in savings}
    for index, factor in enumerate((D(1), MARGIN)):
        old = menu[0].costs(depth.RATE, depth.SETUP, True)[index]
        print("Timed margin, previous cost", MARGIN**2*factor, round(old, 6))
        for rate in rates:
            price, w, n, grants = min((row.costs(rate, setup, True)[index], row.windows,
                                      row.jobs, row.grants) for row in menu)
            print("Rate ms, depth, windows, jobs, grants, cost ceiling, saved %", rate*1000,
                  round(BITS(w), 9), w, n, grants, round(price, 6), round(100*(1-price/old), 6))
        for saving in savings:
            target = old*(1-saving)
            choices = []
            for row in menu:
                late = row.windows-EARLY
                fixed = row.base+(((late+63)//64)*setup+DAY_SECONDS)/YEAR
                limit = (target-fixed)*YEAR/(late*MARGIN**2*factor)
                prior = limits[saving].get(row.windows, limit)
                limits[saving][row.windows] = min(prior, limit)
                if limit > 0:
                    assert abs(row.costs(limit, setup, True)[index]-target) < D("1e-45")
                    choices.append((limit, row.windows))
            if choices:
                limit, w = max(choices)
                print("Savings %, sufficient raw ms/window, depth", 100*saving,
                      milliseconds(limit), round(BITS(w), 9))
            else:
                print("No positive rate at savings %", 100*saving)
    for saving, panel in limits.items():
        limit, w = max((x, w) for w, x in panel.items())
        if limit > 0:
            print("Common depth for both margins, savings %, sufficient raw ms/window",
                  round(BITS(w), 9), 100*saving, milliseconds(limit))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--rate", action="append", type=D, help="Raw seconds per late window")
    cli.add_argument("--extra-setup", type=D, default=D(0), help="Extra seconds per 64 late windows")
    args = cli.parse_args()
    rates = args.rate or (depth.RATE, depth.RATE*3/4, depth.RATE/2)
    if any(not rate.is_finite() or rate <= 0 for rate in rates):
        cli.error("Expected positive finite rates")
    if not args.extra_setup.is_finite() or args.extra_setup < 0:
        cli.error("Expected finite nonnegative extra setup")
    setup = depth.SETUP+args.extra_setup
    menu, target = plans()
    print("Nominal 1/16-bit grid, target, setup per batch", len(menu), round(target, 18), setup)
    print("Regret bound for the fixed rank in T4-years", ceil(regret(menu, target, setup)*10**6)/10**6)
    report(menu, setup, rates)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable model and tariff checks")
    with localcontext() as context:
        context.prec = 60
        main()
