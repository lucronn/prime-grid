"""Matched search and proof costs for the earlier 2^23 family, with current prices."""
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, product
from math import ceil
from flint import ctx

import gfn_discovery_rotated_price as old
import gfn_family_intervals as current
from gfn_discovery_joint_coverage import full
from gfn_discovery_survival import DUMMY
from gfn_family_distinct import RATE, TARIFF
from gfn_family_ordinal_price import CONTROLS

exact, final, shared = old.exact, old.final, old.shared
recovery = final.RECOVERY
INFLATION = old.blocks.depth.GRID.INFLATION
GRID = current.menu.grid
S = exact.SPAN
L = exact.carry.L
YEAR = F(old.YEAR_MS)
RAW_M, RAW_P = map(F, old.blocks.RATES)
K_M, K_P = map(F, old.blocks.K_RATES)
M, P = current.coverage.M, current.coverage.P
DRAW, EXPORT = current.boundary(5)
MAXIMUM = exact.carry.HEIGHT-2
LAST = MAXIMUM-317*S
TAIL_DRAWS = ceil(F(LAST, old.PLAIN))
SINGLE = current.plain_cap(S)
DOUBLE = max(exact.PLAIN.loaded+current.plain_cap(LAST),
             2*current.plain_cap((S+old.PLAIN+1)//2))


def geometry():
    assert (S, L, M, P) == (2**20, 2**23, 1_047_024, 1_048_234)
    assert MAXIMUM == exact.carry.MIXED+exact.carry.PLAIN == 333_192_837
    assert SINGLE == exact.TAIL and DOUBLE < 2*SINGLE
    assert TAIL_DRAWS == 517 and exact.MIXED.loaded < SINGLE
    assert exact.REFERENCE[2:] == (F(current.DRAW), F(current.EXPORT))
    assert RAW_M > RAW_P > K_M > K_P > RATE
    for r in range(1, old.PLAIN+1):
        split = tuple(current.lengths(S+r, old.PLAIN))
        assert len(split) == 2 and max(split) <= (S+old.PLAIN+1)//2
        assert sum(full(t, old.PLAIN) for t in split) >= P
        assert sum(ceil(F(t, old.PLAIN)) for t in split) <= 684
    lower = 332_192_807-2-369
    for shift, length in product(range(4, 11), (lower, 317*S-1, 317*S,
                                317*S+1, 317*S+old.PLAIN, 317*S+old.PLAIN+1, MAXIMUM)):
        j = length//S-316
        h = 309-8*(shift-1)+j
        at = touches = draws = mixed = plain = exits = 0
        prefix = length-shift*L+1
        parts = tuple(current.lengths(length, old.PLAIN))
        for size in parts:
            width = old.MIXED if at < prefix else old.PLAIN
            touches += int(at < prefix)
            draws += (size-1)//width+1
            if at+size <= prefix:
                mixed += full(size, width)
                exits += 1
            else:
                if at >= prefix:
                    plain += full(size, width)
                exits += (size-1)//width+1+int(at < prefix)
            at += size
        assert len(parts) <= 317+j and at == length and touches == h
        assert mixed >= (h-1)*M and plain >= (316-h+j)*P
        assert draws <= 662*h+683*(317-h)+TAIL_DRAWS*j
        assert exits <= h-1+663+683*(317-h)+TAIL_DRAWS*j
    print("Tail steps, draws, single and double verifier ns", LAST, TAIL_DRAWS, SINGLE, DOUBLE)


@cache
def probabilities(cap, scale):
    caps, previous = final.checkpoints(cap)
    risk = D(1)
    rows = []
    for k, _, _ in previous:
        new = recovery.pressure(k, recovery.PAIRED, caps, scale)[0]
        assert 0 <= new <= risk
        rows.append((k, risk-new))
        risk = new
    assert len(rows) == 13
    if scale == 1:
        assert rows == [(k, w) for k, w, _ in previous]
    return caps, rows


def score(cap, rates, density, offset, counts, widths, *, band, scale=INFLATION):
    """Same balanced sign bound, with both grids' incident ceilings matched."""
    targets, deficit, missing = shared.allocation(cap, rates, offset, counts, widths)
    costs, rows = probabilities(cap, scale)
    p = final.campaign.budget.models.prime_rate(density)
    assert p*D(".13").exp()*cap < 1
    debit = shared.fixed_debit()+band.prior.sample_risk+band.reviews*old.fifth.REVIEW
    value = -debit
    for k, weight in rows:
        total = (final.width(k, targets, widths)-deficit)/final.HEIGHT+band.lower(k)
        assert 0 < total < k*DUMMY
        hit = 1-(1-p*(total/k).exp())**k
        value += weight*(hit-p*DUMMY.exp()*missing)
    return value, targets, costs, deficit, missing


def check_delivery(plan, slow, model, widths, reference):
    """Sum prefix lengths by width differences, and pressure by lost exposure."""
    expected, targets, caps, deficit, missing = reference
    assert caps == (plan.retries, slow) and final.HEIGHT == 333_192_839
    p = D("1.781072417990198")*79*plan.density/333_192_839
    debit = shared.fixed_debit()+model.prior.sample_risk+model.reviews*old.fifth.REVIEW
    hits = []
    for gap in recovery.GAPS:
        k = plan.jobs-gap
        width = k*widths[-1]+sum((a-b)*min(k,t) for (a,b),t in
                                  zip(pairwise(widths), targets[:-1], strict=True))
        assert width == final.width(k, targets, widths)
        total = (width-deficit)/333_192_839+model.lower(k)
        hits.append(1-(1-p*(total/k).exp())**k-p*D(".07").exp()*missing)
    hits.append(D(0))
    for scale, target in ((D(1), expected), (INFLATION, plan.score)):
        result = hits[0]-debit
        for gap, (a,b) in zip(recovery.GAPS, pairwise(hits), strict=True):
            risk = recovery.pressure(plan.jobs-gap, recovery.PAIRED, caps, scale)[0]
            result -= risk*(a-b)
        assert abs(result-target) < D("1e-45")


def choose(density, target, panel, index, model):
    bill, groups, (counts, widths, rates), *_ = panel
    center = round(D(1_562_271)/density)
    assert center < counts[-1]*rates[-1]
    control = shared.Campaign(density, center, center, 0, target, 0, 3*center, 9*center, bill)
    ref = shared.Reference(density, target, center, 0, 0, 0, D(0))
    chosen, below, best, _ = shared.crossing(ref, rates, control, groups, counts, widths,
                                             radius=1024, band=model, scorer=score)
    plan, offset, _, missing, slow, _ = chosen
    assert below < target <= plan.score <= best
    # At the first local crossing, maximize the width among all passing
    # offsets. The old selector uses the same ranking at this fixed quota.
    passing = []
    for tick in range(-8, 9):
        value, targets, *_ = score(plan.jobs, rates, density, D(tick)/4, counts, widths, band=model)
        if value >= target:
            passing.append(final.width(plan.jobs, targets, widths))
    assert plan.width == max(passing)
    args = plan.jobs, rates, density, offset, counts, widths
    reference = old.score(*args, band=model)
    assert score(*args, band=model, scale=D(1)) == reference
    check_delivery(plan, slow, model, widths, reference)
    assert plan.score <= reference[0] and index == int(density < 1)
    print("Density, jobs, grants, slow, width, blocks, offset, missing", density,
          plan.jobs, plan.retries, slow, plan.width, plan.high, offset, round(missing, 9))
    print("Best below, target, achieved", *(round(x, 18) for x in (below, target, plan.score)))
    return plan, slow


@dataclass(frozen=True)
class Vertex:
    retained: int
    blocks: int
    long: int
    slow: int
    fixed: F
    mixed: F
    plain: F

    @property
    def power(self):
        return self.mixed+self.plain

    @property
    def total(self):
        return self.fixed+self.power


def costs(plan, slow, other, mixed_rate, *, loose=False):
    """Start from the original vertex bills and correct the boundary and tail counts."""
    terms = product(exact.vertices(plan), (0, slow))
    for bill, ((n, mixed, plain, h), outside) in zip(exact.envelopes(plan, slow), terms, strict=True):
        blocks, remainder = divmod(plain-n*exact.carry.PLAIN, L)
        j = h-309*n+8*blocks
        assert not remainder and j in (0, n)
        retries = exact.PREMIUM*plan.retries
        # Integration is a maximum across measured fees and funded margins.
        # The fixed controller reserves all planned setup and terminal copies.
        charges = 1000*F(plan.jobs*old.grants.JOB+plan.retries*old.grants.RETRY+old.grants.TERMINAL)
        charges += (TARIFF[0]+1000)*(plan.jobs+retries)
        charges += 2*683*retries+current.RESTORE*retries
        checks = 1000*bill.constant
        draws, exports = bill.draws, bill.exports
        eligible_plain = 316*n-h
        if loose:
            charges += 318*n*current.RESTORE+2*n*(236+82*683+1)
        else:
            # A short last span can split the preceding pure span. The two
            # pieces still cover one full plain credit in the long class.
            checks -= F((2*exact.TAIL-SINGLE)*n-(DOUBLE-SINGLE)*j, 10**6)
            draws -= 683*n-TAIL_DRAWS*j
            exports -= 684*n-(TAIL_DRAWS+1)*j
            charges += current.RESTORE*(317*n+j)
            charges += 2*(h-n+663*n+683*(317*n-h)+TAIL_DRAWS*j)
            eligible_plain += j
        fixed = (checks+charges+draws*DRAW+exports*EXPORT)/YEAR+other
        fast = (h-n)*M
        pure = eligible_plain*P
        assert 0 <= fast <= mixed and 0 <= pure <= plain
        m = (mixed-fast+retries*S)*RAW_M+fast*mixed_rate
        p = (plain-pure)*RAW_P+pure*K_P
        yield Vertex(n, blocks, j, outside, fixed, m/YEAR, p/YEAR)


def direct(plan, slow, other, mixed_rate):
    """Independent full-quota charge in ms using the maximizing slopes."""
    n, blocks = plan.jobs, plan.high
    h = 309*n-8*blocks
    mixed_fee = F(exact.MIXED.loaded, 10**6)+662*DRAW+663*EXPORT
    plain_fee = F(exact.PLAIN.loaded, 10**6)+683*DRAW+684*EXPORT
    tail_fee = F(SINGLE, 10**6)+683*DRAW+684*EXPORT
    touch = mixed_fee-plain_fee+M*(mixed_rate-RAW_M)-P*(K_P-RAW_P)-2*682
    slope = L*(RAW_P-RAW_M)-8*touch
    extra = touch+F(DOUBLE-SINGLE, 10**6)+TAIL_DRAWS*(DRAW+EXPORT+2)
    extra += EXPORT+current.RESTORE+P*(K_P-RAW_P)
    assert slope > 0 and extra < 0 and tail_fee >= mixed_fee
    print("Slope per mixed touch, valuation block and long job (s)",
          *(round(float(x/1000), 6) for x in (touch, slope, extra)))
    original, repeat = exact.dispatch.verify_fees(plan, (exact.MIXED, exact.PLAIN))
    fee = plan.bill
    fixed = 1000*F(fee.fixed)+YEAR*(F(fee.screen)+other)+4000*86400
    fixed += 1000*F(fee.overhead-original-2*repeat)*n
    fixed += 1000*F(fee.retry-old.exact.dispatch.PREMIUM*repeat)*plan.retries
    fixed += (1000+TARIFF[0])*(n+exact.PREMIUM*plan.retries)
    fixed += 1000*(F(old.grants.JOB)*n+F(old.grants.RETRY)*plan.retries+F(old.grants.TERMINAL))
    fixed += n*tail_fee+h*mixed_fee+(316*n-h)*plain_fee+317*n*current.RESTORE
    fixed += 2*(h+662*n+683*(317*n-h))
    fixed += exact.PREMIUM*((plan.retries-slow)*mixed_fee+slow*tail_fee)
    fixed += exact.PREMIUM*plan.retries*(current.RESTORE+2*683)
    plain = n*(L-1)+blocks*L
    mixed = n*MAXIMUM-plan.width-plain
    work = (mixed+exact.PREMIUM*plan.retries*S)*RAW_M+plain*RAW_P
    work -= (h-n)*M*(RAW_M-mixed_rate)+(316*n-h)*P*(RAW_P-K_P)
    return (fixed+work)/YEAR


def legacy(index, panel):
    control, _ = old.baseline(D(1) if not index else D(".99"))
    target = old.blocks.delivery(control.jobs, control.density, old.WINDOWS)[0]
    with redirect_stdout(None):
        plan, _, _, _, bills, slow, other, _ = old.schedule(index, panel, target)
    result = []
    for bill, ((n, mixed, plain, h), _) in zip(
            bills, product(exact.vertices(plan), (0, slow)), strict=True):
        work = RAW_M*(mixed+S*exact.PREMIUM*plan.retries)+RAW_P*plain
        work -= (h-n)*M*(RAW_M-K_M)+(316*n-h)*P*(RAW_P-K_P)
        result.append(bill.seconds(0, 0, *exact.REFERENCE[2:])/exact.YEAR+work/YEAR)
    total = max(result)+other+old.overhead(plan)+old.outer_reserves(panel[3])[1]
    assert round(total, 6) == F(("94919.006346", "95853.875619")[index])
    print("Old fourth-power jobs and annualized price", plan.jobs, round(float(total), 6))


def compare(plan, slow, other, raw_screen):
    old_price = F(CONTROLS[plan.density])
    full = list(costs(plan, slow, other, RATE))
    worst = max(full, key=lambda row: row.total)
    assert worst.total == direct(plan, slow, other, RATE)
    assert (worst.retained, worst.blocks, worst.long, worst.slow) == (plan.jobs, plan.high, 0, slow)
    loose = max(row.total for row in costs(plan, slow, other, RATE, loose=True))
    fallback = max(row.total for row in costs(plan, slow, other, K_M))
    assert loose >= worst.total
    print("Vertices, mixed, plain, fixed, total, loose, K only", len(full),
          *(f"{float(x):.6f}" for x in (worst.mixed, worst.plain, worst.fixed, worst.total, loose, fallback)))
    print("Matched saved T4-years, %, speedup, savings vs nominal",
          f"{float(old_price-worst.total):.4f}", f"{float(100*(1-worst.total/old_price)):.6f}",
          f"{float(old_price/worst.total):.8f}", f"{float(F(CONTROLS[D(1)])-worst.total):.4f}")
    for allowance in (F(0), F(".01")):
        cost = max(row.total+allowance*row.power for row in full)
        print("Arithmetic overhead %, price, required screen saving %",
              float(100*allowance), f"{float(cost):.6f}", f"{float(100*(cost-old_price)/raw_screen):.6f}")
    tie = min((old_price-row.fixed)/row.power for row in full)
    assert max(row.fixed+tie*row.power for row in full) == old_price
    print("Uniform slowdown to tie %", f"{float(100*(tie-1)):.9f}")
    return worst


def main():
    geometry()
    with redirect_stdout(None):
        panel = old.archive_panel()
        plans, previous = GRID.plans()
    center, = (r for r in plans if r.windows == current.WINDOWS)
    models = []
    for index in range(2):
        legacy(index, panel)
        with redirect_stdout(None):
            offer = old.sign_offer(index, panel[-1])
            cap = old.grants.price.PLANS[index+2].jobs
            models.append(old.tangent(index, offer, cap, old.SURVIVAL, "balanced"))
    reserve = old.outer_reserves(panel[3])[1]
    other = F(panel[3]+7*final.DAY)+reserve
    raw_screen = 5*reserve
    print("Late screening with two reserves, T4-years", float(raw_screen))
    positions = old.extra.START+old.extra.LENGTH-(1 << 48)
    adverse = F(panel[4]-panel[3])*F(positions, old.extra.LENGTH)*F("1.25")
    print("Extra T4-years at the adverse screening ratio", float(adverse))
    print("Full mixed and plain, raw mixed and plain ms",
          *(f"{float(x):.12f}" for x in (RATE, K_P, RAW_M, RAW_P)))
    for density, baseline in current.PLANS.items():
        jobs, grants, target = GRID.quota(current.WINDOWS, previous, density)
        assert (jobs, grants, round(target, 15)) == (baseline.jobs, baseline.grants, baseline.score)
        demand = max(center.score, target, D(".500089126765061"))
        index = int(density < 1)
        plan, slow = choose(density, demand, panel, index, models[index])
        worst = compare(plan, slow, other, raw_screen)
        print("Adverse screen total", f"{float(worst.total+adverse):.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all price and delivery checks")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        main()
