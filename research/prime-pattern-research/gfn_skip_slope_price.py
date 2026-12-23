"""Price raw T4 interval rates at inherited widths, including both phase orders."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json

import gfn_ring_interval_cost as cost
import gfn_skip_slope_timing as timing
import gfn_wave_dispatch as dispatch
from gfn_warp_checks import FULL, SECOND, SPAN, TAIL, YEAR, carry, inherited
from gfn_wave_shared import P


REFERENCE = tuple(map(F, cost.REFERENCE))
PREMIUM = F(dispatch.PREMIUM)
MIXED, PLAIN = inherited(True), inherited(False)
SERIAL = F("112704.968230"), F("113828.111210")


@dataclass(frozen=True)
class Bill:
    """A fixed choice of retained length, valuation, check counts and retries."""

    constant: F  # seconds, including all verifier arithmetic
    mixed: F
    plain: F
    draws: F
    exports: F

    def seconds(self, mixed, plain, draw, export):
        return self.constant + (self.mixed*mixed + self.plain*plain
                                + self.draws*draw + self.exports*export)/1000


def vertices(plan):
    """Extreme retained lengths, moved blocks and mixed checks at fixed fees."""
    cap = plan.jobs
    assert plan.low == 3*cap <= plan.high <= 9*cap
    assert 0 <= plan.width <= cap*(carry.MIXED-9*carry.L) < cap*P
    lengths = {0, cap}
    for numerator, step in ((cap*P-plan.width, P), (plan.high, 9)):
        quotient, remainder = divmod(numerator, step)
        lengths.add(quotient)
        if remainder:
            lengths.add(quotient+1)
    for jobs in sorted(lengths):
        width = max(0, plan.width-(cap-jobs)*P)
        for blocks in sorted({3*jobs, min(9*jobs, plan.high)}):
            mixed = jobs*carry.MIXED-width-blocks*carry.L
            plain = jobs*carry.PLAIN+blocks*carry.L
            assert mixed >= 0 and plain >= 0
            for count in sorted({309*jobs-8*blocks, 310*jobs-8*blocks}):
                yield jobs, mixed, plain, count


def envelopes(plan, slow):
    """Return seconds as affine functions of four transfer fees in milliseconds."""
    former, tail = map(F, dispatch.verify_fees(plan, (MIXED, PLAIN)))
    overhead = F(plan.bill.overhead)-former-2*tail
    retry = F(plan.bill.retry)-PREMIUM*tail
    fixed = F(plan.bill.fixed)+F(YEAR)*F(plan.bill.screen)+4*86400+retry*plan.retries
    assert overhead > 0 and retry >= dispatch.SETUP and 0 <= slow <= plan.retries
    assert max(MIXED.loaded, PLAIN.loaded) <= TAIL
    assert MIXED.exports <= PLAIN.exports == 684
    for jobs, mixed, plain, count in vertices(plan):
        for expensive in (0, slow):
            fast = PREMIUM*(plan.retries-expensive)
            slow_paid = PREMIUM*expensive
            mixed_checks = count+fast
            plain_checks = FULL*jobs-count
            tails = 2*jobs+slow_paid
            loaded = mixed_checks*MIXED.loaded+plain_checks*PLAIN.loaded+tails*TAIL
            exports = mixed_checks*MIXED.exports+(plain_checks+tails)*PLAIN.exports
            draws = exports-mixed_checks-plain_checks-tails
            yield Bill(fixed+jobs*overhead+loaded/SECOND, mixed+SPAN*fast,
                       plain+SPAN*slow_paid, draws, exports)


@cache
def campaigns():
    with localcontext() as context:
        context.prec = 60
        results = []
        for plan, expected in zip(cost._plans()[1], SERIAL, strict=True):
            (retries, slow), rows = dispatch.checkpoints(plan.jobs)
            assert retries == plan.retries and len(rows) == 13
            bills = tuple(envelopes(plan, slow))
            assert round(years(bills, REFERENCE), 6) == expected
            results.append(bills)
        return tuple(results)


def years(bills, fees):
    rates = tuple(map(F, fees))
    if len(rates) != 4 or min(rates[:2]) <= 0 or min(rates[2:]) < 0:
        raise ValueError("need positive step times and nonnegative boundary fees")
    return max(bill.seconds(*rates) for bill in bills)/F(YEAR)


def prices(*fees):
    return tuple(years(bills, fees) for bills in campaigns())


def bridge_limit(bills, fees, target):
    """Exact additional milliseconds per draw at which the price reaches target."""
    limit = min((target*F(YEAR)-bill.seconds(*fees))*1000/bill.draws for bill in bills)
    mixed, plain, draw, export = fees
    if limit >= 0:
        assert years(bills, (mixed, plain, draw+limit, export)) == target
    return limit


def show(label, values):
    print(label, *(f"{v:.9f}" for v in values))


def compare(rates):
    frozen = prices(*REFERENCE)
    matched = prices(*rates.original, rates.draw, rates.export)
    proposed = prices(*rates.revised, rates.draw+rates.bridge, rates.export)
    adverse = prices(*rates.adverse, rates.draw+rates.bridge, rates.export)
    target = tuple(map(min, frozen, matched))
    show("Matched", matched)
    show("Revised", proposed)
    show("Adverse", adverse)
    show("Bridge used ms", [rates.bridge])
    limits = [bridge_limit(bills, (*rates.revised, rates.draw, rates.export), t)
              for bills, t in zip(campaigns(), target, strict=True)]
    print("Break-even bridge ms", *(f"{v:.9f}" if v > 0 else "no feasible saving" for v in limits))
    for base, new in zip(frozen, proposed, strict=True):
        show("Saved T4-years, %, speedup", (base-new, 100*(base-new)/base, base/new))
    return all(v < t for v, t in zip(proposed, target, strict=True))


def scenarios():
    """Vary the allocation of a fixed 1% reduction on the scored interval."""
    x, y, draw, export = REFERENCE
    budget = (MIXED.width*x+PLAIN.width*y)/100
    frozen = prices(*REFERENCE)
    show("Frozen serial T4-years", frozen)
    for label, share in (("Mixed-heavy", F(99, 100)), ("Uniform", MIXED.width*x/(100*budget)),
                         ("Plain-heavy", F(1, 100))):
        m = x-share*budget/MIXED.width
        p = y-(1-share)*budget/PLAIN.width
        assert MIXED.width*m+PLAIN.width*p == 99*budget
        fees = m, p, draw, export
        new = prices(*fees)
        show(label+" rate reductions %", [100*(1-m/x), 100*(1-p/y)])
        show("Saved T4-years", [a-b for a, b in zip(frozen, new, strict=True)])
        limits = [bridge_limit(bills, fees, base)
                  for bills, base in zip(campaigns(), frozen, strict=True)]
        show("Bridge limit ms", limits)
        extra = prices(m, p, draw+30, export)
        show("Saved after 30 ms per draw", [a-b for a, b in zip(frozen, extra, strict=True)])
        assert all((a > b) == (label != "Plain-heavy") for a, b in zip(frozen, extra, strict=True))
    for index, label in enumerate(("mixed", "plain", "draw", "export")):
        changed = list(REFERENCE)
        changed[index] += F(1, 1000)
        more = prices(*changed)
        show("Local T4-years per extra ms, "+label,
             [1000*(b-a) for a, b in zip(frozen, more, strict=True)])


def archived():
    from mersenne_guarded_replay import RACE

    path = RACE/"cuda-gfn-ring-interval-one"/"72c9648fce724d76b2dc8927c99dda8e"/"report.json"
    data = path.read_bytes()
    assert sha256(data).hexdigest() == "eb869bbaa7d6d04967015afd721c535b3c3ed07cc33eadad542a70fbd46faec6"
    report = json.loads(data)
    run = timing.audit(report["trial"], legacy=True, trial_seconds=report["trial_seconds"])
    rates = timing.transfer(run)
    assert run.passed and rates.price_passed and rates.bridge == 0
    print("Archived shift-one split, single-input projection")
    assert compare(rates)


def paired_gate(readings, runs):
    """Check the two independent rate calculations before testing both tariffs."""
    import gfn_skip_interval_replay as baseline

    rates = timing.transfer(*readings)
    original, revised, adverse, draw, export = baseline.interval.price_rates(runs)
    bridge = max(max(run.bridge) for run in runs)
    exact = (*rates.original, *rates.revised, *rates.adverse, rates.draw, rates.export, rates.bridge)
    replayed = (*original, *revised, *adverse, draw, export, bridge)
    if any(abs(a-F(b)) > F("1e-45") for a, b in zip(exact, replayed, strict=True)):
        raise ValueError("independent rates disagree")
    if not rates.price_passed or not baseline.compare(runs) or not compare(rates):
        raise ValueError("campaign price failed to beat both targets")


def check_receipts(first, second, *, reader=None, root=False, wings=False):
    """Keep the original supervised receipt and pricing requirements on each shape."""
    import gfn_skip_interval_replay as baseline
    if reader is None:
        from gfn_skip_slope_replay import parser as reader

    raw, verified, receipts = [], [], []
    for point, attempt in (("one", first), ("four", second)):
        if not attempt:
            break
        run, receipt = baseline.replay(point, attempt, reader)
        if receipts:
            baseline.require_independent(receipts[0], receipt)
        receipts.append(receipt)
        folder = reader.RACE/("cuda-"+reader.configuration(point).name)/attempt
        data = (folder/"report.json").read_bytes()
        if sha256(data).hexdigest() != receipt["report_sha256"]:
            raise ValueError("report changed after supervised replay")
        report = json.loads(data)
        reading = timing.audit(report["trial"], root=root, wings=wings, trial_seconds=report["trial_seconds"])
        if reading.point != point or not reading.passed or not baseline.interval.evaluate(run):
            raise ValueError("timing or resource gate failed on "+point)
        raw.append(reading)
        verified.append(run)
        paired_gate([reading], [run])
    if len(raw) == 2:
        print("Pooled")
        paired_gate(raw, verified)
    print("Passing inputs", len(raw))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("one", nargs="?")
    cli.add_argument("--replication")
    args = cli.parse_args()
    if args.replication and (not args.one or args.replication == args.one):
        cli.error("replication requires two distinct receipt identifiers")
    with localcontext() as context:
        context.prec = 60
        if args.one:
            check_receipts(args.one, args.replication)
        else:
            scenarios()
            archived()
