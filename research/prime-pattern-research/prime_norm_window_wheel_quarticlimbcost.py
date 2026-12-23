"""Reprice the frozen shared scans offline from verified three-arm T4 limb trials."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import prime_norm_window_wheel_quarticcoalesce as queue
import prime_norm_window_wheel_quarticemit as carry
import prime_norm_window_wheel_quarticinnercost as inner
import prime_norm_window_wheel_quartict4 as t4
from prime_norm_window_wheel_quarticlimb import ARMS


MASK = (16, 7, 7)
ROUNDS = 18
# quarticlimbfields.check_fallback counts every TF18-eligible uncovered position.
FALLBACK = 40
PREP = D(60)
YEAR = queue.q.YEAR


def timings(report, visits, confirm=False, chain=False, emit=False, turn=False,
            shuffle=False, sixteen=False, triple=False, bridge=False, single=False, fold=False):
    """Pool the printed decimal times, checking each against the verified visits."""
    trial = t4.Trial(limb=True, confirm=confirm, chain=chain, emit=emit,
                     turn=turn, shuffle=shuffle, sixteen=sixteen, triple=triple,
                     bridge=bridge, single=single, fold=fold)
    assert trial.matches(report)
    rounds = 16 if trial.emit else (12 if chain else ROUNDS)
    length = trial.steps[-1]
    names = trial.arms
    expected = carry.arms(turn, shuffle, sixteen, triple, bridge, single, fold) if trial.emit else ARMS
    assert names == expected and len(visits) == rounds
    assert all(set(row) == set(range(len(names))) for row in visits)
    build = D(str(report["build_seconds"]))
    setup = []
    totals = {arm: D(0) for arm in names}
    seen = set()
    for line in report["trial"].splitlines():
        fields = line.split()
        if fields[0] == "SETUP":
            setup.append(D(fields[1]))
        if fields[0] == "TIME":
            index, arm, steps = map(int, fields[1:4])
            assert 0 <= index < rounds and 0 <= arm < len(names) and steps == length
            assert (index, arm) not in seen
            seen.add((index, arm))
            ms = D(fields[4])
            assert ms.is_finite() and ms > 0 and float(ms)/steps == visits[index][arm]
            totals[names[arm]] += ms
    assert len(setup) == (1 if trial.emit else len(names)) and len(seen) == rounds*len(names)
    assert all(value.is_finite() and value > 0 for value in [build, *setup])
    rates = {arm: total/(1000*rounds*length) for arm, total in totals.items()}
    return rates, build, max(setup)


def verified(attempt, confirm=False, chain=False, emit=False, turn=False,
             shuffle=False, sixteen=False, triple=False, bridge=False, single=False, fold=False):
    trial = t4.Trial(limb=True, confirm=confirm, chain=chain, emit=emit,
                     turn=turn, shuffle=shuffle, sixteen=sixteen, triple=triple,
                     bridge=bridge, single=single, fold=fold)
    folder = t4.latest(queue.cost.ARCHIVE, attempt, **trial.flags)
    with redirect_stdout(None):
        report, visits = t4.inspect_run(folder, **trial.flags)
    print("Verified limb trial", report["attempt"], "timed squares per arm", len(visits)*trial.steps[-1])
    return timings(report, visits, emit=trial.emit, **trial.validator_flags)


def matched_prices(first, second):
    rates, build, setup = first
    other, other_build, other_setup = second
    assert rates.keys() == other.keys()
    slower = {arm: max(rates[arm], other[arm]) for arm in rates}
    return slower, max(build, other_build), max(setup, other_setup)


def prior_charge():
    with redirect_stdout(None):
        first = inner.verified(queue.FIRST)
        second = inner.verified(queue.SECOND, confirm=True)
        return inner.charges(inner.matched_prices(first, second))["two"]


def charges(sample, prior):
    rates, build, setup = sample
    assert set(rates) == set(ARMS) and queue.ENDS[-1] == 26
    max_squares = 4*queue.q.last(queue.ENDS[-1]-1)-1
    slot = build+setup+queue.cost.CHARGES[2]+inner.CORRECTIONS
    prices = {"prior": prior}
    for arm, rate in rates.items():
        # Put all fallback excess at the tail so no CPU delay can absorb it.
        excess = FALLBACK*max_squares*max(D(0), rates["control"]-rate)
        fixed = prior[1]+excess+(PREP if arm != "control" else 0)
        prices[arm] = rate, fixed, slot
    return prices


def releases(ns, times):
    """Reconstruct the eight publication times from unshared scan prefixes."""
    early = queue.shares(MASK)
    saved = 0
    for i, (base, done) in enumerate(queue.cost.releases(queue.FROZEN, ns)):
        extra = early[i]*ns*queue.WIDTH[i+1] if early[i] else 0
        arrival = base+(extra-saved+sum(queue.ROUTE[:i+1]))/queue.NS
        assert abs(arrival-sum(times[:i+1])/queue.NS) < D("1e-24")
        assert done == sum(queue.WORK[:i])
        yield arrival, done
        saved += queue.SETUP*early[i]


def compare(ns, prices):
    calls = queue.physical_calls(MASK)
    times = queue.physical_times(calls, lambda i, j: ns*sum(queue.WIDTH[i:j+1]))
    arrivals = list(releases(ns, times))
    assert len(arrivals) == len(times) == 8 and sum(queue.WORK) == inner.SQUARES
    start = arrivals[0][0]
    threshold, cut = max(((arrival-start)/done, i)
                         for i, (arrival, done) in enumerate(arrivals, 1) if done)
    print("Phase ns, CPU years, startup years, first binding ms/square and release",
          ns, round(arrivals[-1][0]/YEAR, 5), round(start/YEAR, 5), round(1000*threshold, 9), cut)
    elapsed = {arm: queue.elapsed(times, charge)[1] for arm, charge in prices.items()}
    if ns == queue.CLOCK:
        assert round(elapsed["prior"], 5) == D("294395.16044")
    print("Arm, primary T4 years, other years, extra CPU wait years, critical release,",
          "elapsed years, saved % vs control, vs prior, vs aligned")
    for arm, (rate, fixed, slot) in prices.items():
        delays = [arrival-done*rate for arrival, done in arrivals]
        worst = max(delays)
        years = elapsed[arm]
        primary = inner.SQUARES*rate/YEAR
        other = (fixed+inner.SLOTS*slot)/YEAR
        assert abs(years-(worst/YEAR+primary+other)) < D("1e-24")
        print(arm, round(primary, 5), round(other, 5), round((worst-start)/YEAR, 5),
              delays.index(worst)+1, round(years, 5),
              *(round(100*(1-years/elapsed[base]), 6) for base in ("control", "prior", "aligned")))


def price(sample, prior):
    rates, build, setup = sample
    prices = charges(sample, prior)
    print("Slots, scheduled squares", inner.SLOTS, inner.SQUARES)
    print("Per-slot seconds for build, maximum setup, handoff, corrections, total",
          build, setup, queue.cost.CHARGES[2], inner.CORRECTIONS, prices["control"][2])
    print("Retained fixed days including wide proof, aligned preparation seconds, fallback slots",
          round(prior[1]/86400, 6), PREP, FALLBACK)
    print("Arm, pooled ms/square, square time saved % vs control, excess fallback days")
    for arm, rate in rates.items():
        excess = prices[arm][1]-prior[1]-(PREP if arm != "control" else 0)
        print(arm, round(1000*rate, 9), round(100*(1-rate/rates["control"]), 6),
              round(excess/86400, 6))
    for ns in (D(".8"), queue.CLOCK, D("1.8"), D(2)):
        compare(ns, prices)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt", help="archived quartict4.py --limb attempt ID")
    parser.add_argument("--confirm", help="archived --limb-confirm attempt ID for a second input")
    parser.add_argument("--chain", help="archived --limb-chain attempt ID for the longer trial")
    args = parser.parse_args()
    if args.chain and not args.confirm:
        parser.error("--chain requires both earlier trials")
    with localcontext() as context:
        context.prec = 60
        prior = prior_charge()
        first = verified(args.attempt)
        price(first, prior)
        if args.confirm:
            second = verified(args.confirm, confirm=True)
            price(second, prior)
            print("Slower per-arm rates and larger build and setup across both inputs")
            combined = matched_prices(first, second)
            price(combined, prior)
            if args.chain:
                longer = verified(args.chain, chain=True)
                price(longer, prior)
                print("Slower per-arm rates and larger build and setup across all three trials")
                price(matched_prices(combined, longer), prior)
