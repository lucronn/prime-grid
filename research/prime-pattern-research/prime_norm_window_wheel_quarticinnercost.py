"""Reprice the frozen eight releases offline from a verified quartic --inner trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from statistics import mean

from prime_norm_window_wheel_quarticdual import CLOCK, FROZEN, costs
from prime_norm_window_wheel_quarticinner import ARMS, CHECKPOINTS
from prime_norm_window_wheel_quarticpanel import cost, even
from prime_norm_window_wheel_quartict4 import inspect_run, latest


# Full added positions in quarticdual.md, before clipping to the first 53 bins.
ADDED_RAW = 218_922_659
SLOTS = sum(row[2] for row in FROZEN)
SQUARES = 725_134_745_200_166
CORRECTIONS = D(60)


def timings(report):
    """Pool every timed chain. SETUP includes construction and upload of all tables."""
    lines = [line.split() for line in report["trial"].splitlines()]
    setup, = (D(row[1]) for row in lines if row[0] == "SETUP")
    build = D(str(report["build_seconds"]))
    elapsed = {arm: D(0) for arm in ARMS}
    counts = {arm: 0 for arm in ARMS}
    for row in lines:
        if row[0] == "TIME":
            index, steps = map(int, row[2:4])
            assert 0 <= index < len(ARMS) and steps == CHECKPOINTS[-1]
            arm = ARMS[index]
            ms = D(row[4])
            assert ms.is_finite() and ms > 0
            elapsed[arm] += ms
            counts[arm] += steps
    assert all(x.is_finite() and x > 0 for x in (setup, build))
    assert set(counts.values()) == {16*CHECKPOINTS[-1]}
    primary = {arm: elapsed[arm]/(1000*counts[arm]) for arm in ARMS}
    return primary, counts["control"], build, setup


def compare(ns, prices):
    releases = list(cost.releases(FROZEN, ns))
    initial = releases[0][0]
    floor, binding = max(((arrival-initial)/done, i)
                         for i, (arrival, done) in enumerate(releases, 1) if done)
    print("Phase ns, M4 years, initial wait years, first bottleneck release and ms/square",
          ns, round(releases[-1][0]/cost.q.YEAR, 4), round(initial/cost.q.YEAR, 4),
          binding, round(1000*floor, 7))
    results = {name: cost.calendar(FROZEN, ns, charge) for name, charge in prices.items()}
    control = results["control"][0]
    prior = results["prior"][0]
    if ns == CLOCK:
        assert round(prior, 6) == D("304639.452005")
    print("Arm, primary T4 years, other years, extra scan wait years, critical release,",
          "elapsed years, saved % vs control, saved % vs prior")
    for name, (years, cpu, gpu, other, squares) in results.items():
        charge = prices[name]
        assert squares == SQUARES and cpu == releases[-1][0]/cost.q.YEAR
        assert abs(cost.forward(FROZEN, ns, charge)-years) < D("1e-24")
        # Release 1 means the primary queue stays busy after its initial wait.
        delays = [arrival-done*charge[0] for arrival, done in releases]
        extra = (max(delays)-initial)/cost.q.YEAR
        assert abs(years-gpu-other-initial/cost.q.YEAR-extra) < D("1e-24")
        print(name, round(gpu, 4), round(other, 5), round(extra, 4), delays.index(max(delays))+1,
              round(years, 5), round(100*(1-years/control), 6), round(100*(1-years/prior), 6))


def matched_prices(first, second):
    """Use the slower observed rate per arm and the larger cost per setup component."""
    primary, count, build, setup = first
    other, other_count, other_build, other_setup = second
    assert count == other_count
    rates = {arm: max(primary[arm], other[arm]) for arm in ARMS}
    return rates, count, max(build, other_build), max(setup, other_setup)


def screening_limit(charge):
    """Bound the phase cost that still hides every release after startup."""
    zero = list(cost.releases(FROZEN, D(0)))
    unit = list(cost.releases(FROZEN, D(1)))
    limits = []
    for (base, done), (at_one, _) in zip(zero[1:], unit[1:], strict=True):
        fixed = base-zero[0][0]
        slope = at_one-unit[0][0]-fixed
        limits.append((done*charge[0]-fixed)/slope)
    limit = min(limits)
    years = cost.forward(FROZEN, limit, charge)
    start, _ = next(cost.releases(FROZEN, limit))
    busy = (start+SQUARES*charge[0]+charge[1]+SLOTS*charge[2])/cost.q.YEAR
    assert abs(years-busy) < D("1e-24")
    print("Two, maximum phase ns without extra waiting, binding release, elapsed years",
          round(limit, 9), limits.index(limit)+2, round(years, 5))


def charges(sample):
    primary, _, build, setup = sample
    _, prior = costs(ADDED_RAW)
    # Keep dual's full preprocessing, reserve, wide proof and proof corrections.
    # Replace its entire paired slot charge, including the paired build and setup.
    fixed = prior[1]
    handoff = cost.CHARGES[2]
    slot = build+setup+handoff+CORRECTIONS
    return {"prior": prior, **{arm: (primary[arm], fixed, slot) for arm in ARMS}}


def price(sample):
    primary, count, build, setup = sample
    prices = charges(sample)
    prior = prices["prior"]
    _, fixed, slot = prices["two"]
    handoff = cost.CHARGES[2]
    with redirect_stdout(None):
        samples, _, pilot_slot = cost.read(even.OUTER)
    proof_steps = 4*(cost.q.START+cost.LENGTH-1)-1
    proof = D("1.120")+(pilot_slot-handoff)+proof_steps*mean(samples[0])*33/28+CORRECTIONS
    print("Frozen releases, slots, squares, timed squares per inner arm", len(FROZEN), SLOTS, SQUARES, count)
    print("Per-slot seconds for build, setup including tables, handoff, corrections, total",
          build, setup, handoff, CORRECTIONS, slot)
    print("Prior slot seconds, fixed days including proof, independent proof days",
          prior[2], round(fixed/86400, 6), round(proof/86400, 6))
    print("Arm, pooled ms/square, square time saved % vs control, saved % vs prior")
    for name, (rate, _, _) in prices.items():
        print(name, round(1000*rate, 9), round(100*(1-rate/primary["control"]), 6),
              round(100*(1-rate/prior[0]), 6))
    screening_limit(prices["two"])
    for ns in (CLOCK, D(".8"), D("1.8"), D(2)):
        compare(ns, prices)


def verified(attempt, confirm=False):
    folder = latest(cost.ARCHIVE, attempt, inner=True, confirm=confirm)
    with redirect_stdout(None):
        report, _ = inspect_run(folder, inner=True, confirm=confirm)
    print("Verified inner trial", report["attempt"])
    return timings(report)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt", help="archived quartict4.py --inner attempt ID")
    parser.add_argument("--confirm", help="archived --inner-confirm attempt ID for a second input")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 48
        first = verified(args.attempt)
        price(first)
        if args.confirm:
            second = verified(args.confirm, confirm=True)
            price(second)
            print("Slower per-arm rates and larger build and setup across both inputs")
            price(matched_prices(first, second))
