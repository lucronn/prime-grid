"""Check hypothetical V-based prices or the timing and price margins of a measured R run."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from hashlib import sha256

import gfn_discovery_match_rates as rates
from gfn_discovery_match_receipt import ARMS, R, evaluate, validated_run
from gfn_ring_chain_replay import total
from gfn_ring_materialization import ARCHIVE
import gfn_ring_sustained_replay as sustained
import gfn_warp_vector_replay as cross
from gfn_warp_vector_replay import P, V, Q, F


def controls(point):
    attempt, digest = ARCHIVE[point]
    folder = sustained.parser.RACE/("cuda-gfn-ring-sustained-"+point)/attempt
    assert sha256((folder/"report.json").read_bytes()).hexdigest() == digest
    with redirect_stdout(None):
        run = sustained.parser.replay(point, attempt)
        assert sustained.evaluate(run)
    return run


def scenario(run, mixed, plain):
    """Keep the actual controls and chronology. Only slot zero is synthetic."""
    def scaled(row):
        r = row.rate(V)*(mixed, plain)[row.phase]
        return replace(row, rates=(r, *row.rates[1:]))

    samples = [scaled(s) for s in run.result.slices]
    synthetic = replace(run, result=replace(run.result, slices=samples))
    with redirect_stdout(None):
        return evaluate(synthetic)


def terms(summaries):
    """Each summary is homogeneous in the two separate R scale factors."""
    phases, cases, hist, incumbents = rates.inputs()
    for label, control, trial in summaries:
        for case, v in zip(cases, incumbents, strict=True):
            limit = min(case.cap, v.years(*control))
            _, pilot, integration = rates.parity.fees(case)
            unit, _ = rates.parity.largest(phases, *trial)
            work = rates.parity.expensive(hist, case.jobs, *trial)
            repeated = case.arithmetic(case.jobs*unit, *trial)
            distinct = case.arithmetic(work, *trial)
            for gate, charge, fixed in (("pilot", repeated, pilot), ("integration", distinct, integration)):
                yield (limit-fixed)/charge, label, case.density, gate


def free_plain(summaries):
    """Lower bound on the pilot charge at a zero plain price, before timing gates."""
    phases, cases, _, incumbents = rates.inputs()
    longest = max(high for _, high, _ in phases.values())
    for label, control, trial in summaries:
        for case, v in zip(cases, incumbents, strict=True):
            limit = min(case.cap, v.years(*control))
            _, pilot, _ = rates.parity.fees(case)
            bill = (case.jobs*longest+case.repeat)*trial[0]/rates.parity.YEAR_MS
            yield bill+pilot-limit, label, case.density


def timing_limits(samples, reference):
    """Common R multiplier at each timing boundary, conditional on stable controls."""
    def limit(group, label, required=D(0)):
        return (1-required)*cross.total(group, reference)/cross.total(group, R), label

    yield limit(samples, "pooled", D(".01"))
    if reference == F:
        yield limit([s for s in samples if s.bracketed], "bracketed", D(".01"))
        yield limit([s for s in samples if not s.bracketed], "outside")
    for phase, name in enumerate(("mixed", "plain")):
        group = [s for s in samples if s.phase == phase]
        first, last = cross.halves(group)
        yield limit(group, name)
        yield limit(first, name+" first")
        yield limit(last, name+" last")
        if reference != F:
            before, after = [], []
            for s in group:
                earlier = s.order.index(str(R)) < s.order.index(str(reference))
                (before if earlier else after).append(s)
            yield limit(before, name+" before")
            yield limit(after, name+" after")


def observed(run):
    """Preserve the full measured chronology, changing only R in the sensitivity checks."""
    rows, timing = evaluate(run)
    samples = [s for s in run.result.slices if s.cycle >= 4]
    for phase in (0, 1):
        group = run.scored(phase)
        print("MP"[phase], "ms/step RPVQF", *(round(x, 9) for x in cross.means(group, range(5))))
    bounds = []
    for ref in (V, P, Q, F):
        bound, label = min(timing_limits(samples, ref))
        bounds.append(bound)
        for direction in (-1, 1):
            factor = bound+direction*D("1e-9")
            changed = [replace(s, rates=(factor*s.rate(R), *s.rates[1:])) for s in samples]
            with redirect_stdout(None):
                passed = cross.fast_control(changed, R) if ref == F else cross.relative(changed, R, ref)
            assert passed == (direction < 0)
        print("R vs", (ARMS+"F")[ref], "reduction to boundary %", round(100*(1-bound), 9), label)
    with redirect_stdout(None):
        controls = sustained.stable(run) and not any(
            cross.relative(samples, a, b) for a, b in ((P, Q), (Q, P)))
        summaries = list(rates.summaries(rows))
    price, label, density, gate = min(terms(summaries))
    for direction in (-1, 1):
        factor = price+direction*D("1e-9")
        changed = [replace(row, times=dict(row.times, R=factor*row.times["R"])) for row in rows]
        with redirect_stdout(None):
            passed = rates.score(changed)
        assert passed == (direction < 0)
    print("Original timing passed", timing, "scale-independent checks passed", controls)
    print("Conditional timing reduction to boundary %", round(100*(1-min(bounds)), 9))
    print("Campaign reduction to tie %", round(100*(1-price), 9), label, density, gate)


def adverse_order(rows):
    """Replace R/V throughout each phase by the least favorable rotation's ratio."""
    worst = {}
    for phase in "MP":
        ratios = []
        for order in ("RPQV", "PVRQ", "VQPR", "QRVP"):
            group = [s for s in rows if s.phase == phase and s.order == order]
            assert len(group) == 18
            ratios.append(total(group, "R")/total(group, "V"))
        print(phase, "R savings by rotation %", *(round(100*(1-r), 9) for r in ratios))
        worst[phase] = max(ratios)
    return [replace(s, times=dict(s.times, R=s.times["V"]*worst[s.phase])) for s in rows]


def grouped_diagnostics(run):
    """Contrast entry with the eleven following calls without dropping any priced work."""
    samples = [s for s in run.result.slices if s.cycle >= 4]
    assert len(samples) == 144
    for label, group in (("pooled", samples), ("mixed", run.scored(0)), ("plain", run.scored(1))):
        first = [s for s in group if s.part == 0]
        rest = [s for s in group if s.part != 0]
        assert len(rest) == 11*len(first)
        for part, subset in (("all", group), ("first", first), ("rest", rest)):
            means = cross.means(subset, (R, V))
            wins = sum(s.rate(R) < s.rate(V) for s in subset)
            print("Grouped", label, part, "R V ms", *(round(x, 9) for x in means),
                  "wins", wins, len(subset), "saved %", round(cross.saving(subset, R, V), 9))
    rounds = [cross.saving([s for s in samples if s.cycle == i], R, V) for i in range(4, 10)]
    print("Grouped pooled round savings %", *(round(x, 6) for x in rounds))
    for order in cross.ORDERS:
        group = [s for s in samples if s.order == order]
        assert len(group) == 36
        entry = cross.saving([s for s in group if s.part == 0], R, V)
        later = cross.saving([s for s in group if s.part != 0], R, V)
        print("Grouped order", "".join(ARMS[int(j)] for j in order),
              "entry and later savings %", round(entry, 6), round(later, 6))


def replication(four, one, ordinary=None):
    """Require each original decision. Show two additional price sensitivities."""
    qualified = True
    timings = []
    for point, attempt in (("four", four), ("one", one)):
        run = validated_run(point, attempt)
        with redirect_stdout(None):
            rows, timing = evaluate(run)
            price = rates.score(rows)
            timings.extend(trial for _, _, trial in rates.summaries(rows))
        print(point, "original timing", timing, "original campaign", price)
        qualified &= timing and price
        adverse = adverse_order(rows)
        with redirect_stdout(None):
            passed = rates.score(adverse)
            scale, label, density, gate = min(terms(rates.summaries(adverse)))
        print(point, "worst rotation cost check", passed, "headroom %", round(100*(scale-1), 9),
              label, density, gate)
    assert len(timings) == 8
    if ordinary:
        from gfn_discovery_ordinary_receipt import validated_run as grouped_run

        run = grouped_run("four", ordinary)
        grouped_diagnostics(run)
        with redirect_stdout(None):
            rows, timing = evaluate(run)
            price = rates.score(rows)
            timings.extend(trial for _, _, trial in rates.summaries(rows))
        print("Grouped original timing", timing, "original campaign", price)
        qualified &= timing and price
        assert len(timings) == 12
    slowest = tuple(map(max, zip(*timings, strict=True)))
    conservative = rates.price(rates.inputs(), "Componentwise maximum", rates.V_RATES, slowest)
    print("Componentwise maximum below historical caps", conservative)
    if not qualified:
        raise SystemExit("At least one original timing or price gate failed")


def audit(point):
    run = controls(point)
    rows, timing = scenario(run, D(1), D(1))
    assert not timing
    with redirect_stdout(None):
        summaries = list(rates.summaries(rows))
    bound, label, density, gate = min(terms(summaries))
    assert 0 < bound < 1
    # Reconstruct the erroneous crossed comparison as a negative control.
    paired, direct = summaries[-2:]
    crossed = tuple(map(max, zip(paired[2], direct[2], strict=True)))
    wrong = min(terms([("crossed", paired[1], crossed)]))[0]
    print(point, "crossed transfers alone, time reduction to tie %", round(100*(1-wrong), 9))
    if point == "four":
        assert wrong < D(".95") < bound
    # Validate both sides with all 144 slices and the production scoring path.
    for direction in (-1, 1):
        ratio = bound+direction*D("1e-9")
        changed, valid = scenario(run, ratio, ratio)
        with redirect_stdout(None):
            passed = rates.score(changed)
        assert valid and passed == (direction < 0)
    print(point, "uniform time reduction to tie %", round(100*(1-bound), 9), label, density, gate)
    over, label, density = max(free_plain(summaries))
    assert over > 0
    print(point, "free plain pilot overrun T4-years", round(over, 6), label, density)
    # Leave plain unchanged for the cost-only sensitivity. Monotonicity
    # follows from nonnegative step counts, even when the worst list changes.
    left, right = D(0), D(1)
    for _ in range(29):
        ratio = (left+right)/2
        changed, valid = scenario(run, ratio, D(1))
        assert not valid  # The original protocol requires a gain in both phases.
        with redirect_stdout(None):
            passed = rates.score(changed)
        if passed:
            left = ratio
        else:
            right = ratio
    assert 0 < left < right < 1
    print(point, "mixed-only cost tie % between", 100*(1-right), 100*(1-left))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable replay checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("point", choices=tuple(ARCHIVE), nargs="?")
    cli.add_argument("attempt", nargs="?")
    cli.add_argument("--replication", nargs=2, metavar=("FOUR_ATTEMPT", "ONE_ATTEMPT"))
    cli.add_argument("--ordinary", metavar="GROUPED_ATTEMPT")
    args = cli.parse_args()
    if args.ordinary and not args.replication:
        cli.error("--ordinary requires both prior --replication attempts")
    if bool(args.point) != bool(args.attempt) or (args.point and args.replication):
        cli.error("supply POINT ATTEMPT, --replication FOUR_ATTEMPT ONE_ATTEMPT, or neither")
    with localcontext() as context:
        context.prec = 60
        if args.replication:
            replication(*args.replication, ordinary=args.ordinary)
        elif args.point:
            observed(validated_run(args.point, args.attempt))
        else:
            for name in ARCHIVE:
                audit(name)
