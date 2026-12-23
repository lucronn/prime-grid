"""Recover successful-poll tile costs from compact-column binaries and replay fixed owners."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from math import ceil
from pathlib import Path

from gfn_floor_placement import ROLES
from gfn_skip_bank_critical import PACKED_MIDDLE, PACKED_STEP, packed
from gfn_skip_counts import opcode, verified
from gfn_skip_direct_counts import BLOCKS, Counts, mix, wide_visits
from gfn_skip_direct_critical import RETRY, compare
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_relay_critical import MIDDLE, assigned, fixed_roles, supports
from gfn_skip_signal_counts import ACQUIRE, RELEASE, paths, pcs, retry
from gfn_skip_slope_counts import target
from gfn_skip_weave_critical import aggregate, stress


def loops(code):
    exits = pcs(code, "EXIT")
    backs = [next(pc for pc in range(end+1, end+5) if opcode(code[pc]) == "BRA") for end in exits]
    return exits, backs, [target(code[pc]) for pc in backs]


def schedule(code):
    """Count sequential instruction spans minus the actual branch-skipped sites."""
    def span(pc):
        assert opcode(code[pc]) in ("BRA", "BRA.CONV")
        skipped = target(code[pc])-pc-1
        assert skipped > 0
        return skipped

    def guarded(begin, end):
        return [p for p in pcs(code, "BRA", begin, end) if code[p].startswith("@")]

    exits, backs, (carry, forward, inverse) = loops(code)
    columns = target(code[68])
    split, = guarded(columns, columns+16)
    assert columns == backs[0]+1 and target(code[split]) == backs[1]+1
    boot, first, later, ready, reuse = pcs(code, ACQUIRE)
    _, held, released, _ = pcs(code, RELEASE)

    # Carry setup has two one-warp acquires. The first warp also executes
    # the converged odd-lane initialization, skipping both fallback calls.
    first_gate, _, boot_pass, second_gate, _, first_pass, init_gate, *_ = guarded(69, carry)
    assert first_gate < boot < boot_pass < second_gate < first < first_pass < init_gate
    converge = pcs(code, "BRA.CONV", 69, carry)
    assert len(converge) == 2
    setup = 16*(carry-69)-15*(span(first_gate)+span(second_gate)+span(init_gate))
    setup -= span(boot_pass)+span(first_pass)+sum(map(span, converge))

    edge, other, _, carry_pass = guarded(carry, exits[0])
    assert other < later < carry_pass
    carry_length = backs[0]+1-carry
    edge_price = 16*(carry_length-span(edge))
    interior = 16*carry_length-15*span(other)-span(carry_pass)
    carry_tiles = [edge_price]+[interior]*126+[edge_price-16*(backs[0]-exits[0])]

    # Only one warp can enter the polling loop. All others bypass the
    # acquire. I tiles 0 to 2 have no reuse dependency.
    f_guard, f_pass, *fallback = guarded(forward, exits[1])
    i_guard, i_pass = guarded(inverse, exits[2])
    assert all(code[pc].startswith("@!PT BRA ") for pc in fallback)
    assert f_guard < ready < f_pass < released and i_guard < reuse < i_pass
    f_skips = 15*span(f_guard)+span(f_pass)
    f_price = 16*(backs[1]+1-forward)-f_skips
    i_price = 16*(backs[2]+1-inverse-span(i_guard))
    i_extra = span(i_guard)-span(i_pass)
    return replace(
        packed(),
        inverse=[i_price+i_extra*(t >= 3)-16*(backs[2]-exits[2])*(t == 126) for t in range(127)],
        forward=[f_price-16*(backs[1]-exits[1])*(t == 127) for t in range(128)],
        carry=[carry_tiles]*32,
        bootstrap=setup,
        start=(16*(split+1-columns+inverse-target(code[split])), 16*(forward-columns)),
        held_tail=16*(forward-held-1),
        before_wait=(16*(i_guard+1-inverse),)*127,
        read=(16*(released+1-forward)-f_skips,)*128,
    )


def check_pipeline(code, work, middle, total):
    """Cross-check role histograms with the converged PC walk, including the leaders."""
    def handoffs(body, combined, starts):
        assert not combined
        carry, forward, inverse = starts
        loads = pcs(body, ACQUIRE)
        boot, first, later, ready, reuse = loads
        carried, held, released, written = pcs(body, RELEASE)
        assert boot < first < carry < later < carried < held < forward
        assert forward < ready < released < inverse < reuse < written
        widths = (11, 22, 22, 32, 1)
        assert [retry(body, i, n) for i, n in zip(loads, widths, strict=True)] == [20, 20, 20, 14, 9]
        # ptxas can calculate tile+2 well before the release barrier.
        guard, _, _, value = body[released].split()
        assert any(line.startswith(f"{guard} IADD3 {value}, ") and line.endswith(", 0x2, RZ")
                   for line in body[ready:released])
        assert any(line.endswith(", 0x7b, PT") for line in body[ready:released])
        assert any(line.endswith(", 0x3, PT") for line in body[inverse:reuse])
        assert any(line.endswith(", -0x1, RZ") for line in body[inverse:reuse])

    _, setup, observed, weighted, raw = paths(code, False, ordering_check=handoffs)
    assert setup == (work.bootstrap, work.start[1], work.start[0])
    expected = Counter()
    for role, tiles in enumerate((work.carry[0], work.forward, work.inverse)):
        for cost in tiles:
            ordinary, extra = divmod(cost, 16)
            expected[role, True, ordinary] += 1
            expected[role, False, ordinary+extra] += 1
    assert expected == observed
    blocks = assigned(work, False)
    assert weighted == tuple((blocks[r]-work.common)*n for r, n in zip("CFI", (32, 22, 22), strict=True))
    assert raw+middle-MIDDLE == total


def audit(folder):
    kernels = verified(folder)
    stats = analyze(folder, kernels)[-1]
    middle = stats["visits"]
    schedules = []
    prices = []
    for mult in (1, 3):
        code, = [ops for name, ops in kernels.items() if f"8pipelineILi{mult}E" in name]
        work = schedule(code)
        total = aggregate(work)+middle-MIDDLE
        check_pipeline(code, work, middle, total)
        _, _, starts = loops(code)
        roles = mix(code, starts)
        counts = Counts(tuple(r.total() for r in roles)+(middle,),
                        tuple(map(wide_visits, roles))+(stats["IMAD.WIDE"],))
        assert sum(counts.visits) == total
        prices.append(counts)
        schedules.append(work)
    assert schedules[0] == schedules[1] and prices[0] == prices[1]
    assert aggregate(stress(work, failures=1))-aggregate(work) == RETRY
    print(folder.name, "setup C/F/I, held tail, reuse, release", work.bootstrap, *reversed(work.start),
          work.held_tail, work.before_wait[0], work.read[0])
    print("Regular C/F/I", work.carry[0][1], work.forward[1], work.inverse[3],
          "block totals", assigned(work, False), "middle", middle, "step", total)
    print("Label, path, step %, path %, min/max paired %, wins/losses")
    compare(folder.name, packed(), work, PACKED_MIDDLE, middle)
    if total < PACKED_STEP:
        crossover = (PACKED_STEP-total)/RETRY
        print("Extra uniform failed polls per wait at aggregate equality", round(crossover, 6))
        compare("one extra", packed(), stress(work, failures=1), PACKED_MIDDLE, middle)
        compare("one each", stress(packed(), failures=1), stress(work, failures=1), PACKED_MIDDLE, middle)
    if folder.name.startswith("packed_"):
        assert work == packed() and total == PACKED_STEP and fixed_roles(work) == 1_062_541
    return work, counts


def lines(counts):
    """For each resident pair return total at unit cost and slope in the wide premium."""
    result = {pair: [] for pair in ROLES}
    for charges in (counts.visits, counts.wide):
        per_block = {}
        for role, value, size in zip("CFI", charges[:3], BLOCKS, strict=True):
            assert value % size == 0
            per_block[role] = value//size
        for pair in ROLES:
            result[pair].append(charges[-1]+40*sum(per_block[r] for r in pair))
    return result


def crossing(candidate, prior):
    """First nonnegative premium at which one revised line reaches the old maximum."""
    lower, upper = 0, None
    for initial, slope in prior:
        gap, extra = initial-candidate[0], candidate[1]-slope
        if extra > 0:
            lower = max(lower, Fraction(gap, extra))
        elif extra < 0:
            limit = Fraction(gap, extra)
            upper = limit if upper is None else min(upper, limit)
        elif gap > 0:
            return None
    if upper is None or lower <= upper:
        return lower
    return None


def thresholds(control, trial):
    """Group resident sets by the first premium at which the trial fails to win."""
    reference, revised = lines(control), lines(trial)
    groups = Counter()
    for shape in supports():
        prior = [reference[key] for key in shape]
        after = [revised[key] for key in shape]
        starts = [crossing(row, prior) for row in after]
        first = min((v for v in starts if v is not None), default=None)
        if first is not None:
            before = max(a+first*b for a, b in prior)
            assert max(a+first*b for a, b in after) >= before
        groups[first] += 1
    return groups


def sensitivity(control, trial):
    """Compare the same 352 placements when a wide operation costs at least one unit."""
    prices = thresholds(control, trial)
    print("Wide operations", sum(trial.wide), "first price with no gain, supports",
          [(None if p is None else round(float(1+p), 8), n) for p, n in prices.items()])
    for price in (1, 2, 5, 10):
        old, new = control.paired(price), trial.paired(price)
        saved = [100*(1-b/a) for a, b in zip(old, new, strict=True)]
        print("Price, min/max savings %, wins, losses", price, round(min(saved), 6), round(max(saved), 6),
              sum(v > 0 for v in saved), sum(v < 0 for v in saved))


def poll_limits(work, counts):
    """Give the packed reference immediate success and the candidate uniform failed polls."""
    baseline = packed()
    roles = assigned(baseline, False)
    reference = tuple(roles[r]*n for r, n in zip("CFI", BLOCKS, strict=True))+(PACKED_MIDDLE,)
    paid = assigned(stress(work, failures=1), False)
    extra = tuple(paid[r]*n-v for r, n, v in zip("CFI", BLOCKS, counts.visits[:3], strict=True))+(0,)
    assert sum(extra) == RETRY
    prices = thresholds(Counts(reference, (0,)*4), Counts(counts.visits, extra))
    losses = Counter()
    for premium, number in prices.items():
        assert premium is not None
        losses[ceil(premium)] += number
    path = fixed_roles(baseline)
    first = 0
    while fixed_roles(stress(work, failures=first)) < path:
        first += 1
    print("First extra polls losing path vs packed, paired supports", first, sorted(losses.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native schedule checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--price-reference", type=Path)
    parser.add_argument("folders", nargs="+", type=Path)
    args = parser.parse_args()
    if args.price_reference:
        _, reference = audit(args.price_reference)
    for folder in args.folders:
        work, counts = audit(folder)
        if args.price_reference:
            sensitivity(reference, counts)
            poll_limits(work, counts)
