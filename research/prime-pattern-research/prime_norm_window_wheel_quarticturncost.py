"""Reprice complete quartic squares from paired turn, bridge, single or fold archives."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement
from json import loads
from statistics import mean, median

import prime_norm_window_wheel_quarticsteps as steps


opening = steps.opening
limb = steps.emit.limb
flow = steps.flow
queue = steps.queue
PREVIOUS = (216, 220, 237, 240, 240, 241, 244, 244)
TURN_DEPTHS = (216, 220, 236, 239, 240, 241, 244, 244)
BRIDGE_DEPTHS = (216, 220, 236, 239, 239, 241, 244, 244)
SINGLE_DEPTHS = (216, 220, 236, 239, 240, 241, 243, 244)
TURN_SHORT = "1dd3f087a618455a9da4c401e82b3f6a"
TURN_LONG = "7b6682f0524f497f964e46829118222f"
BRIDGE_SHORT = "0bbb9b62402f4faeaa2fa84d545a5aae"
BRIDGE_LONG = "31bee413b97b4446bfe9731594cf1bf9"
SINGLE_SHORT = "f0c5dc39a3764fc7a5763736437a83c7"
SINGLE_LONG = "87de2adce93b42b1855dd48fd6a15d9a"
BRIDGE_SEEDS = (20261225771, 20261226771)
SINGLE_SEEDS = (20261227771, 20261228771)
FOLD_SEEDS = (20261231771, 20261232771)


def observations(attempt, chain, *, bridge=False, single=False, fold=False):
    sample = limb.verified(attempt, chain=chain, turn=True, bridge=bridge, single=single, fold=fold)
    report = loads((queue.cost.ARCHIVE/attempt/"report.json").read_bytes())
    lines = report["trial"].splitlines()
    assert "RECOVERY 1 0 0 0" in lines
    times = [line.split() for line in lines if line.startswith("TIME ")]
    pairs = []
    for i in range(0, len(times), 2):
        left, right = times[i:i+2]
        assert left[1] == right[1]
        first = int(left[2])
        values = [D(row[4])/int(row[3]) for row in sorted((left, right), key=lambda r:r[2])]
        pairs.append((*values, first))
    assert len(pairs) == 16
    groups = [pairs, pairs[:8], pairs[8:]]
    groups.extend([p for p in pairs if p[2] == lead] for lead in (0, 1))
    ratios = [sum(b for a,b,_ in group)/sum(a for a,b,_ in group) for group in groups]
    ratios.append(median(b/a for a,b,_ in pairs))
    print("Paired wins and savings %, pooled, halves, leads, median",
          sum(b < a for a,b,_ in pairs), *(round(100*(1-r), 6) for r in ratios))
    assert max(ratios) < 1
    visits = [line for line in lines if line.startswith("REPLAY ")]
    extra = limb.carry.replay_overhead(visits)
    rows = [D(line.split()[3]) for line in visits]
    changes = [rows[i+1]-rows[i] if i%4 == 0 else rows[i]-rows[i+1] for i in range(0, 8, 2)]
    assert abs(D(str(extra))-mean(changes)) < D("1e-10") and min(changes) > 0
    print("Measured additional ms per forced carry recovery", *changes, "mean", mean(changes))
    return sample, changes


def comparison(rates):
    if "fold" in rates:
        return "single", "fold", SINGLE_DEPTHS
    if "single" in rates:
        return "bridge", "single", BRIDGE_DEPTHS
    if "bridge" in rates:
        return "turn", "bridge", TURN_DEPTHS
    return "emit", "turn", PREVIOUS


def prices(samples):
    (old, build, setup), prior, _ = opening.price_inputs()
    pair = samples[0] if len(samples) == 1 else limb.matched_prices(*samples)
    control, variant, _ = comparison(pair[0])
    # Retain the largest build and setup charges through every earlier comparison.
    history = [(steps.emit.SHORT, steps.emit.LONG, {"emit": True})]
    if variant in ("bridge", "single", "fold"):
        history.append((TURN_SHORT, TURN_LONG, {"turn": True}))
    if variant in ("single", "fold"):
        history.append((BRIDGE_SHORT, BRIDGE_LONG, {"bridge": True}))
    if variant == "fold":
        history.append((SINGLE_SHORT, SINGLE_LONG, {"single": True}))
    for short, long, mode in history:
        previous, compilation, preparation = limb.matched_prices(
            limb.verified(short, **mode), limb.verified(long, chain=True, **mode))
        build = max(build, compilation)
        setup = max(setup, preparation)
    build = max(build, pair[1])
    setup = max(setup, pair[2])
    change = min(rates[control]-rates[variant] for rates, _, _ in samples)
    earlier = previous[control]
    print("Build, setup and minimum observed gain in seconds", build, setup, change)
    for label, rate in {"prior": earlier, **pair[0], "adjusted": earlier-change}.items():
        sample = (dict(old, limb=rate), build, setup)
        _, fixed, slot = limb.charges(sample, prior)["limb"]
        yield label, (round(rate*flow.SECOND), fixed, slot)


def physical_panel(variant, confirmed):
    """Recover the exact prime draws from each earlier set of winning cutoffs."""
    panels = [
        (set(steps.ORIGINAL) | {236, 242}, (20261221411, 20261222411)),
        (set(steps.ORIGINAL) | {237, 241}, (20261223411, 20261224411)),
    ]
    used = set()
    seeds = (20261221771, 20261222771)
    if confirmed:
        panels.append((set(PREVIOUS) | {236, 239}, seeds))
        seeds = (20261223771, 20261224771)
    if variant in ("bridge", "single", "fold"):
        import prime_norm_window_wheel_quarticword as word
        used.update(row[0] for row in word.sample())
        panels.extend([
            (set(PREVIOUS) | set(TURN_DEPTHS), seeds),
            (set(TURN_DEPTHS) | {242, 243}, word.FRESH),
            (set(TURN_DEPTHS) | {237, 238, 242}, (20261221320, 20261221321)),
        ])
        seeds = BRIDGE_SEEDS
    if variant in ("single", "fold"):
        import prime_norm_window_wheel_quartichandoff as handoff
        used.update(handoff.primes())
        # The matched bridge and joint CPU/GPU panels used different cutoffs.
        panels.extend([
            (set(BRIDGE_DEPTHS) | {237, 240}, BRIDGE_SEEDS),
            ({216, 220, 236, 237, 238, 239, 240, 242, 243, 244}, (20261222322, 20261222323)),
        ])
        seeds = SINGLE_SEEDS
    if variant == "fold":
        import prime_norm_window_wheel_quarticsinglemargin as singlemargin
        # The matched bridge arm added 59.25 and 59.5 bits. Both margin
        # schedules used 61 bits on all six releases after the opening.
        panels.extend([
            (set(SINGLE_DEPTHS) | {237, 238}, SINGLE_SEEDS),
            ({216, 220, 244}, singlemargin.SEEDS),
        ])
        seeds = FOLD_SEEDS
    for keys, previous_seeds in panels:
        _, draws = steps.draw_samples(keys, previous_seeds, exclude=used)
        used.update(set.union(*draws.values()))
    return seeds, used


def compare(costs, replays, physical):
    control, variant, prior_depths = comparison(costs)
    original, reduced = steps.emit.plans()
    floors = opening.frontier.scores(original, steps.SHALLOW, opening.PAIRS)
    pool = {}
    for tail in combinations_with_replacement(range(236, 245), 6):
        key = steps.ORIGINAL[:2]+tail
        offer = steps.candidate(key, floors)
        if offer:
            pool[key] = offer
    assert pool[steps.ORIGINAL].plan() == (original, opening.PAIRS)
    whole = [o for o in pool.values() if all(k%4 == 0 for k in o.key)]
    print("Feasible whole and quarter depths", len(whole), len(pool))
    selected = {}
    schedules = []
    for name, cost in costs.items():
        ticks, fixed, slot = cost
        rate = D(ticks)/flow.SECOND
        charge = rate, fixed, slot
        separate = queue.cost.calendar(reduced, queue.CLOCK, charge)[0]
        assert abs(separate-queue.cost.forward(reduced, queue.CLOCK, charge)) < D("1e-24")
        base = opening.quote(original, queue.CLOCK, cost)[0]
        quotes = {key: steps.quote(pool[key], cost) for key in (steps.ORIGINAL, prior_depths)}
        assert base == quotes[steps.ORIGINAL][0]/flow.YEAR
        previous = quotes[prior_depths][0]/flow.YEAR
        (integer, integer_offer), _ = steps.search(whole, cost, quotes)
        (best, winner), _ = steps.search(pool.values(), cost, quotes)
        assert best <= min(integer, quotes[prior_depths][0])
        for offer in (integer_offer, winner):
            steps.verify(offer, floors)
        price, cpu, mask, joins, calls = quotes[winner.key]
        assert price == best
        years = best/flow.YEAR
        selected[name] = years
        print("Arm, ms, shared, separate, previous depths, whole, quarters",
              name, round(1000*rate, 9), *(round(y, 5) for y in
              (base, separate, previous, integer/flow.YEAR, years)))
        print("Whole and quarter depths", *(tuple(k/4 for k in o.key) for o in (integer_offer, winner)))
        print("Slots, squares, scores", winner.count, winner.work, *(round(x, 12) for x in winner.scores))
        print("CPU, primary, delay, other years", round(D(cpu)/flow.YEAR, 5),
              round(D(ticks)*winner.work/flow.YEAR, 5),
              round((price-steps.base_price(winner, cost))/flow.YEAR, 5),
              round((fixed+slot*winner.count)/limb.YEAR, 5))
        print("Mask, joins", mask, joins)
        if name in (control, variant):
            schedules.append((winner, mask, calls))
            rows, _ = winner.plan()
            print("Slots per release", [row[2] for row in rows])
            print("At 99% of assumed rate", round(queue.cost.verify(steps.SHALLOW, rows, rate=D(".99"))[0], 12))
    for reference in ("prior", control):
        base = selected[reference]
        result = selected[variant]
        print("Against", reference, "years saved, %, factor", round(base-result, 5),
              round(100*(1-result/base), 6), round(base/result, 8))
    earlier = dict(steps.emit.prices())
    def opening_time(name):
        rate, fixed, slot = earlier[name]
        return opening.quote(original, queue.CLOCK, (round(rate*flow.SECOND), fixed, slot))[0]

    earlier_margin = (opening_time("control")-opening_time("fused"))*limb.YEAR*1000/pool[steps.ORIGINAL].work
    margin = (selected[control]-selected[variant])*limb.YEAR*1000/schedules[1][0].work
    for label, ms in (("maximum mean", max(map(mean, replays))), ("largest", max(map(max, replays)))):
        print(label, "ms, break-even intervals for earlier carry and", variant, "additional replays",
              ms, round(ms/earlier_margin, 3), round(ms/margin, 3))
    if physical:
        seeds, used = physical_panel(variant, len(replays) == 2)
        peaks = steps.physical(schedules, seeds=seeds, exclude=used,
                               costs=[costs[control], costs[variant]])
        print("Direction under sample maxima retained", peaks[1] < peaks[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("short", help="successful short archive ID for the selected comparison")
    parser.add_argument("long", nargs="?", help="successful chain archive ID for confirmation")
    parser.add_argument("--physical", action="store_true", help="time the matched CPU partitions")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--bridge", dest="variant", action="store_const", const="bridge",
                       help="compare bridge against quarter turn")
    modes.add_argument("--single", dest="variant", action="store_const", const="single",
                       help="compare single against bridge")
    modes.add_argument("--fold", dest="variant", action="store_const", const="fold",
                       help="compare folded signs against single")
    args = parser.parse_args()
    if args.variant and not args.long:
        parser.error(f"{args.variant} pricing requires both short and long receipts")
    mode = {args.variant: True} if args.variant else {}
    with localcontext() as context:
        context.prec = 60
        trials = [observations(args.short, False, **mode)]
        if args.long:
            trials.append(observations(args.long, True, **mode))
        else:
            print("One-input sensitivity only. Confirmation pending.")
        samples, replays = zip(*trials)
        compare(dict(prices(samples)), replays, args.physical)
