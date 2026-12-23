"""How much CPU work fits under an idealized prior T4 search at equal odds?"""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from math import comb

import prime_norm_window_wheel_quarticwordpeaks as peaks


price = peaks.price
steps = peaks.steps
turn = price.turn
SECONDS = 31557600
SEEDS = (20261229771, 20261230771)
SCANS = {"byte": [1000*n for n in peaks.BYTE],
         "word": [12000, 10000, 18000, 16000, 17000, 49000, 25000, 20000]}


def threshold():
    # Exact alternating union bounds at the favorable TF61 probability cap.
    a = 61*1781072425
    b = 332192809*10**9

    def margin(n, depth):
        union = sum((-1)**(j+1)*comb(n, j)*a**j*b**(depth-j) for j in range(1, depth+1))
        return 2*union-b**depth

    n = 2119358
    assert margin(n-1, 9) < 0 <= margin(n, 10)
    return n


def tolerance(offer, cost, times, budget):
    """Take the most restrictive of the eight CPU prefix and GPU suffix cuts."""
    counts, generation, squares = steps.inputs(offer)
    rate, fixed, per_slot = cost
    available = budget-fixed-offer.count*per_slot
    prefix = variable = 0
    remaining = offer.work
    limits = []
    for i, n in enumerate(counts):
        prefix += generation[i]+n*10000
        variable += n*times[i]
        room = (available-D(rate)*remaining/10**14)*10**9-prefix
        limits.append((room/variable, i+1))
        remaining -= squares[i]
    assert remaining == 0
    return min(limits)


def verify(offer, cost, times, budget):
    scale, cut = tolerance(offer, cost, times, budget)
    years = peaks.check(offer, cost, times)
    print("Budget less elapsed, years", round(budget/SECONDS-years, 6))
    print("Allowed scan factor, binding cut", round(scale, 9) if scale >= 0 else "infeasible", cut)
    assert (scale >= 1) == (years*SECONDS <= budget)
    if scale > 0:
        # Independent forward simulation at the boundary and just beyond it.
        scaled = [scale*t for t in times]
        boundary = peaks.elapsed(offer, cost, scaled)*SECONDS
        assert abs(boundary-budget) < D("1e-43")
        assert peaks.elapsed(offer, cost, [t+D("1e-6") for t in scaled])*SECONDS > budget


def freeze(pool, floors, cost, budget):
    policies = {}
    for name, times in SCANS.items():
        best = max(pool, key=lambda o: tolerance(o, cost, times, budget)[0])
        steps.verify(best, floors)
        counts = steps.inputs(best)[0]
        policies[name] = best, 0, {(i, i): n for i, n in enumerate(counts)}
        print("Frozen", name, best.key, [row[2] for row in best.plan()[0]])
        print("Slots, squares, scores", best.count, best.work, *(round(x, 12) for x in best.scores))
        verify(best, cost, times, budget)
    return policies


def phase_sensitivity(pool, floors, costs):
    """Re-optimize both arms at three phase prices and replay the nominal plan."""
    for name in ("bridge", "single"):
        cost = costs[name]
        quotes = {}
        (_, nominal), _ = steps.search(pool, cost, quotes)
        _, _, mask, _, calls = quotes[nominal.key]
        for ns in map(D, ("1.5", "1.6", "1.7")):
            frozen = steps.replay_price(nominal, cost, ns, mask, calls)[0]
            (elapsed, winner), _ = steps.search(pool, cost, quotes, ns=ns)
            steps.verify(winner, floors)
            assert elapsed <= frozen
            print("Phase ns, frozen and reoptimized years, depths", name, ns,
                  round(frozen/steps.flow.YEAR, 6), round(elapsed/steps.flow.YEAR, 6), winner.key)


def confirm(pool, policies, costs, budget):
    keys = set()
    for name in ("bridge", "single"):
        (_, offer), _ = steps.search(pool, costs[name], {})
        keys.update(offer.key)
    old_seeds, used = turn.physical_panel("single", True)
    _, previous = steps.draw_samples(keys, old_seeds, used)
    used.update(set.union(*previous.values()))
    panel = price.measurements(policies, SEEDS, used)
    for arm, (name, baseline) in enumerate(SCANS.items()):
        times = baseline.copy()
        misses = 0
        for (i, j, _), pairs in panel.items():
            assert i == j
            for pair in pairs:
                for t in pair[arm]:
                    misses += t > baseline[i]
                    times[i] = max(times[i], t)
        print("Aggregate peak ns and overruns", name, times, misses)
        verify(policies[name][0], costs["single"], times, budget)


def evaluate(samples, measure):
    old = min(row[0]["bridge"] for row in samples)
    budget = threshold()*332192807*old
    costs = dict(turn.prices(samples))
    print("Ideal bridge seconds per square, budget years", old, budget/SECONDS)
    pool, floors = price.candidates()
    minimum = min(pool, key=lambda offer: offer.work)
    steps.verify(minimum, floors)
    primary = D(costs["single"][0])*minimum.work/steps.flow.SECOND
    print("Fewest squares, primary alone, excess years", minimum.work,
          round(primary/SECONDS, 6), round((primary-budget)/SECONDS, 6))
    policies = freeze(pool, floors, costs["single"], budget)
    if measure:
        assert len(samples) == 2
        confirm(pool, policies, costs, budget)
    phase_sensitivity(pool, floors, costs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("short", help="verified --single receipt")
    parser.add_argument("long", help="verified --single-chain receipt")
    parser.add_argument("--measure", action="store_true", help="collect a new CPU timing panel")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        pair = [turn.observations(args.short, False, single=True)[0],
                turn.observations(args.long, True, single=True)[0]]
        evaluate(pair, args.measure)
