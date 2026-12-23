"""Offline prices for early and deferred detection at the archived T4 exponent."""

from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from functools import lru_cache
import io
from itertools import pairwise, product
from statistics import mean

from mersenne_crossover_t4 import EXPONENT, FIRST, SPACING, VISIT, totals
from mersenne_direct_checks import costs, plan
from mersenne_native_t4 import CROSSOVER_RUN, DIRECT_RUN, inspect_run
from mersenne_prefix_recovery import arithmetic, boundaries
from mersenne_proof_power import proof_points, service


@dataclass(frozen=True)
class Cost:
    clean: float
    alarm: float  # Expected total time conditional on one uniform fault.

    def seconds(self, incidence):
        return self.clean + incidence*(self.alarm - self.clean)

    def crossing(self, other):
        slope = other.alarm-other.clean - (self.alarm-self.clean)
        return (self.clean-other.clean)/slope if slope > 0 else float("inf")


GCD = 196.405363191
CPU = .7898870833
POINTS = proof_points(EXPONENT, 10)
LENGTHS = Counter(b-a for a, b in pairwise([0]+POINTS))


class Rates:
    """All prices in seconds. The original T4 receipt supplies both reference rates."""

    def __init__(self, long_run, short_run, pairs=range(8)):
        starts, blocks, _, reads, checks = long_run
        self.ordinary, self.triple = [totals(long_run, i, projected=True, pairs=pairs)/1000
                                      for i in (0, 1)]
        self.fixed = (starts[0][0]+starts[0][2]+reads[0]+sum(checks[0][0]))/1000
        self.check = (reads[1]+sum(map(sum, checks[1])))/1000
        self.copy = starts[1][2]/1000
        self.probes = [(sum(row)+reads[1])/1000 for row in checks[1]]
        self.read = (reads[1]+checks[1][0][1])/1000
        self.mul = mean(row[1] for row in short_run[1][2] if row[1])/1000
        square = [mean(rows[j*VISIT+k][0] for j in pairs for k in range(VISIT))/SPACING/1000
                  for rows in blocks]
        self.square = square[1]
        first = EXPONENT/1024 - 371*SPACING
        self.start = (starts[1][0]+starts[1][1]*first/FIRST+starts[1][2])/1000
        self.update = mean(blocks[1][i][1] for j in pairs for i in range(j*VISIT, (j+1)*VISIT)
                           if blocks[1][i][1])/1000
        self.gap = (self.triple-self.check-self.start+self.update)/371
        self.setup = (starts[1][0]+starts[1][2]+reads[1]+sum(row[1] for row in checks[1]))/1000
        work = sum(count*arithmetic(t) for t, count in LENGTHS.items())/1024
        self.eq = (self.triple-self.setup)/work
        proof, cpu = service(10, (POINTS[0], 1013, 7), 0, square[0], CPU)
        self.common = proof+cpu+(GCD-180)*11

    @lru_cache(maxsize=2048)
    def replay(self, length, steps, retry):
        if retry is None:
            return self.fixed + (self.ordinary-self.fixed)*steps/length
        gpu = self.setup + self.eq*arithmetic(steps)
        host = self.setup + CPU*steps
        return (1+retry)*gpu + retry**2*host

    def probe(self, stride, first):
        if stride == SPACING:
            return self.probes[0]
        _, squares, products = plan(stride, 0, first)
        return self.read + squares*self.square + (products+1)*self.mul

    def days(self, seconds, *, terminal=True):
        return (seconds*1024+self.common+(GCD if terminal else 0))/86400


def deferred(rates, length, parts, retry=None):
    edges = boundaries(length, parts)
    clean = rates.triple+(parts-1)*rates.copy
    probe = (parts.bit_length()-1)*rates.probes[0]+rates.probes[1]
    replay = sum((b-a)*rates.replay(length, length-a, retry) for a, b in pairwise(edges))
    return Cost(clean, clean+probe+replay/length)


def resets(rates, length, parts, spacing=SPACING):
    edges = boundaries(length, parts)
    # Each segment is its own checked span, including long initial shifts.
    clean = 0
    for a, b in pairwise(edges):
        squares, products = costs(b-a, spacing)
        clean += rates.setup+rates.eq*(b-a+squares+1.5*products)
    alarm = sum((b-a)*rates.replay(length, b-a, None) for a, b in pairwise(edges))
    return Cost(clean, clean+alarm/length)


def early(rates, length, parts, stride, subdivisions=1, retry=None, extra_seconds=0):
    """Alarm checks stop the initial attempt. Charge a fresh suffix from the last good cut."""
    edges = boundaries(length, parts*subdivisions)
    first = length-371*SPACING
    assert 2 <= parts and first <= stride and SPACING % stride == 0
    assert subdivisions >= 1 and subdivisions & (subdivisions-1) == 0
    coarse = stride == SPACING
    probe = rates.probe(stride, first)
    copy = rates.copy if coarse and subdivisions == 1 else rates.copy*4/3
    remaining = rates.check-rates.probes[0]
    bisection = (subdivisions.bit_length()-1)*rates.probes[0]
    alarm = 0
    for j, (start, end) in enumerate(pairwise(edges)):
        group = j//subdivisions + 1
        stop = edges[group*subdivisions]
        prior = min(group, parts-1)
        last_probe = edges[prior*subdivisions]
        extra = ((last_probe-first)//SPACING)*(SPACING//stride-1)
        copies = group*subdivisions-1
        monitoring = extra*(rates.mul+extra_seconds) + prior*probe + copies*copy
        gaps = (stop-first)//SPACING
        spent = rates.start + gaps*rates.gap - rates.update + monitoring
        if stop == length:
            spent += rates.check
        repair = rates.replay(length, length-start, retry) + bisection
        if start:
            # An interior candidate already paid for row zero during bisection.
            cached = coarse or j % subdivisions != 0
            repair += remaining if cached else rates.check
        alarm += (end-start)*(spent+repair)
    return Cost(rates.triple+monitoring, alarm/length)


def average(policy, rates, *args, **kwargs):
    costs = [(count, policy(rates, length, *args, **kwargs)) for length, count in LENGTHS.items()]
    return Cost(sum(k*c.clean for k, c in costs)/1024, sum(k*c.alarm for k, c in costs)/1024)


def show(name, cost):
    print(name, "clean + q times increment", f"{cost.clean:.6f} {cost.alarm-cost.clean:.6f}",
          "at 1%,5%,10%", *(f"{cost.seconds(q):.6f}" for q in (.01, .05, .10)))


def comparison():
    with redirect_stdout(io.StringIO()):
        long_run = inspect_run(CROSSOVER_RUN)
        short_run = inspect_run(DIRECT_RUN)
    rates = Rates(long_run, short_run)
    length = POINTS[0]
    print("full and ordinary", rates.triple, rates.ordinary, "full check", rates.check,
          "probe", rates.probes, "mul", rates.mul)
    d8 = deferred(rates, length, 8)
    d16 = deferred(rates, length, 16)
    coarse = early(rates, length, 8, 1024)
    show("deferred 8", d8)
    show("deferred 16", d16)
    show("resets 8", resets(rates, length, 8))
    spacings = {b: resets(rates, length, 8, b) for b in range(32, 1025, 32)}
    best_spacing = min(spacings, key=lambda b: spacings[b].clean)
    show(f"resets 8 spacing {best_spacing}", spacings[best_spacing])
    show("ordinary early 8", coarse)
    print(f"early 8 beats deferred 8 at {coarse.crossing(d8):.5%}")
    for stride in (512, 256):
        c = early(rates, length, 8, stride)
        show(f"early 8 stride {stride}", c)
        count = (371*7//8)*(SPACING//stride-1)
        print("tolerated cost per extra sample ms", (coarse.clean-c.clean)*1000/count)
    show("early 8 stride 256 x4", early(rates, length, 8, 256, 4))

    settings = list(product(range(2, 13), (256, 512), (1, 2, 4, 8)))
    candidates = {p: early(rates, length, *p) for p in settings}
    best = min(candidates, key=lambda p: candidates[p].crossing(d16))
    print("first crossover vs deferred 16", best, f"{candidates[best].crossing(d16):.5%}")
    for q in (.01, .05, .10):
        best = min(candidates, key=lambda p: candidates[p].seconds(q))
        print("best at", q, best, f"{candidates[best].seconds(q):.6f}", "deferred 32",
              f"{deferred(rates, length, 32).seconds(q):.6f}")

    # Fixed low-memory configuration. Use every native span and both clocks.
    config = (8, 256, 4)
    print("all spans, fixed", config, "ordinary days", rates.days(rates.ordinary, terminal=False))
    for retry in (None, 0, .05, .10):
        late = average(deferred, rates, 16, retry)
        fast = average(early, rates, *config, retry)
        print("retry", retry, f"crossover {fast.crossing(late):.5%}")
        for q in (0, .01, .05, .10):
            a = rates.days(late.seconds(q))
            b = rates.days(fast.seconds(q))
            print(f"q {q:.0%}, days {a:.6f} {b:.6f}, saving {1-b/a:.5%}, speedup {a/b:.6f}")
    for pairs in (range(4), range(4, 8)):
        subset = Rates(long_run, short_run, pairs)
        late = average(deferred, subset, 16, .05)
        fast = average(early, subset, *config, .05)
        print("half", pairs, f"crossover {fast.crossing(late):.5%}")
    late = average(deferred, rates, 16, .05)
    fast = average(early, rates, *config, .05)
    extra = average(early, rates, *config, .05, extra_seconds=.001)
    q = .05
    advantage = late.seconds(q)-fast.seconds(q)
    # Missed pairs in the small controls required a full retry. Include the
    # final prefix search and the attempted certification of the previous cut.
    full_retry = sum(n*rates.replay(t, t, .05) for t, n in LENGTHS.items())/1024
    missed = fast.clean + 2*rates.probes[0] + rates.check + full_retry
    print(f"extra ms at break-even {advantage/(extra.seconds(q)-fast.seconds(q)):.4f}",
          f"extra alarms at break-even {advantage/(fast.alarm-fast.clean):.5%}",
          f"missed fraction at break-even {advantage/(q*(missed-fast.alarm)):.5%}")


if __name__ == "__main__":
    comparison()
