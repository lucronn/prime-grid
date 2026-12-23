"""Compare selective quartic sieve depths at fixed probability floors and release bins."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import ceil, isqrt
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz

import prime_norm_window_wheel_quarticemitcost as emit
import prime_norm_window_wheel_quarticopening as opening
import prime_norm_window_wheel_quarticrampcheck as check

flow = opening.flow
queue = opening.queue
ENDS = queue.ENDS
SIZES = [4*queue.q.last(end-1)-1 for end in ENDS]
ORIGINAL = (216, 220, 240, 240, 240, 240, 244, 244)  # in quarters of a bit
SHALLOW = opening.totals()
DEBITS = queue.cost.fifo.LOSS


def intervals():
    for i, pair in enumerate(opening.PAIRS):
        if not i or queue.DEPTHS[i] != queue.DEPTHS[i-1]:
            yield pair
        else:
            yield tuple(x-y for x,y in zip(pair, opening.PAIRS[i-1], strict=True))


CELLS = tuple(intervals())
assert tuple(map(sum, zip(*CELLS))) == (9306635, 8790679)


@cache
def service(m):
    root = isqrt(isqrt(1 << m))
    limit = root + (root**4 < 1 << m)
    assert (limit-1)**4 < 1 << m <= limit**4
    count = ceil(limit/(D(limit).ln()-D("1.1")))
    return count, 5*limit


@cache
def hazard(m, i):
    depth = D(m)/4
    base = 1-depth*queue.q.EULER/(SIZES[i]+2)
    rational = 1-depth*check.EULER.exp()/(SIZES[i]+2)
    return base, -base.ln(), rational, -rational.ln()


def envelope(mean, quota, first):
    gap = mean-quota
    d = (gap**2+100*mean).sqrt()
    y = first*quota
    c = (y.exp()-1-y)/quota**2
    point = D(quota)
    if first > 2*c*d:
        point = min(point, d/(1-2*c*d/first))
    scale = point*(first+c*point)/(point+d)**2
    return scale*(100*mean+(d-gap)**2)


@dataclass(frozen=True)
class Stream:
    rows: tuple
    pairs: tuple
    failure: D
    excess: D
    rational: D
    penalties: tuple


@cache
def stream(m, start, stop):
    """Omit only release eight's varying slot count from the failure products."""
    depth = D(m)/4
    first = hazard(m, start)[1]
    rows, pairs = [], []
    previous = raw = deep = 0
    failure = rational = D(1)
    excess = D(0)
    penalties = [D(0), D(0)]
    for i in range(start, stop):
        raw += CELLS[i][0]
        deep += CELLS[i][1]
        quota = 4*92*153*raw//(1000*m)
        assert previous < quota and quota*depth <= D("16.2")*deep
        assert 18*deep >= D("15.3")*raw
        slots = quota-previous
        previous = quota
        base, h, other, step = hazard(m, i)
        assert hazard(m, start)[3]*quota < 1
        if i < 7:
            failure *= base**slots
            rational *= other**slots
        mean = D("15.3")*raw/depth
        excess += h/first*envelope(mean, quota, first)
        for j, supply in enumerate((mean, D("16.2")*deep/depth)):
            penalties[j] += check.rational_bound(supply, quota, step, D(100))[0]
        rows.append((depth, ENDS[i], slots, quota))
        pairs.append((raw, deep))
    return Stream(tuple(rows), tuple(pairs), failure, excess, rational, tuple(penalties))


def split(key):
    start = 0
    for stop in range(1, len(key)+1):
        if stop == len(key) or key[stop] != key[start]:
            yield stream(key[start], start, stop)
            start = stop


def sorted_failure(terms):
    ordered = []
    for failure, loss in terms:
        cap = 1/failure-1
        if cap:
            ordered.append((min(loss/cap, D(1)), failure, min(loss, cap)))
    total = D(1)
    for _, failure, loss in sorted(ordered, reverse=True):
        total = (total+loss)*failure
    return total


def toy_check():
    grid = list(product(map(D, (".6", ".9", "1")), map(D, ("0", ".08", ".2"))))
    count = 0
    for terms in combinations_with_replacement(grid, 4):
        best = D(1)
        for order in permutations(terms):
            value = D(1)
            for failure, loss in order:
                value = min((value+loss)*failure, value*failure+1-failure)
            best = min(best, value)
        assert abs(best-sorted_failure(terms)) < D("1e-50")
        count += 1
    print("Four-stream permutation controls", count)


def evaluator(key, streams):
    prefix = [(part.failure, part.excess) for part in streams[:-1]]
    last = streams[-1]
    base, _, other, _ = hazard(key[-1], 7)
    rational = [D(1), D(1)]
    for part in streams:
        for i in range(2):
            rational[i] = (rational[i]+part.penalties[i])*part.rational
    debit = D(".002002")+D(2)**78*D(-80).exp()

    def scores(slots):
        terms = [*prefix, (last.failure*base**slots, last.excess)]
        fail = sorted_failure(terms)
        remaining = other**slots
        return (1-DEBITS-fail, *(1-debit-value*remaining for value in rational))

    return scores


@dataclass(frozen=True)
class Offer:
    key: tuple
    slots: int
    scores: tuple
    count: int
    work: int

    def plan(self):
        parts = list(split(self.key))
        rows = [row for part in parts for row in part.rows]
        depth, end, capacity, quota = rows[-1]
        assert 0 < self.slots <= capacity
        rows[-1] = (depth, end, self.slots, quota)
        return rows, [pair for part in parts for pair in part.pairs]


def candidate(key, floors):
    parts = list(split(key))
    scores = evaluator(key, parts)
    rows = [row for part in parts for row in part.rows]
    low, high = 0, rows[-1][2]

    def passed(n):
        margins = [x-y for x,y in zip(scores(n), floors, strict=True)]
        if abs(min(margins)) < D("1e-44"):
            assert key == ORIGINAL and n == 227801
            return True
        return min(margins) >= 0

    if not passed(high):
        return None
    while high-low > 1:
        mid = (low+high)//2
        if passed(mid):
            high = mid
        else:
            low = mid
    assert not passed(high-1) and passed(high)
    uses = [row[2] for row in rows[:-1]]+[high]
    work = sum(n*size for n,size in zip(uses, SIZES, strict=True))
    return Offer(key, high, scores(high), sum(uses), work)


def verify(offer, floors):
    plan, pairs = offer.plan()
    below = plan.copy()
    depth, end, slots, quota = below[-1]
    below[-1] = (depth, end, slots-1, quota)
    for rows in (plan, below):
        scores = opening.frontier.scores(rows, SHALLOW, pairs)
        fast = evaluator(offer.key, list(split(offer.key)))(rows[-1][2])
        assert max(abs(a-b) for a,b in zip(scores, fast, strict=True)) < D("1e-48")
        assert all(a >= b for a,b in zip(scores, floors, strict=True)) == (rows is plan)
    return tuple(round((a-b)*10**9, 6) for a,b in zip(scores, floors, strict=True))


def inputs(offer):
    counts, generation = map(list, zip(*(service(k) for k in offer.key)))
    rows, _ = offer.plan()
    squares = [size*row[2] for size,row in zip(SIZES, rows, strict=True)]
    assert sum(squares) == offer.work
    return counts, generation, squares


def base_price(offer, cost):
    rate, fixed, slot = cost
    return rate*offer.work+(fixed+offer.count*slot)*flow.SECOND


@cache
def scan_prices(ns):
    """Return the same exact per-phase price for scheduling, pruning and replay."""
    rate = D(str(ns))
    ticks = rate*flow.TICKS
    if not rate.is_finite() or rate <= 0 or ticks != int(ticks):
        raise ValueError("screening ns must be positive and representable in scheduler ticks")
    return rate, tuple(int(ticks)*width for width in queue.WIDTH)


def bound(offer, cost, *, ns=queue.CLOCK):
    _, widths = scan_prices(ns)
    count, generation = service(offer.key[0])
    startup = generation*flow.TICKS+count*(flow.SETUP+widths[0])
    return base_price(offer, cost)+startup


def replay_price(offer, cost, ns, mask, calls):
    """Rebuild each physical interval's duration without backward cuts."""
    rate, fixed, slot = cost
    counts, generation, squares = inputs(offer)
    stages = [D(g) for g in generation]
    for i,n in enumerate(counts):
        if (mask | (mask << 1)) & (1 << i):
            stages[i] += 100*n
    for (i,j),amount in calls.items():
        length = ENDS[j]-(ENDS[i-1] if i else 0)
        stages[i] += amount*(10000+length*4096*ns)
    ready = finish = D(0)
    for duration, units in zip(stages, squares, strict=True):
        ready += duration*flow.TICKS
        finish = max(ready, finish)+units*rate
    return finish+(fixed+offer.count*slot)*flow.SECOND, ready


def quote(offer, cost, *, ns=queue.CLOCK):
    ns, _ = scan_prices(ns)
    _, _, optimum = flow.schedules(ns, cost[0], *inputs(offer))
    delay, cpu, mask, joined, calls = optimum
    price, ready = replay_price(offer, cost, ns, mask, calls)
    assert ready == cpu
    assert price == base_price(offer, cost)+delay
    return price, cpu, mask, joined, calls


def startup_incumbent(offers, cost, *, ns=queue.CLOCK):
    """Look for a cheap incumbent before optimizing nonbinding startup plans."""
    _, widths = scan_prices(ns)
    for offer in offers:
        counts, generation, squares = inputs(offer)
        work = [n*cost[0] for n in squares]
        fixed = [g*flow.TICKS for g in generation]
        free = flow.cuts(counts, widths, fixed, work, flow.SETUP)
        if flow.backward(free[0], free, widths, counts, flow.SETUP, 127) is None:
            continue
        # Any dispatch on pass one exceeds this target by itself.
        for mask in range(0, 128, 2):
            fees = flow.fees(mask, counts)
            with_fees = [a+b for a,b in zip(fixed, fees, strict=True)]
            cuts = flow.cuts(counts, widths, with_fees, work, flow.SETUP)
            if flow.backward(free[0], cuts, widths, counts, flow.SETUP, mask) is not None:
                return offer
    return offers[0]


def search(offers, cost, quotes, *, ns=queue.CLOCK):
    """Share quotes between searches at a common GPU cost and screening rate."""
    ns, widths = scan_prices(ns)

    def price_for(offer):
        saved = quotes.get(offer.key)
        # A different screening rate necessarily changes the CPU clock of
        # the saved physical calls. Reprice before using a cached pruning bound.
        if saved is None or saved[:2] != replay_price(offer, cost, ns, saved[2], saved[4]):
            quotes[offer.key] = quote(offer, cost, ns=ns)
        return quotes[offer.key][0]

    ordered = sorted(offers, key=lambda o: bound(o, cost, ns=ns))
    initial = startup_incumbent(ordered, cost, ns=ns)
    best = price_for(initial), initial
    tried = Counter()
    for offer in ordered:
        if bound(offer, cost, ns=ns) >= best[0]:
            break
        counts, generation, squares = inputs(offer)
        costs = [g*flow.TICKS for g in generation]
        work = [s*cost[0] for s in squares]
        cut = flow.cuts(counts, widths, costs, work, flow.SETUP)
        limit = ceil(best[0]-base_price(offer, cost))-1
        if flow.backward(limit, cut, widths, counts, flow.SETUP, 127) is None:
            tried["free dispatch rejected"] += 1
            continue
        tried["competing quotes"] += 1
        price = price_for(offer)
        if price < best[0]:
            best = price, offer
    return best, dict(tried)


CERTIFICATES = {
    0: (0, 0, 10000, 5776, 4601, 0, 0, 0),
    5: (0, 10000, 4748, 9711, 3428, 911, 403, 0),
    10: (0, 0, 5867, 4615, 4349, 0, 0, 0),
    "control": (0, 10000, 9740, 4936, 2612, 0, 0, 0),
    "fused": (0, 10000, 9391, 5001, 3963, 0, 0, 0),
    "adjusted": (0, 10000, 10000, 6412, 5734, 301, 0, 0),
}


def construction(offer, cost, pct, *, ns=queue.CLOCK):
    ns, widths = scan_prices(ns)
    counts, generation, squares = inputs(offer)
    fractions = CERTIFICATES[pct]
    mask = sum(1 << i for i, part in enumerate(fractions) if part)
    joined = [n*b//10000 for n,b in zip(counts, fractions, strict=True)]
    ranges = flow.shortest(counts, joined)
    fees = flow.fees(mask, counts)
    fixed = [g*flow.TICKS+d for g,d in zip(generation, fees, strict=True)]
    work = [s*cost[0] for s in squares]
    delay, prefix, calls, _ = flow.replay_spans(ranges, counts, widths, fixed, work, flow.SETUP)
    assert delay == prefix[0] and delay+base_price(offer, cost) == bound(offer, cost, ns=ns)
    for i,n in enumerate(counts):
        assert sum(amount for (a,b),amount in calls.items() if a <= i <= b) == n
        clipped = [min(n-1, m) for m in counts]
        _, early, _, _ = flow.replay_spans(ranges, clipped, widths, fixed, work, flow.SETUP)
        assert all(u <= v for u,v in zip(early, prefix, strict=True))
    cuts = [(v-sum(work[:i]))/flow.YEAR for i,v in enumerate(prefix)]
    print("Certificate, CPU years, cuts", pct, round(prefix[-1]/flow.YEAR, 6), [round(x, 5) for x in cuts])
    return mask, calls


def sensitivity(offer, floors):
    plan, _ = offer.plan()
    for change in ({"rate":D(".99")}, {"thinning":D(".88")}, {"variance":D(200)}):
        print("Sensitivity", change, round(queue.cost.verify(SHALLOW, plan, **change)[0], 12))
    parts = list(split(offer.key))
    fractional = {}
    for i, part in enumerate(parts):
        depth, end, slots, quota = part.rows[0]
        if depth % 1:
            assert len(part.rows) == 1 and end != ENDS[-1]
            mean = D("15.3")*part.pairs[0][0]/depth
            fractional[i] = depth, end, slots, quota, mean
    assert fractional
    terms = [(p.failure, p.excess) for p in parts]
    terms[-1] = (terms[-1][0]*hazard(offer.key[-1], 7)[0]**offer.slots, terms[-1][1])

    def reduced(loss):
        for i, (depth, end, slots, quota, mean) in fractional.items():
            base = 1-(1-loss)*depth*queue.q.EULER/(4*queue.q.last(end-1)+1)
            terms[i] = (base**slots, envelope(mean, quota, -base.ln()))
        return 1-DEBITS-sorted_failure(terms)

    assert abs(reduced(D(0))-offer.scores[0]) < D("1e-48")
    for goal in (floors[0], D(".5")):
        lo, hi = D(0), D(".01")
        for _ in range(50):
            mid = (lo+hi)/2
            if reduced(mid) >= goal:
                lo = mid
            else:
                hi = mid
        assert reduced(lo) >= goal > reduced(hi)
        print("Fractional rate miss ppm at", round(goal, 15), round(hi*10**6, 8))


def draw_samples(keys, seeds=(20261221411, 20261222411), exclude=()):
    controls = queue.even.reference.SMALL
    sample = list(controls)
    selected = {m:set() for m in keys}
    for seed in seeds:
        rng = Random(seed)
        for m in sorted(selected):
            upper = service(m)[1]//5
            lower = ((upper+1)//2) | 1
            stop = len(sample)+8
            while len(sample) < stop:
                p = rng.randrange(lower, upper, 2)
                if p not in sample and fmpz(p).is_prime():
                    sample.append(p)
                    selected[m].add(p)
    assert all(len(group) == 16 for group in selected.values())
    earlier = {seed:queue.DEPTHS for seed in (*queue.dual.margin.SEEDS, *queue.dual.SEEDS,
               *queue.SEEDS, 20261220681, 20261220682, 20261221410, 20261222410)}
    for seed in (*range(20261220560, 20261220576), *range(20261220601, 20261220665)):
        earlier[seed] = (56, 60)
    for seed in (20261220683, 20261220684):
        earlier[seed] = [k-1 for k in queue.DEPTHS]
    for seed in (20261223410, 20261224410, 20261220761, 20261220762):
        earlier[seed] = (54, 55, 60, 61)
    fresh = set(sample)-set(controls)
    assert fresh.isdisjoint(exclude)
    for seed, depths in earlier.items():
        assert fresh.isdisjoint(queue.even.draw(depths, seed))
    return sample, selected


def physical(policies, cost=None, seeds=(20261221411, 20261222411), exclude=(), *,
             costs=None, ns=queue.CLOCK):
    """Time one shared panel, allowing a different GPU rate for each policy."""
    phase_ns, _ = scan_prices(ns)
    assert (cost is None) != (costs is None)
    if costs is None:
        costs = [cost]*len(policies)
    windows = {(i,j) for _,_,calls in policies for left,j in calls for i in range(left,j+1)}
    layouts = [()] + [(i,j) for i,j in sorted(windows) if i < j]
    keys = {m for offer,_,_ in policies for m in offer.key}
    sample, selected = draw_samples(keys, seeds, exclude)
    controls = queue.even.reference.SMALL
    visits = [(p,t) for p in sample for t in range(1 if p in controls else 3)]
    observations = []
    hits = {}
    with TemporaryDirectory(prefix="quarticsteps-") as temp:
        executable = queue.even.compile_binary(Path(temp), "dualtime")
        for pair in layouts:
            partition = [(i,i) for i in range(8) if not pair or not pair[0] <= i <= pair[1]]
            if pair:
                partition.append(pair)
                partition.sort()
            ends = [ENDS[j] for i,j in partition]
            data = [str(len(ends)), " ".join(map(str, ends)), *map(str, sample)]
            output = queue.even.read_output(executable, data)
            for line, (p,t) in zip(output, visits, strict=True):
                tag, *values = line.split()
                prime, trial, count, scalar, whole, *times = map(int, values)
                assert tag == "time" and (prime, trial) == (p,t)
                assert min(scalar, whole, *times) > 0 and hits.setdefault(p, count) == count
                observations.extend((p, win, duration) for win,duration in zip(partition, times, strict=True))
    assert all(hits[p] > 0 for p in controls)
    print("Layouts, primes, checks, control hits", layouts, len(sample)-len(controls),
          len(visits)*len(layouts), [hits[p] for p in controls])
    elapsed = []
    for (offer, mask, calls), cost in zip(policies, costs, strict=True):
        needed = {(i,j) for a,j in calls for i in range(a,j+1)}
        peaks = {win:0 for win in needed}
        fractions = []
        for p,win,duration in observations:
            i,j = win
            if win in needed and p in selected[offer.key[i]]:
                peaks[win] = max(peaks[win], duration)
                fractions.append(duration/(queue.SETUP+phase_ns*sum(queue.WIDTH[i:j+1])))
        assert min(peaks.values()) > 0
        counts, generation, squares = inputs(offer)
        stages = [g*flow.TICKS+d for g,d in zip(generation, flow.fees(mask, counts), strict=True)]
        for (i,j),amount in calls.items():
            peak = max(peaks[start,j] for start in range(i,j+1))
            stages[i] += amount*(queue.SETUP+peak)*flow.TICKS
        cpu = gpu = 0
        for stage,units in zip(stages, squares, strict=True):
            cpu += stage
            gpu = max(cpu, gpu)+units*cost[0]
        serial = (cost[1]+offer.count*cost[2])*flow.SECOND
        elapsed.append((gpu+serial)/flow.YEAR)
        print("Mask, visits, peak fraction, misses, CPU and elapsed", mask, len(fractions),
              round(max(fractions), 6), sum(f > 1 for f in fractions),
              round(cpu/flow.YEAR, 5), round(elapsed[-1], 5))
        print("Peak measured ns", [(i+1,j+1,t) for (i,j),t in sorted(peaks.items())])
    return elapsed


def fused_comparison(origin, integer, tails, winners, measure, floors):
    with redirect_stdout(None):
        prices = dict(emit.prices())
    elapsed = {}
    for name in ("control", "adjusted", "fused"):
        rate, fixed, slot = prices[name]
        cost = (round(rate*flow.SECOND), fixed, slot)
        quotes = {ORIGINAL:quote(origin, cost)}
        reference = quotes[ORIGINAL][0]
        print("Measured arm, ms, reference years", name, round(1000*rate, 9), round(reference/flow.YEAR, 6))
        for label, pool in (("integer", integer), ("quarters", tails.values())):
            (price, offer), tried = search(pool, cost, quotes)
            winners[offer.key] = offer
            print(name, label, tuple(k/4 for k in offer.key), "years, saved, %, factor",
                  round(price/flow.YEAR, 6), round((reference-price)/flow.YEAR, 6),
                  round(100*(1-price/reference), 7), round(reference/price, 8), tried)
        elapsed[name] = price
        construction(offer, cost, name)
        assert price == bound(offer, cost)
        _, cpu, mask, joined, calls = quotes[offer.key]
        print("Mask, joins, physical calls", mask, joined, sorted(calls.items()))
        print("Slots, squares, scores", offer.count, offer.work, *(round(x, 15) for x in offer.scores))
        print("CPU, delay, primary, other years", round(cpu/flow.YEAR, 6),
              round((price-base_price(offer, cost))/flow.YEAR, 6),
              round(offer.work*cost[0]/flow.YEAR, 6), round((fixed+offer.count*slot)/queue.q.YEAR, 6))
        if name == "fused":
            assert round(reference/flow.YEAR, 2) == D("282128.66")
            print("Fused plan and counts", *offer.plan())
            sensitivity(offer, floors)
            if measure:
                _, chosen = draw_samples(set(ORIGINAL) | {236,242})
                earlier = set.union(*chosen.values())
                _, _, old_mask, _, old_calls = quotes[ORIGINAL]
                physical([(origin, old_mask, old_calls), (offer, mask, calls)], cost,
                         seeds=(20261223411, 20261224411), exclude=earlier)
    base = elapsed["control"]
    result = elapsed["fused"]
    print("Optimized fused vs control, saved years, %, factor", round((base-result)/flow.YEAR, 6),
          round(100*(1-result/base), 7), round(base/result, 8))


def main(measure, fused):
    toy_check()
    old = [(54, 1, 97100, 97100), (55, 2, 95313, 95313), *queue.FROZEN[2:-1],
           (61, 26, 227801, 642532)]
    floors = opening.frontier.scores(old, SHALLOW, opening.PAIRS)
    print("Floors", *(round(y, 15) for y in floors))
    assert round(floors[0], 15) == D(".500087571660563")
    tails = {}
    representatives = {}
    for tail in combinations_with_replacement(range(236, 245), 6):
        key = ORIGINAL[:2]+tail
        offer = candidate(key, floors)
        if offer:
            tails[key] = offer
            representatives.setdefault(len(set(key)), offer)
    print("Feasible tails, stream counts", len(tails), Counter(len(set(k)) for k in tails))
    origin = tails[ORIGINAL]
    assert origin.plan() == (old, opening.PAIRS) and origin.work == 724470035609747
    shifts = []
    for drop in range(37):
        offer = candidate(tuple(m-4*drop for m in ORIGINAL), floors)
        if offer:
            shifts.append(offer)
    integer = [o for o in tails.values() if all(m%4 == 0 for m in o.key)]
    uniform = [o for o in tails.values() if len(set(o.key[2:])) == 1]
    print("Integer, uniform, feasible shift counts", len(integer), len(uniform), len(shifts))
    print("Shift quarters at first pass", [o.key[0] for o in shifts])
    winners = {o.key:o for o in [origin, *representatives.values()]}
    prices = opening.price_inputs()
    for pct in (0, 5, 10):
        cost = opening.charges(prices, pct)
        quotes = {ORIGINAL: quote(origin, cost)}
        reference = quotes[ORIGINAL][0]
        if pct == 0:
            assert round(reference/flow.YEAR, 5) == D("290198.08920")
        print("Primary cut %, original years", pct, round(reference/flow.YEAR, 6))
        for label, pool in (("shift", shifts), ("uniform", uniform), ("integer", integer),
                            ("quarters", tails.values())):
            (price, offer), tried = search(pool, cost, quotes)
            _, cpu, mask, joins, calls = quotes[offer.key]
            winners[offer.key] = offer
            print(label, tuple(k/4 for k in offer.key), "total, CPU years, saved %, factor",
                  round(price/flow.YEAR, 6), round(cpu/flow.YEAR, 5),
                  round(100*(1-price/reference), 7), round(reference/price, 8), tried)
            if label == "quarters":
                print("CPU delay, primary, other years", round((price-base_price(offer, cost))/flow.YEAR, 6),
                      round(offer.work*cost[0]/flow.YEAR, 6),
                      round((cost[1]+cost[2]*offer.count)/queue.q.YEAR, 6))
                print("Mask, joins, physical calls", mask, joins, sorted(calls.items()))
                print("Plan, pairs", *offer.plan())
                print("Slots, squares, scores", offer.count, offer.work, *(round(x, 15) for x in offer.scores))
                schedule = construction(offer, cost, pct)
                assert price == bound(offer, cost)
                if not pct:
                    sensitivity(offer, floors)
                    if measure and not fused:
                        rows = old
                        with redirect_stdout(None):
                            prior = opening.simple_calls(rows, cost)
                        physical([(origin, 30, prior), (offer, *schedule)], cost)
    if fused:
        fused_comparison(origin, integer, tails, winners, measure, floors)
    for key, offer in winners.items():
        print("Verified, minus one margins in billionths", key, *verify(offer, floors))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--physical", action="store_true", help="repeat the requested pair of CPU samples")
    parser.add_argument("--emit", action="store_true", help="include the later fused T4 receipts")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 60
        main(args.physical, args.emit)
