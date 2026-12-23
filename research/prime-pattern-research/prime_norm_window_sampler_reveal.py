"""Adaptive first hits with independent synthetic phases and a masked-evidence control."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx

from prime_norm_window_sampler_laddercost import bands, calendar, envelope
from prime_norm_window_sampler_thin import errors, rates

SIZE = 2**18
START = 187391
WIDTH = 512
FIRST = 10
N = 768*16384


def sample(stop, seed):
    """Draw only events on the current live subset of one synthetic window."""
    rng = np.random.default_rng(seed)
    chosen = {}
    trace = []
    proposals = 0
    live = np.arange(WIDTH)
    for bit in range(FIRST, stop):
        if not len(live):
            break
        base = 1 << bit
        # Successes of independent Bernoulli(len(live)/base) trials.
        d = base-1
        events = {}
        while True:
            d += int(rng.geometric(len(live)/base))
            if d >= 2*base:
                break
            proposals += 1
            if rng.integers(d) < base:
                events[d] = int(live[rng.integers(len(live))])
        counts = np.bincount(list(events.values()), minlength=WIDTH)
        trace.append((live, counts))
        live = live[counts[live] == 0]
        chosen[base] = events
    return trace, chosen, proposals


def extend(rng, ds, live, events):
    """Conditionally fill all unused phases for the independent timeline check."""
    ranks = rng.integers(ds-len(live))
    offsets = ranks+np.searchsorted(live-np.arange(len(live)), ranks, side="right")
    for period, slot in events.items():
        offsets[period-ds[0]] = slot
    return (offsets+START) % ds


def timeline(ds, phase):
    """Materialize every pulse on the whole time axis."""
    repetitions = (SIZE-1-phase)//ds+1
    ends = np.cumsum(repetitions)
    first = ends-repetitions
    shifts = np.arange(ends[-1])-np.repeat(first, repetitions)
    ticks = np.repeat(phase, repetitions)+shifts*np.repeat(ds, repetitions)
    return np.bincount(ticks, minlength=SIZE)


def full(stop, seed, coupled=None, selected_only=False):
    rng = np.random.default_rng(seed)
    live = np.arange(WIDTH)
    trace = []
    for bit in range(FIRST, stop):
        if not len(live):
            break
        base = 1 << bit
        ds = np.arange(base, 2*base)
        if coupled is None:
            phase = rng.integers(ds)
        else:
            phase = extend(rng, ds, live, coupled[base])
        if selected_only:
            local = (phase-START) % ds
            counts = np.bincount(local[local < WIDTH], minlength=WIDTH)
        else:
            counts = timeline(ds, phase)[START:START+WIDTH]
        trace.append((live, counts))
        live = live[counts[live] == 0]
    return trace


def verify(left, right):
    for (a, hits), (b, expected) in zip(left, right, strict=True):
        assert np.array_equal(a, b)
        assert np.array_equal(hits[a], expected[b])
    return sum(len(row) for row, _ in left)


def labels(trace):
    result = np.full(WIDTH, -1)
    for bit, (live, counts) in enumerate(trace, FIRST):
        result[live[counts[live] > 0]] = bit
    return result


def timing():
    checked = blanks = changed = 0
    for stop in (13, 16, 19):
        times = []
        for seed in range(7):
            t0 = process_time()
            trace, events, proposals = sample(stop, seed)
            t1 = process_time()
            direct = full(stop, seed+100, selected_only=True)
            t2 = process_time()
            dense = full(stop, seed+100)
            t3 = process_time()
            times.append((t1-t0, t2-t1, t3-t2))
            # Complete the lazy window and independently check the same direct seed.
            checked += verify(trace, full(stop, seed+200, events))
            checked += verify(direct, dense)
            blanks += sum(np.count_nonzero(c[a] == 0) for a, c in trace)
            changed += np.count_nonzero(labels(trace) != labels(dense))
            if seed == 0:
                print("stop, periods visited by direct, proposals, pulses, visits, clear",
                      stop, sum(1 << i for i in range(FIRST, FIRST+len(direct))),
                      proposals, sum(map(len, events.values())),
                      sum(len(a) for a, _ in trace), np.count_nonzero(labels(trace) < 0))
        print("median seconds, lazy, direct window, full timeline", *map(median, zip(*times)))
    print("verified visits, negative lazy replies, first-band disagreements", checked, blanks, changed)
    assert 0 < changed < 21*WIDTH


def certificate(table):
    p, _, q, _ = rates(70_000_000, table)

    def success(omitted):
        r = q*omitted.exp()
        chance = p/r
        none = (1-r)**N
        one = N*r*(1-r)**(N-1)
        return chance*one+(1-none-one)*chance*(2-chance)

    lo = arb(".05433586")
    hi = arb(".05433587")
    assert success(lo) > arb(".5") > success(hi)
    assert hi/(-q.log()) < arb(".003643")
    assert hi.exp() < arb("1.05584")
    early = success((arb(".625")/q).log())
    assert early < arb("3.432e-7")
    print("p, q, full success, omitted crossing sides, early", *map(float, (
        p, q, success(arb(0)), success(lo), success(hi), early)))


def deadline(table):
    """Give unused attempts a free first mark, charge only actual gate calls."""
    level = 70_000_000
    q = envelope(level, table)[0]
    theta = arb("1.072372817422421e-7")/q
    time = calendar(2, 0, 1)
    steps = [(u, v, envelope(u, table)[0]) for u, v in bands(level)]
    assert len(steps) == 313
    earlier = arb(1)
    for _, _, survival in steps:
        assert earlier > survival > q
        earlier = survival
    decay = -(1-q).log()
    for price in (800, 1172, 1173):
        cost = mean = arb(".031")
        square = cost**2
        for u, v, survival in steps:
            increase = arb(".010")+arb(price)*(v-u)/10**6
            square += survival*increase*(2*cost+increase)
            cost += increase
            mean += survival*increase
        failure = (mean-q*cost)/(1-q)
        overshoot = (square-q*cost**2)/((1-q)*failure)
        assert 0 < overshoot < cost
        t = (time-2*cost+overshoot)/failure
        # The tangent to the negative binomial CDF dominates zero at zero.
        power = (-decay*t).exp()
        cdf = 1-power*(1+q*t)
        derivative = power*(decay*(1+q*t)-q)
        assert time > 2*cost and t > 2/decay-1/q > 0
        assert derivative > 0 and cdf-t*derivative > 0
        ceiling = theta+theta*(1-theta)*cdf
        print("price, time, full, mean if unmarked, overshoot, qt, two by deadline, ceiling",
              price, *map(float, (time, cost, failure, overshoot, q*t, cdf, ceiling)))
        if price == 1173:
            assert ceiling < arb(".5")
        else:
            assert ceiling > arb(".5")


def queues():
    """Visit every feasible count state on tiny depth queues in every order."""
    checked = 0
    for bits in product(range(2), repeat=12):
        lines = [bits[i:i+4] for i in (0, 4, 8)]
        needed = 2
        minimum = []
        for line in reversed(lines):
            needed = next((n for n in range(5) if sum(line[:n]) >= needed), 5)
            minimum.insert(0, needed)
        states = {(0, 0, 0)}
        while states:
            nxt = set()
            for counts in states:
                if sum(lines[-1][:counts[-1]]) >= 2:
                    assert all(a >= b for a, b in zip(counts, minimum, strict=True))
                    checked += 1
                    continue
                available = [4]+[sum(row[:n]) for row, n in zip(lines[:2], counts[:2])]
                for j in range(3):
                    if counts[j] < available[j]:
                        nxt.add(counts[:j]+(counts[j]+1,)+counts[j+1:])
            states = nxt
    assert checked
    print("reachable two-mark queue endpoints", checked)


def controls():
    completions = 0
    for base in (4, 8):
        for mask in product(range(2), repeat=base-1):
            live = np.flatnonzero(mask)
            if not len(live):
                continue
            for d in range(base, 2*base):
                proposal = Fraction(len(live), base)
                accepted = proposal*Fraction(base, d)
                prob = [Fraction(0)]*d
                for i in live:
                    prob[i] += accepted/len(live)
                for rank in range(d-len(live)):
                    i = rank+np.searchsorted(live-np.arange(len(live)), rank, side="right")
                    prob[i] += (1-accepted)/(d-len(live))
                assert prob == [Fraction(1, d)]*d
                completions += d

    # Two independent gates, with a different first gate chosen using prior sites.
    # Compare literal gate outcomes with exponential-threshold simulation by a
    # uniform discrete ticket for the queried survival probabilities.
    def play(tickets):
        out = []
        for t in tickets:
            reverse = bool(out and out[-1][0])
            if reverse:
                hit = t >= 4
            else:
                hit = t >= 3
            out.append((hit, t < 2))
        return tuple(out)

    def literal(draws):
        out = []
        for x, y in draws:
            reverse = bool(out and out[-1][0])
            hit = y >= 2 if reverse else x >= 1
            out.append((hit, x < 1 and y < 2))
        return tuple(out)

    dice = list(product(range(2), range(3)))
    paths = Counter(literal(row) for row in product(dice, repeat=4))
    assert paths == Counter(play(row) for row in product(range(6), repeat=4))
    for n in range(2, 9):
        for r, theta in product((Fraction(1, 3), Fraction(1, 2)), repeat=2):
            truth = sum(prod(r if v else 1-r for v in word) *
                        (1-(1-theta)**min(2, sum(word))) for word in product(range(2), repeat=n))
            one = comb(n, 1)*r*(1-r)**(n-1)
            assert truth == one*theta+(1-one-(1-r)**n)*theta*(2-theta)
    print("phase cells, adaptive paths, exact binomial checks", completions, sum(paths.values()), 28)


if __name__ == "__main__":
    controls()
    queues()
    timing()
    with ctx.workprec(192):
        table = errors()
        certificate(table)
        deadline(table)
