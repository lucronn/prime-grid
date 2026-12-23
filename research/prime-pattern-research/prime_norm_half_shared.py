"""Shared and independent centered samples for one prime proposal."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, log, prod, sqrt
from random import Random
from time import process_time_ns

from flint import fmpz

from structure import primes_through


WIDTH = 8
BATCH = 8
STARTED = process_time_ns()
PRIMES = tuple(p for p in primes_through(37) if p > 7)
SETUP_NS = process_time_ns()-STARTED
assert len(PRIMES) == 8
PERIOD = prod(PRIMES)


def strikes(anchor, step, p):
    if step % p == 0:
        return range(WIDTH) if anchor % p == 0 else ()
    hit = (-anchor*pow(step, -1, p)) % p
    return (hit,) if hit < WIDTH else ()


def winner(scores, tie):
    best = max(scores)
    return next(i for i in tie if scores[i] == best), scores.count(best)


def delete(hits, tie):
    kept = [i for i in tie if i not in hits]
    return (kept[0] if kept else None), len(kept)


def conventional(anchor, step, tie, primes):
    removed = {i for p in primes for i in strikes(anchor, step, p)}
    return delete(removed, tie), removed


def samples(anchor, step, tie, rng, shared):
    totals = [[0]*WIDTH for _ in range(2)]
    hit = set()
    probes = empty = ones = zero = 0
    peak = 1
    for batch in totals:
        for _ in range(BATCH):
            values = [1]*WIDTH
            for owner in range(1 if shared else WIDTH):
                selected = [p for p in PRIMES if rng.randrange(p) == 0]
                empty += not selected
                probes += len(selected)
                for p in selected:
                    if shared:
                        struck = strikes(anchor, step, p)
                    else:
                        struck = (owner,) if (anchor+owner*step) % p == 0 else ()
                    for i in struck:
                        values[i] *= 1-p
                        hit.add(i)
            for i, value in enumerate(values):
                batch[i] += value
                ones += value == 1
                zero += value == 0
                peak = max(peak, abs(value))
    linear = [a+b for a, b in zip(*totals)]
    paired = [a*b for a, b in zip(*totals)]
    return (winner(linear, tie), winner(paired, tie), delete(hit, tie),
            linear, paired, probes, empty, ones, zero, peak)


@cache
def support():
    points = []
    for size in range(len(PRIMES)+1):
        for selected in combinations(PRIMES, size):
            mass = prod(p-1 for p in PRIMES if p not in selected)
            points.append((selected, mass))
    assert len(points) == 256 and sum(w for _, w in points) == PERIOD
    return points


@cache
def exact(profile):
    """All subset terms on an actual slot with the specified set of hits."""
    first = second = 0
    for selected, weight in support():
        term = prod(1-p for p in selected if p in profile)
        first += weight*term
        second += weight*term**2
    assert first == PERIOD*(not profile)
    assert second == PERIOD*prod(p-1 for p in profile)
    return second//PERIOD


def cross(left, right):
    return sum(w*prod(1-p for p in t if p in left)*prod(1-p for p in t if p in right)
               for t, w in support())


def controls():
    # Outside the promise, make p=11 strike every slot.
    a = next(a for a in range(11) if (127+3360*a) % 11 == 0)
    assert set(strikes(127+3360*a, 3360*11, 11)) == set(range(WIDTH))
    assert cross((11,), (11,)) == 10*PERIOD
    assert cross((11,), (13,)) == 0
    assert cross((11,), (11, 13)) == 0
    assert cross((), ()) == PERIOD
    assert exact((11,))/BATCH > 0
    assert exact((11, 13)) == 120


def row(j, streams, stats, times, results):
    started = process_time_ns()
    inputs, ties, joint, separate, shuffle = streams
    anchor = 127+3360*(128*j+inputs.randrange(32))
    step = 3360*inputs.randint(1, 10)
    tie = list(range(WIDTH))
    ties.shuffle(tie)
    proposal = {"random": (tie[0], WIDTH)}
    times["generation"] += process_time_ns()-started

    started = process_time_ns()
    proposal["full"], removed = conventional(anchor, step, tie, PRIMES)
    times["full"] += process_time_ns()-started

    observations = {}
    for name, rng in (("shared", joint), ("independent", separate)):
        started = process_time_ns()
        data = samples(anchor, step, tie, rng, name == "shared")
        times[name] += process_time_ns()-started
        linear, paired, observed, sums, products, probes, empty, ones, zero, peak = data
        proposal[name+" mean"] = linear
        proposal[name+" pair"] = paired
        proposal[name+" delete"] = observed
        observations[name] = sums, products
        for key, count in (("probes", probes), ("empty", empty), ("ones", ones),
                           ("zero", zero), ("zero mean", sums.count(0)),
                           ("zero pair", products.count(0))):
            stats[name+" "+key] += count
        stats[name+" peak"] = max(stats[name+" peak"], peak)
        if name == "shared":
            started = process_time_ns()
            tested = PRIMES[:probes]
            proposal["prefix"], _ = conventional(anchor, step, tie, tested)
            times["prefix"] += process_time_ns()-started
            stats["prefix probes"] += len(tested)

    started = process_time_ns()
    labels = [anchor+i*step for i in range(WIDTH)]
    profiles = [tuple(p for p in PRIMES if n % p == 0) for n in labels]
    assert gcd(step, PERIOD) == 1 and all(n % 96 == 31 for n in labels)
    assert {i for i, hits in enumerate(profiles) if hits} == removed
    assert sum(map(len, profiles)) == len(set().union(*profiles))
    for i, hits in enumerate(profiles):
        moment = exact(hits)
        clean = int(not hits)
        stats["survivors"] += clean
        stats["multiple"] += len(hits) > 1
        stats["expected mean square"] += moment-clean
        stats["expected pair square"] += (moment-clean)**2
        for name, (sums, products) in observations.items():
            stats[name+" mean square"] += (sums[i]-2*BATCH*clean)**2
            stats[name+" pair square"] += (products[i]-BATCH**2*clean)**2
    truth = [int(fmpz(n).is_prime()) for n in labels]
    assert not any(truth[i] for i in removed)
    shuffled = truth.copy()
    shuffle.shuffle(shuffled)

    for name, (picked, tied) in proposal.items():
        actual = truth[picked] if picked is not None else 0
        random_label = shuffled[picked] if picked is not None else 0
        tally = results.setdefault(name, Counter())
        tally["hits"] += actual
        tally["shuffled"] += random_label
        tally["ties"] += tied > 1
        tally["abstain"] += tied == 0
    for name in observations:
        observed = proposal[name+" delete"][0]
        for method in (" mean", " pair"):
            selected = proposal[name+method][0]
            if truth[selected]:
                assert selected == observed == proposal["full"][0]
            stats[name+method+" domination"] += 1
    stats["prime rows"] += any(truth)
    stats["primes"] += sum(truth)
    stats["rows"] += 1
    times["audit"] += process_time_ns()-started


def panel(rows, streams):
    stats, times, results = Counter(), Counter(), {}
    for j in rows:
        row(j, streams, stats, times, results)
    n = stats["rows"]
    print("rows/primes/prime rows/survivors/multiple", n, stats["primes"],
          stats["prime rows"], stats["survivors"], stats["multiple"])
    print("CPU ms", {name: round(t/1e6, 3) for name, t in times.items()})
    for name, tally in results.items():
        print(name, *(tally[k] for k in ("hits", "shuffled", "ties", "abstain")))
    for name in ("shared", "independent"):
        print(name, *(stats[name+" "+key] for key in
                      ("probes", "empty", "ones", "zero", "zero mean", "zero pair", "peak")))
        for method in (" mean", " pair"):
            assert stats[name+method+" domination"] == n
    print("full/prefix probes", n*len(PRIMES), stats["prefix probes"])
    slots = n*WIDTH
    print("analytic MSE", stats["expected mean square"]/(2*BATCH*slots),
          stats["expected pair square"]/(BATCH**2*slots))
    for name in ("shared", "independent"):
        print(name, "MSE", stats[name+" mean square"]/((2*BATCH)**2*slots),
              stats[name+" pair square"]/(BATCH**4*slots))
    difference = (results["shared pair"]["hits"]-results["independent pair"]["hits"])/n
    print("paired difference, half width", difference, sqrt(2*log(40)/n))


if __name__ == "__main__":
    print("setup ns", SETUP_NS)
    controls()
    streams = [Random(20261219+i) for i in range(5)]
    panel(range(32), streams)
    panel(range(1024, 1280), streams)
    print("unique support checks", exact.cache_info().currsize)
