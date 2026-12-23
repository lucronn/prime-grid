"""Reprice a fixed mixed prime search with two TF61 deliveries and proof-power changes."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product
from math import ceil, exp, log
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticexchange as exchange
from mersenne_proof_power import proof_points


steps = exchange.steps
caps = (exchange.mersenne.NINE, exchange.mersenne.ELEVEN)
YEAR = exchange.YEAR
MIXED = 1_435_852
ONLY = 2_046_661
SLOW = 156.62/48
FAST = exchange.CPU_SECOND
LAST = 595_259
INITIAL = 341_855
QUARTICS = 590_581
COUNTS = [tuple(map(sum, zip(*steps.CELLS[:k]))) for k in (3, 4)]


@dataclass(frozen=True)
class Inputs:
    rates: tuple
    fold: float
    fixed: float
    slot: float
    floor: float
    hazard: float
    old_gpu: float
    short: int
    pure_gpu: float
    min_exponent: int
    size: int = MIXED
    pure_size: int = ONLY


def inventory():
    with redirect_stdout(None):
        _, fold, fixed, slot, floor = list(exchange.quartic_inputs(True))[-1]
        rates = exchange.calibrations()[0]
        exponents, hazard, _ = exchange.mersenne.inventory()
        stop = int(exponents.searchsorted(caps[1], side="right"))
        assert stop == 2_328_340
        ranking = exchange.Ranking(exponents[:stop], hazard[:stop], *rates, .707)
    count = ranking.boundary(-log(1-floor-exchange.M_DEBIT))
    assert count == ONLY and ranking.small[ONLY] == ranking.small[MIXED] == 727_173
    params = Inputs(rates, fold, fixed, slot, floor, float(ranking.hazard[MIXED]),
                    float(ranking.gpu[MIXED]), int(ranking.small[MIXED]),
                    float(ranking.gpu[ONLY]), int(exponents.min()))
    print("Frozen inputs", params)
    assert min(scores(0, QUARTICS, params.hazard)) >= floor
    assert min(scores(0, QUARTICS, float(ranking.hazard[MIXED-1]))) < floor
    return params, ranking, float(hazard[:stop].max())


def proof_controls():
    """Check the proposed point count with the existing independent verifier."""
    import sys

    import mersenne_proof_power as power

    sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"eff-prime-search"))
    from verify_prp_proof import verify

    with TemporaryDirectory(prefix="quartic-proof-control-") as directory:
        for p in (8191, 11213):
            points = power.captured_points(p, 11)
            assert len(points) == 2048 and set(proof_points(p, 10)) < set(points)
            payload = power.proof_from_points(p, 11, points)
            width = (p+7)//8
            if p == 8191:
                smaller = payload[:-width].replace(b"POWER=11", b"POWER=10", 1)
                assert power.hashlib.sha256(smaller).hexdigest() == power.NATIVE_PROOFS[p][10]
            path = Path(directory)/f"{p}-11.proof"
            path.write_bytes(payload)
            status = verify(path, p)
            assert status["proof_verified"] and status["proof_power"] == 11
            assert status["final_verifier_squarings"] == ceil(p/2048)
            assert status["base3_fermat_test_passed"] == (p == 11213)
            print("Proof, bytes, final span, Fermat pass", p, len(payload),
                  status["final_verifier_squarings"], status["base3_fermat_test_passed"])


def powers():
    # Replay the stock subset-sum spacing and its upper bound on odd levels.
    for k in (10, 11, 12):
        for cap in caps:
            span = (cap+(1 << k)-1) >> k
            assert (332_192_809 >> k) > k
            for p in (332_192_809, cap-1):
                points = proof_points(p, k)
                assert points[0] == ceil(p/(1 << k)) and points[-1] == p
            raw = (4+4*((cap+31)//32)) << k
            print("Power, cap, span, raw and compact bytes", k, cap, span, raw,
                  (k+1)*((cap+7)//8))
    path = exchange.eleven.RACE/"cuda-389151821-crossover/report.json"
    with redirect_stdout(None):
        data = exchange.crossover.verify_crossover(exchange.loads(path.read_bytes()))
    starts, _, _, reads, checks = data
    load, _, copy = starts[0]
    fixed = (load+copy+reads[0]+sum(map(sum, checks[0])))/1000
    print("Long 11M fixed seconds per checked span", fixed)
    assert fixed < 12


def scores(first, total, hazard, scale=D(1)):
    depth = D(61)
    plan = [(depth, 7, total-first, LAST)]
    if first:
        plan.insert(0, (depth, 4, first, first))
    bounds = [steps.queue.cost.verify(steps.SHALLOW, plan, rate=scale)[0]]
    pairs = COUNTS if first else COUNTS[1:]
    for j, level in enumerate((17, 18)):
        product_miss = D(1)
        loss = D(0)
        for (_, end, amount, quota), pair in zip(plan, pairs, strict=True):
            mean = D(".9")*level*pair[j]/depth
            prob = scale*depth*steps.check.EULER.exp()/(4*steps.queue.q.last(end-1)+1)
            weight = -(1-prob).ln()
            loss += steps.check.rational_bound(mean, quota, weight, D(100))[0]
            product_miss *= (1-prob)**amount
        debit = D(".002002")+D(2)**78*D(-80).exp()
        bounds.append(1-debit-product_miss*(1+loss))
        if scale == 1:
            slots = [(n, q, *pair) for (_, _, n, q), pair in zip(plan, pairs, strict=True)]
            with redirect_stdout(None):
                check = steps.check.score(slots, level, [r[1] for r in plan], [depth]*len(plan))
            assert abs(bounds[-1]-check) < D("1e-45")
    return tuple(exchange.combined(float(s), float(scale)*hazard) for s in bounds)


def minimum(first, params):
    # All three penalties stay fixed when just the final amount varies.
    low, high = first, LAST
    while low < high:
        mid = (low+high)//2
        if min(scores(first, mid, params.hazard)) >= params.floor:
            high = mid
        else:
            low = mid+1
    assert min(scores(first, low-1, params.hazard)) < params.floor
    assert min(scores(first, low, params.hazard)) >= params.floor
    return low


def panel():
    _, excluded = exchange.pricing.physical_panel("fold", True)
    old, _ = steps.draw_samples({244}, (20270103117, 20270104117), excluded)
    samples, _ = steps.draw_samples({244}, (20270105137, 20270106137), set(old)|set(excluded))
    controls = steps.queue.even.reference.SMALL
    visits = [(p, i) for p in samples for i in range(1 if p in controls else 3)]
    with TemporaryDirectory(prefix="quartic-proof-split-") as tmp:
        program = steps.queue.even.compile_binary(Path(tmp), "dualtime")
        logs = steps.queue.even.read_output(program, ["2", "4 7", *map(str, samples)])
    durations = [[], [], []]
    hits = []
    for line, visit in zip(logs, visits, strict=True):
        tag, *numbers = line.split()
        p, i, count, scalar, whole, left, right = map(int, numbers)
        assert tag == "time" and (p, i) == visit and min(scalar, whole, left, right) > 0
        if p in controls:
            assert count > 0
            hits.append(count)
        else:
            for column, time in zip(durations, (left, right, whole), strict=True):
                column.append(time)
    print("CPU scalar/list checks and controls", len(visits), hits)
    for width, values in zip((4, 3, 7), durations, strict=True):
        print("CPU bins, trials, over budget, peak ns", width, len(values),
              sum(t > 10000+1.6*4096*width for t in values), max(values))
    return tuple(map(max, durations))


def native(cap, k, rate, extra):
    span = (cap+(1 << k)-1) >> k
    steps_count = span+k+96*((1 << k)+k-1)
    return steps_count*rate+3600+(1 << k)+((1 << k)-1024)*extra


def replay(cap, k, rate):
    span = (cap+(1 << k)-1) >> k
    return (span+4*k+768*k)*rate+(k+1)*196.405


@cache
def jobs(params, keys, cpu, extra, pure=False):
    gpu = params.pure_gpu if pure else params.old_gpu
    count = params.pure_size if pure else params.size
    cpu_work = 0.
    drain = 0.
    smallest = float("inf")
    for cap, rate, k, n in zip(caps, params.rates, keys, (params.short, count-params.short), strict=True):
        assert native(cap, 10, rate, extra) == exchange.stock_cost(cap, rate)
        assert replay(cap, 10, cpu) == exchange.replay(cap, cpu)
        gpu += n*(native(cap, k, rate, extra)-exchange.stock_cost(cap, rate))
        cpu_work += n*replay(cap, k, cpu)
        drain = max(drain, replay(cap, k, cpu))
        smallest = min(smallest, 1.01*params.min_exponent*rate+native(cap, k, rate, extra))
    assert drain < smallest and gpu > cpu_work
    return gpu, cpu_work, drain


@cache
def service(first_pass, joined, price):
    primes, generate = steps.service(244)
    if isinstance(price, tuple):
        left, right, whole = price
    else:
        left, right, whole = [price*4096*b for b in (4, 3, 7)]
    if not first_pass:
        return (generate+(10000+whole)*primes)/1e9, 0.
    together = joined
    assert 0 <= together <= primes
    apart = primes-together
    admin = generate+100*primes
    first = (admin+apart*(10000+left)+together*(10000+whole))/1e9
    second = (admin+apart*(10000+right))/1e9
    return first, second


def calendar(params, keys, first, total, joined, cpu, price, extra):
    gpu, replay_work, drain = jobs(params, keys, cpu, extra)
    scan1, scan2 = service(bool(first), joined, price)
    # Take no credit for using fixed or per-slot ancillary time as CPU slack.
    ready = gpu+drain
    q1 = first*steps.SIZES[2]*params.fold
    q2 = (total-first)*steps.SIZES[3]*params.fold
    auxiliary = exchange.RESERVE+params.fixed+total*params.slot
    cuts = (ready, replay_work+scan1, replay_work+scan1+scan2-q1)
    elapsed = max(cuts)+q1+q2+auxiliary
    after_m = max(0., scan1+scan2-(ready-replay_work))
    before_q = max(0., scan1-(ready-replay_work))
    forward = ready+max(before_q+q1, after_m)+q2+auxiliary
    assert abs(elapsed-forward) < .01
    return elapsed/YEAR, (cuts[0]-cuts[1])/YEAR, (cuts[0]-cuts[2])/YEAR


def restricted(params, keys, first, total, joined):
    """Use only base main-square time during the Mersenne block for the CPU."""
    assert keys == (10, 11)
    old_native = sum(n*exchange.stock_cost(cap, rate) for n, cap, rate in zip(
        (params.short, params.size-params.short), caps, params.rates, strict=True))
    main = (params.old_gpu-old_native)/1.01
    gpu, work, drain = jobs(params, keys, SLOW, 12)
    assert drain < params.min_exponent*min(params.rates)
    scan1, scan2 = service(True, joined, 2)
    early = first*steps.SIZES[2]*params.fold
    late = (total-first)*steps.SIZES[3]*params.fold
    fees = params.fixed+exchange.RESERVE+params.slot*total
    delta_b = replay(caps[0], 10, SLOW)-replay(caps[0], 11, SLOW)
    delta_g = native(caps[0], 11, params.rates[0], 12)-native(caps[0], 10, params.rates[0], 12)
    required = max(0, ceil((work+max(scan1, scan1+scan2-early)-main)/delta_b))
    print("Main-only seconds, job deltas and upgrade boundary", main, delta_b, delta_g, required)
    for amount in (0, 125_000):
        assert amount <= params.short and (amount == 0 or amount >= required)
        available = main-work+amount*delta_b
        left = available-scan1
        right = available+early-scan1-scan2
        finish = gpu+amount*delta_g+drain+early+late+fees+max(0., -left, -right)
        print("Main-only size, upgrades, years and margins", params.size, amount, finish/YEAR,
              left/YEAR, right/YEAR)


def extend(params, ranking, control, keys, first, total, joined, max_hazard):
    # A uniform lower bound when every individual conditional hit rate drops.
    scale = D(".99")
    h = D(str(max_hazard))*D("1.000001")
    factor = float(-(1-scale+scale*(-h).exp()).ln()/h)-1e-14
    assert .989 < factor < .99
    def success(n, pure):
        hazard = float(ranking.hazard[n])*factor
        if pure:
            return 1-exp(-hazard)-exchange.M_DEBIT
        return min(scores(first, total, hazard/float(scale), scale))

    def amount(pure):
        low, high = 1, len(ranking.hazard)-1
        while low < high:
            mid = (low+high)//2
            if success(mid, pure) >= params.floor:
                high = mid
            else:
                low = mid+1
        assert success(low-1, pure) < params.floor <= success(low, pure)
        assert ranking.small[low] == params.short
        print("99% M extension, pure, count, preceding, score", pure, low,
              success(low-1, pure), success(low, pure))
        return low

    mixed = amount(False)
    pure = amount(True)
    adjusted = replace(params, size=mixed, pure_size=pure,
                       hazard=float(ranking.hazard[mixed]), old_gpu=float(ranking.gpu[mixed]),
                       pure_gpu=float(ranking.gpu[pure]))
    print("99% factor, maximum original hazard, prefix GPU seconds, M hazard",
          factor, max_hazard, adjusted.old_gpu, adjusted.pure_gpu, adjusted.hazard)
    print("Padded plan at original rates", *scores(first, total, adjusted.hazard))
    restricted(params, keys, first, total, joined)
    restricted(adjusted, keys, first, total, joined)
    for cpu, phase in product((FAST, SLOW), (1.6, 2)):
        base = jobs(adjusted, control, cpu, 12, pure=True)
        baseline = (base[0]+base[2]+exchange.RESERVE)/YEAR
        result = calendar(adjusted, keys, first, total, joined, cpu, phase, 12)
        print("99% CPU, phase, M-only, mixed, margins", cpu, phase, baseline, *result)


def balanced(params, first):
    if not first:
        return (0,)
    count, generate = steps.service(244)
    admin = generate+100*count
    q1 = first*steps.SIZES[2]*D(str(params.fold))
    threshold = count-(q1*10**9-admin)/(10000+2*4096*3)
    upper = min(count, max(0, ceil(threshold)))
    candidates = {0, count, upper, max(0, upper-1)}

    def latest_cut(j):
        # Adjacent calls differ by microseconds on a trillion-second clock.
        first_ns = admin+count*(10000+2*4096*4)+j*2*4096*3
        second_ns = admin+(count-j)*(10000+2*4096*3)
        return first_ns+max(D(0), second_ns-q1*10**9)

    return (min(candidates, key=latest_cut),)


def refine(params, totals, peaks):
    winners = []
    for keys in product((10, 11, 12), repeat=2):
        offers = []
        for first, count in totals.items():
            for joined in balanced(params, first):
                years, left, right = calendar(params, keys, first, count, joined, SLOW, 2, 12)
                offers.append((years, -min(left, right), keys, first, joined))
        winners.append(min(offers))
    years, margin, keys, first, joined = min(winners)
    total = totals[first]
    print("Balanced selection", keys, first, total, joined, joined/steps.service(244)[0], years, -margin)
    print("Balanced scores, previous", scores(first, total, params.hazard),
          scores(first, total-1, params.hazard))
    print("Balanced rate stress", scores(first, total, params.hazard, D(".99")))
    for increment in (0, 12, 24):
        print("Balanced charge, slow replay, 2ns", increment,
              calendar(params, keys, first, total, joined, SLOW, 2, increment))
    print("Balanced scans", service(bool(first), joined, 2))
    for cpu, phase in product((FAST, SLOW), (1.6, 2, peaks)):
        print("Balanced CPU, phase, years and margins", cpu, phase,
              calendar(params, keys, first, total, joined, cpu, phase, 12))
    return keys, first, total, joined


def solve(params, peaks):
    assert COUNTS == [(1_481_471, 1_399_245), (2_579_625, 2_436_596)]
    assert [92*153*n//61000 for n, _ in COUNTS] == [INITIAL, LAST]
    assert all(18*d >= D("15.3")*n for n, d in COUNTS)
    amounts = [0, *range(100_000, 340_001, 10_000), INITIAL]
    totals = {n: minimum(n, params) for n in amounts}
    assert totals[0] == QUARTICS
    assert abs(min(scores(0, QUARTICS, params.hazard))-.500087675932) < 1e-11
    print("First amounts and added last slots", [(n, m-QUARTICS) for n, m in totals.items()])
    choices = list(product((10, 11, 12), repeat=2))
    for extra in (0, 12, 24):
        winners = []
        for keys in choices:
            offers = []
            for first, count in totals.items():
                for fraction in range(21 if first else 1):
                    joined = steps.service(244)[0]*fraction//20
                    years, left, right = calendar(params, keys, first, count, joined, SLOW, 2, extra)
                    offers.append((years, -min(left, right), first, joined))
            best, _, first, joined = min(offers)
            winners.append((best, keys, first, joined))
            if extra != 12:
                continue
            pure = jobs(params, keys, SLOW, extra, pure=True)
            print("Powers, pure, unsplit, best, first, joined, worst margin", keys,
                  round((pure[0]+pure[2]+exchange.RESERVE)/YEAR, 3), round(offers[0][0], 3),
                  round(best, 3), first, joined, round(-min(offers)[1], 3))
        print("Extra seconds, minimum", extra, min(winners))
        if extra != 12:
            continue
        _, keys, first, joined = min(winners)
        count = totals[first]
        for k, n, j in (((10, 10), 0, 0), ((10, 10), INITIAL, steps.service(244)[0]//4), (keys, first, joined)):
            for cpu, price in product((FAST, SLOW), (1.6, 2, peaks)):
                result = calendar(params, k, n, totals[n], j, cpu, price, extra)
                print("Schedule", k, n, j, round(cpu, 6), price, *[round(v, 5) for v in result])
        for scale in (D(1), D(".99")):
            print("Selected scores and previous", scale, scores(first, count, params.hazard, scale),
                  scores(first, count-1, params.hazard, scale))
        print("Selected M and scan seconds", jobs(params, keys, SLOW, extra),
              service(bool(first), joined, 2), "early primary", first*steps.SIZES[2]*params.fold)
        print("At 24 extra seconds", calendar(params, keys, first, count, joined, SLOW, 2, 24)[0])
    return refine(params, totals, peaks)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--proof-checks", action="store_true", help="Replay just the two proof files")
    if parser.parse_args().proof_checks:
        proof_controls()
        raise SystemExit
    with localcontext() as ctx:
        ctx.prec = 60
        powers()
        results = panel()
        frozen, ordering, maximum = inventory()
        choice = solve(frozen, results)
        extend(frozen, ordering, (10, 10), *choice, maximum)
