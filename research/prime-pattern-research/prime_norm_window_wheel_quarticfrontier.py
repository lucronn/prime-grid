"""Model the effect of changing quartic screening depths as the GPU price falls."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import accumulate
from math import gcd, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticfloor as floor
import prime_norm_window_wheel_quarticfloor_check as independent
import prime_norm_window_wheel_quarticlimbcost as limb


queue = limb.queue
q = queue.q
FIRST = "bbd3736e334a464b80252f0eeed18ae0"
SECOND = "2a3db0a29f91420a8f1e202eada3676f"
LONG = "36d5775b85c04a209fd567f4149ab61e"
SAVINGS = (0, 1, 2, 5, 10, 20, 50, 90, 99)


def receipts():
    pair = limb.matched_prices(limb.verified(FIRST), limb.verified(SECOND, confirm=True))
    return limb.matched_prices(pair, limb.verified(LONG, chain=True))


def census():
    with TemporaryDirectory(prefix="quartic-density-") as tmp, redirect_stdout(None):
        widths, _ = queue.dual.physical()
        tables = queue.dual.census(Path(tmp), widths)
        queue.dual.validate_supply(widths, tables)
    return tuple(queue.dual.total(tables[i]) for i in (0, 2, 3))


def interval_bound(counts):
    """Pay for both partial ends of arbitrary contiguous scans at 1.6 ns."""
    primes = (5, 7, 11, 13, 17, 31, 41, 61)
    period = lcm(*(p-1 for p in primes))
    modulus = prod(primes)
    labels = [(v, s) for v in range(-239, 240) if v not in (-3, -2, -1, 0, 2)
              for s in (-1, 1) if (v+s)%3 != 1]
    assert len(labels) == 633 and period == 240
    sizes = []
    for a in range(period):
        y = pow(-2, a, modulus)
        center = -y*y-pow(y, -2, modulus)
        sizes.append(sum(gcd(center-v-s*y, modulus) == 1 for v, s in labels))
    peak = max(sizes)
    assert peak == 325 and len(counts) == 53 and sum(counts) == 18_262_181
    extra = q.BIN-D(min(counts))/peak
    assert 2*extra*queue.CLOCK <= queue.SETUP
    # Recheck the two linear pieces at every integral clipping length.
    for count in counts:
        for size in range(q.BIN+1):
            mass = min(count, peak*size)*q.BIN
            assert 2*queue.CLOCK*(mass-size*count) <= count*queue.SETUP
    print("Bin extremes, occupancy cap, two-end ns", min(counts), max(counts), peak,
          round(2*extra*queue.CLOCK, 6))


def capped(counts, price, assigned):
    """Fractionally fill tests by decreasing hazard per GPU second at depth 61."""
    remaining = D(2).ln()
    work = D(0)
    depth = D(61)
    for j, count in enumerate(counts):
        exponent = q.START+j*q.BIN
        hazard = -(1-depth*q.EULER/(4*exponent+1)).ln()
        capacity = count*17/depth if assigned else D(count)
        tests = min(remaining/hazard, capacity)
        work += tests*(4*exponent-1)*price
        if tests < capacity:
            print("Depth cap 61, preassigned, marginal bin, tests, years", assigned, j,
                  round(tests, 4), round(work/q.YEAR, 5))
            return work/q.YEAR
        remaining -= tests*hazard
    raise ValueError("insufficient optimistic supply")


def bounds(counts, price, reference):
    interval_bound(counts)
    phase = queue.CLOCK/queue.NS
    # Independently chosen exponential minorants. Round down GPU time.
    assert price >= D(".0126291185485") and phase == D("1.6e-9")
    coefficients = {
        (False, False): (1.8890024e-15, 7.87330237e-14, 63.18124),
        (True, False): (1.8396234e-15, 7.61521958e-14, 61.20196),
        (False, True): (1.88642183e-15, 7.87836279e-14, 63.16659),
        (True, True): (1.83848630e-15, 7.62017104e-14, 61.23970),
    }
    for assigned in (False, True):
        limit = capped(counts, price, assigned)
        hint = floor.homogeneous(counts, price, assigned, phase)
        continuous, _ = floor.floor_with_supply(counts, price, assigned, 17, hint, phase, reference)
        assert 0 < continuous <= limit < reference
        for actual in (False, True):
            years = independent.lower_bound(counts, assigned, actual, square=.0126291185485,
                                            phase=1.6e-9, coefficients=coefficients[assigned, actual])
            assert 0 < years <= limit
            print("Exponential, preassigned, actual prime charge, years", assigned, actual, round(years, 5))
        print("Potential savings at depth <=61 and continuous <=80, %",
              *(round(100*(1-y/reference), 6) for y in (limit, continuous)))


def scenario(sample, prior, percent):
    rates, build, setup = sample
    rate = rates["limb"]*(100-percent)/100
    return limb.charges(({**rates, "limb": rate}, build, setup), prior)["limb"]


def shared_times(ns):
    calls = queue.physical_calls(limb.MASK)
    times = queue.physical_times(calls, lambda i, j: ns*sum(queue.WIDTH[i:j+1]))
    arrivals = list(limb.releases(ns, times))
    assert [t/queue.NS for t in accumulate(times)] == [a for a, _ in arrivals]
    return times, arrivals


def envelope(sample, prior):
    """Locate every change of the critical release for faster primary rates."""
    times, arrivals = shared_times(queue.CLOCK)
    rate = sample[0]["limb"]
    start = queue.elapsed(times, scenario(sample, prior, 0))[1]
    print("Fixed queue, primary reduction %, years, net saving %, limiting release")
    for percent in (*SAVINGS, 100):
        charges = scenario(sample, prior, percent)
        years = queue.elapsed(times, charges)[1]
        delay, cut = max((a-n*charges[0], i) for i, (a, n) in enumerate(arrivals, 1))
        elapsed = delay+sum(queue.WORK)*charges[0]+charges[1]+limb.inner.SLOTS*charges[2]
        assert abs(years-elapsed/q.YEAR) < D("1e-24")
        print(percent, round(years, 5), round(100*(1-years/start), 6), cut)
    for i, (a, n) in enumerate(arrivals):
        for j, (b, m) in enumerate(arrivals[i+1:], i+1):
            crossing = (b-a)/(m-n)
            ceiling = max(t-r*crossing for t, r in arrivals)
            if 0 < crossing < rate and ceiling <= a-n*crossing+D("1e-25"):
                print("Critical releases, ms/square, reduction %", i+1, j+1,
                      round(1000*crossing, 9), round(100*(1-crossing/rate), 6))
    return start


def prefixes(shallow, deep):
    for i, (k, end, _, _) in enumerate(queue.FROZEN):
        if not i or k != queue.DEPTHS[i-1]:
            start = queue.ENDS[i-1] if i else 0
        yield sum(shallow[start:end]), sum(deep[start:end])


def shift(drop, counts):
    plan = []
    for i, (k, end, slots, _) in enumerate(queue.FROZEN):
        if not i or k != queue.DEPTHS[i-1]:
            offered = previous = 0
        offered += slots
        depth = k-drop
        quota = counts[i][0]*153*92//(1000*depth)
        total = min(quota, (offered*k+depth-1)//depth)
        assert previous < total and quota*depth <= D("16.2")*counts[i][1]
        plan.append((depth, end, total-previous, quota))
        previous = total
    return plan


def scores(plan, shallow, counts):
    slots = [(n, quota, *pair) for (_, _, n, quota), pair in zip(plan, counts, strict=True)]
    depths = [row[0] for row in plan]
    with redirect_stdout(None):
        rational = [queue.even.score(slots, k, queue.ENDS, depths) for k in (17, 18)]
    return (queue.cost.verify(shallow, plan)[0], *rational)


def schedules(shallow, deep):
    counts = list(prefixes(shallow, deep))
    assert shift(0, counts) == queue.FROZEN
    goals = scores(queue.FROZEN, shallow, counts)
    print("Original three scores", *(round(v, 12) for v in goals))
    plans = {}
    for drop in range(1, 8):
        plan = shift(drop, counts)
        depth, end, slots, quota = plan[-1]
        spare = quota-sum(n for k, _, n, _ in plan if k == depth)
        for extra in range(0, spare+1, 512):
            plan[-1] = (depth, end, slots+extra, quota)
            actual = scores(plan, shallow, counts)
            if all(got >= goal for got, goal in zip(actual, goals, strict=True)):
                plans[drop] = plan
                print("Depth reduction, padding, slots, three scores", drop, extra,
                      sum(row[2] for row in plan), *(round(v, 12) for v in actual))
                break
        else:
            print("Insufficient quota for reduction", drop)
    return plans


def alternatives(sample, prior, plans):
    """Use full unshared scans for each new schedule, including generation and setup."""
    for ns in (queue.CLOCK, D("1.8"), D(2)):
        times, _ = shared_times(ns)
        baseline = queue.elapsed(times, scenario(sample, prior, 0))[1]
        print("Phase ns, original years", ns, round(baseline, 5))
        print("Primary reduction %, fixed, best, CPU, bits dropped, savings %")
        for percent in SAVINGS:
            charges = scenario(sample, prior, percent)
            cpu, fixed = queue.elapsed(times, charges)
            best = (fixed, 0, cpu)
            for drop, plan in plans.items():
                years, work, *_ = queue.cost.calendar(plan, ns, charges)
                assert abs(years-queue.cost.forward(plan, ns, charges)) < D("1e-24")
                best = min(best, (years, drop, work))
            years, drop, work = best
            print(percent, round(fixed, 3), round(years, 3), round(work, 3), drop,
                  round(100*(1-years/baseline), 6))


def crossover(sample, prior, plan):
    def difference(ns, reduction):
        charges = scenario(sample, prior, reduction)
        times, _ = shared_times(ns)
        fixed = queue.elapsed(times, charges)[1]
        return fixed-queue.cost.calendar(plan, ns, charges)[0]

    for variable, low, high in (("phase ns", queue.CLOCK, D("1.8")), ("GPU saving %", D(2), D(5))):
        def gap(value):
            return difference(value, 0) if variable == "phase ns" else difference(queue.CLOCK, value)

        assert gap(low) < 0 < gap(high)
        for _ in range(45):
            mid = (low+high)/2
            if gap(mid) < 0:
                low = mid
            else:
                high = mid
        assert gap(low) <= 0 <= gap(high)
        print("One-bit crossover", variable, round(high, 10))
    current = scenario(sample, prior, 0)
    years, cpu, gpu, *_ = queue.cost.calendar(plan, queue.CLOCK, current)
    print("One-bit elapsed, CPU, primary T4 years at present prices", *(round(y, 5) for y in (years, cpu, gpu)))


def peak_replay(samples, plan, charges):
    primary, fixed, handoff = charges
    arrivals = []
    cpu = gpu = test_cost = D(0)
    for i, (k, end, n, _) in enumerate(plan):
        price = D(max(samples[i, i]))/queue.WIDTH[i]
        setup, slope = queue.cost.fifo.publication(k, price)
        width = end-(plan[i-1][1] if i else 0)
        cpu += setup+width*slope
        arrivals.append(cpu-test_cost)
        work = primary*n*(4*q.last(end-1)-1)
        gpu = max(cpu, gpu)+work
        test_cost += work
        fixed += handoff*n
    assert abs(gpu-max(arrivals)-test_cost) < D("1e-24")
    return cpu/q.YEAR, (gpu+fixed)/q.YEAR


def measure(plan, charges):
    used = set()
    for seed in (*queue.SEEDS, *range(20261220560, 20261220576), *range(20261220601, 20261220665)):
        depths = queue.DEPTHS if seed in queue.SEEDS else (56, 60)
        used.update(queue.even.draw(depths, seed))
    with TemporaryDirectory(prefix="quartic-frontier-") as tmp:
        for drop, schedule in enumerate((queue.FROZEN, plan)):
            depths = [r[0] for r in schedule]
            seeds = (20261220681+2*drop, 20261220682+2*drop)
            samples = queue.timing_samples(Path(tmp), limb.MASK, depths=depths, seeds=seeds, exclude=used)
            for seed in seeds:
                used.update(queue.even.draw(depths, seed))
            windows = queue.physical_calls(limb.MASK) if drop == 0 else [(i, i) for i in range(8)]
            fractions = []
            for i, j in windows:
                ceiling = queue.SETUP+queue.CLOCK*sum(queue.WIDTH[i:j+1])
                fractions.extend(ns/ceiling for ns in samples[i, j])
            print("Bits dropped, visits, peak budget fraction, misses", drop, len(fractions),
                  round(max(fractions), 6), sum(f > 1 for f in fractions))
            if drop:
                cpu, years = peak_replay(samples, plan, charges)
            else:
                peaks = {win: max(row) for win, row in samples.items()}
                peaks[1, 2] = max(peaks[1, 2], peaks[2, 2])
                times = queue.physical_times(windows, lambda i, j: peaks[i, j])
                cpu, years = queue.elapsed(times, charges)
            print("Peak plus setup, CPU and elapsed years", round(cpu, 5), round(years, 5))


def experiment():
    sample = receipts()
    prior = limb.prior_charge()
    reference = envelope(sample, prior)
    raw, shallow, deep = census()
    bounds(raw, sample[0]["limb"], reference)
    plans = schedules(shallow, deep)
    alternatives(sample, prior, plans)
    crossover(sample, prior, plans[1])
    measure(plans[1], scenario(sample, prior, 0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        experiment()
