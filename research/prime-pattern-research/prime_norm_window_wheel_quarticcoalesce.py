"""Price shared CPU scans without changing logical quartic deliveries."""

from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from itertools import accumulate, pairwise, product
from math import ceil
from pathlib import Path
from statistics import mean, median
from subprocess import check_output
from tempfile import TemporaryDirectory

import prime_norm_window_wheel_quarticdual as dual
import prime_norm_window_wheel_quarticinnercost as inner
from prime_norm_window_wheel_quarticdual import CLOCK, FROZEN, cost, even, q


FIRST = "dec4406c14d44448922bc1a8019cfa0d"
SECOND = "c6889780d50340268c152e159fc9a4e8"
PERIOD = 64
SETUP = 10_000
DISPATCH = 100
NS = D(10**9)
DEPTHS = [row[0] for row in FROZEN]
ENDS = [row[1] for row in FROZEN]
WIDTH = [(end-start)*q.BIN for start, end in zip([0]+ENDS[:-1], ENDS, strict=True)]
WORK = [(4*q.last(end-1)-1)*slots for _, end, slots, _ in FROZEN]
COUNTS = [ceil(2**k/(D(2**k).ln()-D("1.1"))) for k in DEPTHS]
ELIGIBLE = COUNTS[2]-COUNTS[1]
GENERATE = [5*2**k for k in DEPTHS]
ROUTE = [DISPATCH*n if 1 <= i <= 5 else 0 for i, n in enumerate(COUNTS)]
SEEDS = (20261220547, 20261220548)


def shares(mask):
    """Counts of ordinals scanned jointly with the next release, including the tail."""
    a, b, c = mask
    assert min(mask) >= 0 and max(a+b, b+c) <= PERIOD
    blocks, tail = divmod(ELIGIBLE, PERIOD)
    left = a*blocks+min(a, tail)
    right = b*blocks+max(0, tail-(PERIOD-b))
    last = c*blocks+min(c, tail)
    return (0, COUNTS[1], left, right, last, 0, 0, 0)


def budgets(primary):
    # At each cut a setup paid for an earlier joint call has been saved.
    # Only work crossing this cut is advanced beyond the original prefix.
    arrivals = list(cost.releases(FROZEN, 0))
    origin = arrivals[0][0]
    slack = [(origin+primary*done-arrived)*NS-fees
             for (arrived, done), fees in zip(arrivals, accumulate(ROUTE), strict=True)]
    slope = list(accumulate(w*n for w, n in zip(WIDTH, COUNTS, strict=True)))
    return slack, [value-slope[0] for value in slope]


def select(primary):
    slack, slope = budgets(primary)
    best = None
    tried = 0
    # Releases 2 and 6 through 8 depend only on the fixed first share
    # and the total number of joint calls. The other three depend on order.
    second = slack[1]/(slope[1]+COUNTS[1]*WIDTH[2])
    for b in range(PERIOD+1):
        for a, c in product(range(PERIOD+1-b), repeat=2):
            tried += 1
            mask = (a, b, c)
            early = shares(mask)
            saved = SETUP*early[1]
            limit = second
            for i in range(2, 5):
                limit = min(limit, (slack[i]+saved)/(slope[i]+early[i]*WIDTH[i+1]))
                saved += SETUP*early[i]
            for i in range(5, 8):
                limit = min(limit, (slack[i]+saved)/slope[i])
            key = (-limit, -saved, mask)
            if best is None or key < best:
                best = key
    print("Masks, selected, phase limit ns", tried, best[2], round(-best[0], 12))
    return best[2], -best[0]


def relaxed(primary, ns, integer=False):
    """Upper bound on sharing, relaxing overlap and optionally integrality."""
    slack, slope = budgets(primary)
    saved = D(0)
    result = []
    for i in range(1, len(FROZEN)):
        spare = slack[i]+saved-ns*slope[i]
        if i == 1:
            if spare < ns*WIDTH[2]*COUNTS[i]:
                return None
            saved += SETUP*COUNTS[i]
        elif spare < 0:
            return None
        elif i < 5:
            amount = min(D(ELIGIBLE), spare/(ns*WIDTH[i+1]))
            if integer:
                amount = int(amount)
            result.append(amount)
            saved += SETUP*amount
    return result


def ceiling(primary, selected):
    low, high = selected, D(3)
    assert relaxed(primary, low) and relaxed(primary, high) is None
    for _ in range(70):
        mid = (low+high)/2
        if relaxed(primary, mid) is None:
            high = mid
        else:
            low = mid
    a, b, c = (x/ELIGIBLE for x in relaxed(primary, low))
    print("Relaxed phase ceiling ns, fractions, adjacent shares disjoint",
          round(high, 12), *(round(x, 8) for x in (a, b, c)), max(a+b, b+c) <= 1)
    # Bound the integer case between a feasible and an infeasible price.
    low = selected
    for _ in range(100):
        mid = (low+high)/2
        if relaxed(primary, mid, integer=True) is None:
            high = mid
        else:
            low = mid
    counts = relaxed(primary, low, integer=True)
    assert relaxed(primary, high, integer=True) is None
    assert max(a+b for a, b in pairwise(counts)) <= ELIGIBLE
    print("Feasible integer shares, upper gap ns", counts, high-low)


def physical_calls(mask):
    # Padded counts bound cumulative work. If fewer primes occur through
    # depth 56, the unused 2+3 charges cover the extra single 3 calls.
    calls = {(0, 0): COUNTS[0], (1, 2): COUNTS[1], (6, 6): COUNTS[6], (7, 7): COUNTS[7]}
    for i in (3, 4, 5):
        calls[i, i] = COUNTS[1]
    a, b, c = mask
    for r in range(PERIOD):
        joint = (r < a, r >= PERIOD-b, r < c, False)
        count = len(range(r, ELIGIBLE, PERIOD))
        i = 2
        while i <= 5:
            end = i+int(joint[i-2])
            calls[i, end] = calls.get((i, end), 0)+count
            i = end+1
    for job, bound in enumerate(COUNTS):
        assert sum(n for (i, j), n in calls.items() if i <= job <= j) == bound
    assert sum(calls.values()) == sum(COUNTS)-sum(shares(mask))
    return calls


def elapsed(times, charges):
    """Forward service clock in seconds. Include fixed and per-slot costs at the end."""
    primary, fixed, slot = charges
    cpu = gpu = D(0)
    for duration, work in zip(times, WORK, strict=True):
        cpu += D(duration)/NS
        gpu = max(cpu, gpu)+work*primary
    return cpu/q.YEAR, (gpu+fixed+inner.SLOTS*slot)/q.YEAR


def physical_times(calls, scan):
    times = [generation+fee for generation, fee in zip(GENERATE, ROUTE, strict=True)]
    for (i, j), count in calls.items():
        times[i] += count*(SETUP+scan(i, j))
    return times


def compare(mask, charges, ns):
    primary, fixed, slot = charges
    calls = physical_calls(mask)
    times = physical_times(calls, lambda i, j: ns*sum(WIDTH[i:j+1]))
    cpu, years = elapsed(times, charges)
    old = cost.forward(FROZEN, ns, charges)
    assert abs(old-cost.calendar(FROZEN, ns, charges)[0]) < D("1e-24")
    early = shares(mask)
    release, saved = D(0), 0
    delays = []
    # Independent prefix calculation using the original published times.
    for i, (base, done) in enumerate(cost.releases(FROZEN, ns)):
        release += times[i]/NS
        extra = early[i]*ns*WIDTH[i+1] if early[i] else 0
        bound = base+(extra-saved+sum(ROUTE[:i+1]))/NS
        assert abs(bound-release) < D("1e-25")
        delays.append(bound-done*primary)
        saved += early[i]*SETUP
    reverse = (max(delays)+primary*inner.SQUARES+fixed+slot*inner.SLOTS)/q.YEAR
    assert abs(years-reverse) < D("1e-24")
    print("Phase, old, shared, saving %, M4 years, critical release", round(ns, 10),
          round(old, 5), round(years, 5), round(100*(1-years/old), 6),
          round(cpu, 5), delays.index(max(delays))+1)
    if ns == CLOCK:
        assert round(old, 5) == D("296748.23144") and years < old
        assert max(delays) == delays[0]
        print("Remaining slack years", *(round((delays[0]-d)/q.YEAR, 4) for d in delays))
        threshold, cut = max((sum(times[1:i+1])/NS/sum(WORK[:i]), i+1)
                             for i in range(1, len(times)))
        print("Fastest square ms before later waits, binding release and time reduction %",
              round(1000*threshold, 9), cut, round(100*(1-threshold/primary), 6))
        for speed in (threshold, threshold-D("1e-9")):
            busy = (delays[0]+speed*inner.SQUARES+fixed+slot*inner.SLOTS)/q.YEAR
            actual = elapsed(times, (speed, fixed, slot))[1]
            assert (actual-busy > D("1e-20")) == (speed < threshold)
    return years


def complete_merges(charges):
    # Each whole group becomes visible when its last scan finishes.
    results = []
    edges = [i for i in range(7) if DEPTHS[i] == DEPTHS[i+1]]
    for flags in product((0, 1), repeat=len(edges)):
        joined = {i for i, merge in zip(edges, flags, strict=True) if merge}
        times = [0]*len(FROZEN)
        first = 0
        for i in range(len(FROZEN)):
            if i not in joined:
                times[first] = GENERATE[i]+COUNTS[i]*(SETUP+CLOCK*sum(WIDTH[first:i+1]))
                first = i+1
        results.append(elapsed(times, charges)[1])
    assert abs(results[0]-cost.forward(FROZEN, CLOCK, charges)) < D("1e-24")
    print("Whole partitions, best nontrivial years", len(results), round(min(results[1:]), 5))
    assert results[0] < min(results[1:])


def setup_limits(mask, charges):
    """Solve for the scan setup allowance that still hides every later release."""
    ordinary = {(i, i): n for i, n in enumerate(COUNTS)}
    for name, calls in (("ordinary", ordinary), ("shared", physical_calls(mask))):
        times = list(GENERATE)
        counts = [0]*len(FROZEN)
        if name == "shared":
            times = [v+fee for v, fee in zip(times, ROUTE, strict=True)]
        for (i, j), count in calls.items():
            times[i] += count*CLOCK*sum(WIDTH[i:j+1])
            counts[i] += count
        budgets = []
        for i in range(1, len(FROZEN)):
            available = charges[0]*sum(WORK[:i])*NS-sum(times[1:i+1])
            budgets.append(available/sum(counts[1:i+1]))
        limit = min(budgets)
        print("Setup limit in ns and binding release", name, round(limit, 6), budgets.index(limit)+2)
        for delta in (-1, 1):
            service = [v+n*(limit+delta) for v, n in zip(times, counts, strict=True)]
            finish = elapsed(service, charges)[1]
            busy = (service[0]/NS+charges[0]*sum(WORK)+charges[1]+charges[2]*inner.SLOTS)/q.YEAR
            assert (finish-busy > D("1e-20")) == (delta > 0)


def experiment():
    first = inner.verified(FIRST)
    second = inner.verified(SECOND, confirm=True)
    charges = inner.charges(inner.matched_prices(first, second))["two"]
    assert sum(WORK) == inner.SQUARES and DEPTHS == [52, 56, 60, 60, 60, 60, 61, 61]
    complete_merges(charges)
    mask, limit = select(charges[0])
    assert mask == (16, 7, 7)
    ceiling(charges[0], limit)
    setup_limits(mask, charges)
    for ns in (D(".8"), CLOCK, limit, D("1.8"), D(2)):
        compare(mask, charges, ns)
    return mask, charges


def joint_edges(mask, ordinal, depth56, boundary):
    # Zero-based edges. The first reserved ordinal after the boundary
    # starts a new block, independently of the tail in the earlier pass.
    if ordinal < depth56:
        return (1,)
    if ordinal < boundary:
        return ()
    a, b, c = mask
    rank = (ordinal-boundary)%PERIOD
    return tuple(i for i, joint in enumerate((rank < a, rank+b >= PERIOD, rank < c), 2)
                 if joint)


def check_routes(folder, mask):
    program = even.compile_binary(folder, "dispatch")
    result = check_output([program, *map(str, mask)], text=True).split()
    assert result[:-1] == ["dispatch", *map(str, mask), "194"]
    assert 0 < float(result[-1]) <= DISPATCH
    print("Dispatch prefixes and worst ns", *result[-2:])
    # Vary the true number of earlier primes below its padded ceiling.
    # Include short prefixes that end before the reserved region does.
    cases = 0
    for earlier, upper in ((0, 0), (0, 7), (3, 7), (7, 7), (9, 11)):
        counts = [min(1, earlier), earlier, 0, 0, 0, 0, 0, 0]
        for length in range(earlier, upper+194):
            counts[2:] = [length]*4+[length+2]*2
            pending = [[] for _ in counts]
            for i, count in enumerate(counts):
                for ordinal in range(count):
                    joint = joint_edges(mask, ordinal, earlier, upper)
                    if i-1 in joint:
                        continue
                    pending[i].append(ordinal)
                    if i in joint:
                        pending[i+1].append(ordinal)
                # Physical marks commute. Publication uses the serial order.
                assert sorted(pending[i]) == list(range(count))
                assert all(not row for row in pending[i+2:])
            cases += 1
    print("Mixed-depth coverage cases", cases)


def timing_samples(folder, mask, *, depths=DEPTHS, seeds=SEEDS, exclude=()):
    layouts = {joint_edges(mask, i, 1, 2) for i in range(2+PERIOD)}
    assert layouts == {(), (1,), (2,), (3,), (2, 4)}
    times = layout_samples(folder, sorted(layouts), depths, seeds, exclude)
    assert set(times) == set(physical_calls(mask)) | {(i, i) for i in range(8)}
    return times


def layout_samples(folder, layouts, depths, seeds, exclude):
    """Time partitions specified by the zero-based boundaries to join."""
    executable = even.compile_binary(folder, "dualtime")
    sample = even.reference.SMALL.copy()
    used = set(exclude)
    for seed in (*dual.margin.SEEDS, *dual.SEEDS):
        used.update(even.draw(DEPTHS, seed))
    for seed in seeds:
        fresh = even.draw(depths, seed)[len(even.reference.SMALL):]
        assert used.isdisjoint(fresh) and set(sample).isdisjoint(fresh)
        sample.extend(fresh)
    controls = set(even.reference.SMALL)
    keys = [(p, t) for p in sample for t in range(1 if p in controls else 3)]
    hits, times = {}, {}
    for joint in layouts:
        assert set(joint) <= set(range(len(ENDS)-1))
        stops = [-1] + [i for i in range(len(ENDS)) if i not in joint]
        windows = [(left+1, right) for left, right in pairwise(stops)]
        ends = [ENDS[j] for i, j in windows]
        data = [str(len(ends)), " ".join(map(str, ends)), *map(str, sample)]
        lines = even.read_output(executable, data)
        for line, (prime, trial) in zip(lines, keys, strict=True):
            tag, *values = line.split()
            p, t, count, scalar, whole, *splits = map(int, values)
            assert tag == "time" and (p, t) == (prime, trial)
            assert min(scalar, whole, *splits) > 0
            assert hits.setdefault(p, count) == count
            if p in controls:
                assert count > 0
            for window, elapsed_ns in zip(windows, splits, strict=True):
                if p.bit_length() == depths[window[0]]:
                    times.setdefault(window, []).append(elapsed_ns)
    print("Timing layouts, high primes, checked whole rows, control hits",
          len(layouts), len(sample)-len(controls), len(layouts)*len(keys),
          [hits[p] for p in sorted(controls)])
    return times


def measured(mask, charges, samples):
    visits = overruns = 0
    for (i, j), times in sorted(samples.items()):
        budget = SETUP+CLOCK*sum(WIDTH[i:j+1])
        misses = sum(t > budget for t in times)
        assert len(times) % 48 == 0
        print("Span, visits, peak ns, peak fraction, misses", i+1, j+1,
              len(times), max(times), round(max(times)/budget, 6), misses)
        visits += len(times)
        overruns += misses
    print("Timing observations, overruns, all within budget", visits, overruns, not overruns)
    single = [GENERATE[i]+n*(SETUP+max(samples[i, i])) for i, n in enumerate(COUNTS)]
    peaks = {window: max(times) for window, times in samples.items()}
    # Keep the charge for a padded call at least as large as its replacement.
    peaks[1, 2] = max(peaks[1, 2], peaks[2, 2])
    shared = physical_times(physical_calls(mask), lambda i, j: peaks[i, j])
    for name, times in (("original", single), ("shared", shared)):
        print("Maxima with full setup, M4 and elapsed years", name,
              *(round(v, 5) for v in elapsed(times, charges)))


def paired_timing(folder, mask, confirm):
    flags = ["-DCOALESCE_TIMING"]
    if confirm:
        flags.append("-DCOALESCE_LONG")
    executable = even.compile_binary(folder, "dispatch", *flags)
    controls = even.reference.SMALL
    used = set()
    for seed in (*dual.margin.SEEDS, *dual.SEEDS, *SEEDS):
        used.update(even.draw(DEPTHS, seed))
    if confirm:
        for seed in range(20261220560, 20261220576):
            used.update(even.draw([56, 60], seed))
    blocks = 4 if confirm else 1
    size = blocks*PERIOD
    visits_per_arm = size*(2 if confirm else 1)
    panels = {(0, depth): [controls[i%len(controls)] for i in range(size)]
              for depth in (56, 60)}
    for panel in (1, 2):
        first = (20261220601 if confirm else 20261220560)+8*blocks*(panel-1)
        primes = []
        for seed in range(first, first+8*blocks):
            fresh = even.draw([56, 60], seed)[len(controls):]
            assert used.isdisjoint(fresh)
            used.update(fresh)
            primes.extend(fresh)
        for depth in (56, 60):
            panels[panel, depth] = [p for p in primes if p.bit_length() == depth]
    assert all(len(row) == size for row in panels.values())
    data = [f"{panel} {depth} "+" ".join(map(str, row)) for (panel, depth), row in panels.items()]
    output = check_output([executable, *map(str, mask)], input="\n".join(data)+"\n",
                          timeout=30, text=True)
    lines = iter(output.splitlines())
    dispatch = next(lines).split()
    assert dispatch[:-1] == ["dispatch", *map(str, mask), "194"]
    assert 0 < float(dispatch[-1]) <= DISPATCH
    print("Matched timing dispatch worst ns", dispatch[-1])
    for panel, depth in panels:
        visits = []
        for index in range(16 if panel else 1):
            tag, *fields = next(lines).split()
            p, k, r, lead, hits, single, joint = map(int, fields)
            assert tag == "paired" and (p, k, r) == (panel, depth, index)
            assert lead == ((r%4 in (1, 2)) != (panel == 2)) and min(single, joint) > 0
            visits.append((single, joint, lead))
        if not panel:
            assert hits > 0
            print("Paired control depth and hits", depth, hits)
            continue
        groups = [visits, visits[:8], visits[8:]]
        groups.extend([row for row in visits if row[2] == first] for first in (0, 1))
        assert all(len(rows) == 8 for rows in groups[1:])
        ratios = [sum(v[1] for v in rows)/sum(v[0] for v in rows) for rows in groups]
        ratios.append(median(joint/single for single, joint, _ in visits))
        print("Panel, depth, ns per prime, wins, savings % pooled/halves/leads/median, pass",
              panel, depth, *(round(mean(v[i] for v in visits)/visits_per_arm, 3) for i in (0, 1)),
              sum(joint < single for single, joint, _ in visits),
              *(round(100*(1-r), 5) for r in ratios), max(ratios) < 1)
    assert next(lines, None) is None


def verify_supply(folder):
    widths, raw = dual.physical()
    assert raw == inner.ADDED_RAW
    tables = dual.census(folder, widths)
    slots = dual.validate_supply(widths, tables)
    assert [s[0] for s in slots] == [row[2] for row in FROZEN]
    assert [s[1] for s in slots] == [row[3] for row in FROZEN]
    scores = [cost.verify(dual.total(tables[2]), FROZEN)[0]]
    scores.extend(even.score(slots, level, ENDS, DEPTHS) for level in (17, 18))
    scores = [round(s, 9) for s in scores]
    print("Reproduced scores", *scores)
    assert scores == list(map(D, (".500083251", ".500073274", ".500073960")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--confirm", action="store_true", help="run the longer matched CPU panel only after pricing")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        mask, charges = experiment()
        with TemporaryDirectory(prefix="quartic-coalesce-") as tmp:
            folder = Path(tmp)
            if args.confirm:
                paired_timing(folder, mask, True)
            else:
                check_routes(folder, mask)
                measured(mask, charges, timing_samples(folder, mask))
                paired_timing(folder, mask, False)
                verify_supply(folder)
