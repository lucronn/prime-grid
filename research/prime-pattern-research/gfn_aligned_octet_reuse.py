"""Short-lag reservation and exact LRU comparisons for in-place octet tasks."""

from collections import Counter, deque
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_aligned_octet_lru as lru
from gfn_aligned_octet_placement import BARRIER_US, ORIGINAL, PER_STEP_US, WORK, columns
from gfn_aligned_octet_traffic import HURDLE, ROOT
from gfn_five_sources import _replace

WIDTH, HELD, TASKS = lru.WIDTH, lru.HELD, lru.TASKS


def reserve(counts, deadlines, inverse):
    """Match adjacent tasks first, then assign remaining capacity in time order."""
    jobs = [[] for _ in counts]
    backlog = deque()
    for tile, when in enumerate(deadlines):
        start = tile*WIDTH
        if inverse and start == HELD:
            continue
        e = when-1 if inverse else when+1
        adjacent = min(WIDTH, counts[e])
        split = WIDTH-adjacent if inverse else adjacent
        early = range(start, start+split)
        late = range(start+split, start+WIDTH)
        jobs[e].extend(late if inverse else early)
        backlog.extend(early if inverse else late)
    delayed = len(backlog)
    for e, count in enumerate(counts):
        for _ in range(count-len(jobs[e])):
            j = backlog.popleft()
            gap = deadlines[j//WIDTH]-e
            assert (gap if inverse else -gap) >= 2
            jobs[e].append(j)
        jobs[e].sort()
    assert not backlog
    return jobs, delayed


def make_plan(r, prefer_adjacent):
    """Obtain the actual clipped count sequence independently of sector order."""
    counts = list(lru.pattern(r, 2))
    deadlines = [e for e, (_, _, carry) in enumerate(counts) if carry]
    assert len(deadlines) == lru.TILES and deadlines[0] == 2
    inv, fwd = [], []
    inverted = forwarded = ready = 0
    for ni, nf, step in counts:
        inv.append(list(range(inverted, min(inverted+ni, HELD))))
        fwd.append(list(range(forwarded, min(forwarded+nf, ready))))
        inverted += len(inv[-1])
        forwarded += len(fwd[-1])
        ready += step*WIDTH
    assert inverted == HELD and forwarded == ready == TASKS
    best = None
    if prefer_adjacent:
        inv, di = reserve(list(map(len, inv)), deadlines, True)
        fwd, df = reserve(list(map(len, fwd)), deadlines, False)
        best = di, df
    inv[0][:0] = range(HELD, TASKS)
    carry = [[] for _ in counts]
    for tile, e in enumerate(deadlines):
        carry[e] = list(range(tile*WIDTH, (tile+1)*WIDTH))
    plan = list(zip(inv, carry, fwd, strict=True))
    score, lags = verify(plan)
    assert columns(r, 58+2*r, 660) == (len(plan), score)
    delays = tuple(sum(h.values())-h[1] for h in lags)
    if best is not None:
        assert delays == best
    return plan, score, delays, tuple(max(h) for h in lags)


def verify(plan):
    """No producer and consumer for one task may share an epoch."""
    done = [0]*TASKS
    last = [-1]*TASKS
    lags = (Counter(), Counter())
    next_tile = critical = 0
    for e, (inv, carry, fwd) in enumerate(plan):
        assert len(inv)+len(fwd) <= 40
        assert len(set(inv+carry+fwd)) == len(inv+carry+fwd)
        if carry:
            if not next_tile:
                assert e == 2 and done[HELD:] == [1]*WIDTH
            assert carry == list(range(next_tile*WIDTH, (next_tile+1)*WIDTH))
            next_tile += 1
        for role, group in enumerate((inv, carry, fwd)):
            for j in group:
                assert 0 <= j < TASKS and done[j] == role and last[j] < e
                if role and (role == 2 or j < HELD):
                    lags[role-1][e-last[j]] += 1
                done[j] += 1
                last[j] = e
        loads = [1039]*len(fwd)+[1022]*len(inv)+[0]*(40-len(inv)-len(fwd))
        critical += max(v+660*int(bool(carry) and sm >= 8) for sm, v in enumerate(loads))
    assert next_tile == lru.TILES and done == [3]*TASKS
    return critical, lags


def trace_for(plan, striped):
    waves = []
    for inv, carry, fwd in plan:
        draws = [TASKS+carry[0]//WIDTH] if carry else []
        waves.append(((inv, carry+draws, fwd), (inv, carry, fwd)))
    return list(lru.batches(waves, 0, striped))


def margin(gain, counts, baseline, fraction=1):
    delta_mib = (sum(counts)-sum(baseline))/32768
    return gain-HURDLE-fraction*3.2768*delta_mib


def gain_for(plan, critical):
    return PER_STEP_US*(ORIGINAL-critical)*20480/WORK-(len(plan)-130)*BARRIER_US


def score_plan(plan, critical, label):
    gain = gain_for(plan, critical)
    results = {}
    margins = []
    for striped in (False, True):
        trace = trace_for(plan, striped)
        for sectors in lru.CAPACITIES:
            counts = lru.compressed(trace, lru.ROWS, sectors)
            results[sectors, striped] = counts
            traffic = 176+sum(counts)/32768
            baseline = 445.390625 if striped or sectors == 192 else 360.140625
            assert counts[0]-counts[1] == 4*32768+512
            debit = 3.2768*(traffic-baseline)
            net, quarter = gain-HURDLE-debit, gain-HURDLE-debit/4
            margins.append(net)
            print(label, sectors/64, int(striped), *(round(x, 6) for x in (traffic, net, quarter)))
            if sectors == 224 and not striped and net <= 0:
                return net, results
    return min(margins), results


def control(r):
    waves, critical, slots = lru.schedule(r, 2)
    counts = lru.compressed(lru.batches(waves, slots, False), lru.ROWS, 224)
    cost = 3.2768*(176+sum(counts)/32768-360.140625)
    observed = gain_for(waves, critical)-HURDLE-cost
    expected = {7: -10.580917, 8: -16.162969, 9: -32.271252, 10: -61.933420}
    assert abs(observed-expected[r]) < .000001


def simulator():
    """Retain the original LRU and the original three-slot address control."""
    code = (ROOT/"gfn_warp_ring.cpp").read_text().split("int main(")[0]
    edits = [
        ("using Schedule = std::array<Epoch,last_epoch+1>;", "using Schedule = std::vector<Epoch>;"),
        ("    Schedule schedule;", "    Schedule schedule(last_epoch+1);"),
        ("wave.forward.size() <= 20", "wave.forward.size() <= 40"),
        ("int physical(int tag) {", "int placement = 0;\nint physical(int tag) {"),
        ("constexpr int draws = image+3*sectors*group_size;",
         "const int draws = placement ? image : image+3*sectors*group_size;"),
        ("    if (group < work_groups)", """    if (placement == 2 && group < work_groups)
        return (((group/sectors)*fields+field)*rows+row)*sectors+group%sectors;
    if (group < work_groups)"""),
        ("if (external || task >= held)", "if (placement || external || task >= held)"),
        ("int capacity, Order order) {\n    Cache cache(capacity);",
         "int capacity, Order order, Index index) {\n    Cache cache(capacity,index);"),
    ]
    for old, new in edits:
        code = _replace(code, old, new)
    return code+(ROOT/"gfn_aligned_octet_reuse.h").read_text()


def literal_panel():
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"replay"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-Wno-unused-function", "-Wno-unused-const-variable", "-x", "c++", "-", "-o", binary],
            input=simulator(), text=True, check=True, timeout=20)
        result = run([binary], check=True, text=True, capture_output=True, timeout=30)
    panel = {}
    for row in result.stdout.splitlines():
        variant, index, size, striped, fills, drains = map(int, row.split())
        key = variant, index, size, striped
        assert key not in panel
        panel[key] = fills, drains
    assert len(panel) == 72
    return panel


def address_stress(plan, results):
    assert plan == make_plan(8, False)[0]
    gain = gain_for(plan, verify(plan)[0])
    panel = literal_panel()
    controls = {
        (1, 8): (360.141, 445.391), (1, 7): (360.141, 445.391), (1, 6): (445.391, 445.391),
        (2, 8): (369.104, 369.737), (2, 6): (369.414, 370.406),
        (3, 8): (377.648, 413.983), (3, 6): (585.095, 463.132),
        (4, 8): (365.134, 405.985), (4, 6): (486.892, 445.899),
    }
    for (index, size), values in controls.items():
        for striped, expected in enumerate(values):
            actual = 176+sum(panel[0, index, size, striped])/32768
            assert abs(expected-actual) < .000501
    for variant in (1, 2):
        for (sectors, striped), expected in results.items():
            assert panel[variant, 1, sectors//32, striped] == expected
    print("Index, ways, striped, three-slot / original-wide / tile MiB, full and quarter margins")
    for (variant, index, size, striped), baseline in panel.items():
        if variant:
            continue
        trials = [panel[v, index, size, striped] for v in (1, 2)]
        traffic = [176+sum(counts)/32768 for counts in [baseline]+trials]
        margins = [margin(gain, x, baseline, f) for f in (1, .25) for x in trials]
        print(index, 2*size, striped, *(round(x, 5) for x in traffic+margins))


def study():
    winners = []
    for r in range(7, 11):
        control(r)
        for mode in (False, True):
            plan, critical, delays, longest = make_plan(r, mode)
            label = f"{r}-{'reserve' if mode else 'fifo'}"
            print(label, "H, delays, maximum lags", critical, delays, longest)
            floor, results = score_plan(plan, critical, label)
            if floor > 0:
                winners.append((floor, label, plan, results))
    if winners:
        floor, label, plan, results = max(winners)
        print("Best", label, round(floor, 6))
        return plan, results
    return None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    address_stress(*study())
