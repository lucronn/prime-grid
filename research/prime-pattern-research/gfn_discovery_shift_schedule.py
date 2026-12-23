"""Offline retiming of the shifted carry with a cap on live half-field images.

Each of 128 tiles requires 22 inverse columns, one synchronized carry and
22 forward columns, all in distinct epochs. A column image remains live
through its forward epoch. With 40 column slots, 5632 jobs require at least
141 epochs. In a 141-epoch plan, tiles 125, 126 and 127 must carry by epochs
138, 139 and 140 (one-based), leaving time for the final forwards.

At the start of epoch 138 at least 126*22+11 inverses must be done, counting
the eleven odd halves of tile 127 needed by bootstrap. At most 137*40-2783
forwards can be done. By the end of that epoch 127*22+11 inverses must be
done. Thus at least 2805-2697 = 108 images are live. The witness at 108
meets this bound. The DP optimizes each specified width sequence only.
"""

from argparse import ArgumentParser
from collections import deque
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_aligned_octet_seam as seam
import gfn_discovery_shift_order as order
import gfn_discovery_shift_slice as subset
from gfn_aligned_octet_rootsets import indexed
from gfn_discovery_direct_kernel import dispatch, table
from gfn_discovery_direct_price import price, retimed
from gfn_dither_device import initializer
from gfn_five_sources import _replace


TILES, WIDTH, TASKS = order.TILES, order.HALVES, order.COUNT
SEEDS = len(seam.NEEDED)
# Column slots per epoch. Put up to eight columns on the carry-free SMs
# at epoch 140 in the longer plans. At 98 the epoch has only carry work.
WIDTHS = {
    89: [38, 29]+[40]*137+[8, 40, 37],
    98: [33]+[40]*138+[0, 40, 39],
    108: [40]*140+[32],
    140: [33]+[40]*139+[39],
}

# Shift profiles from gfn_discovery_direct_paths.metrics at both endpoints
# for both multipliers. If the shorter loop compiles identically, remove
# PCs 11, 12, 2318..2325 once from each half's common charge.
PROFILES = {
    "visits": dict(entry=1426, I=819, F=816, idleI=20, C=409, B=433, idleC=11),
    "distance_low": dict(entry=8378, I=1609, F=1641, idleI=62, C=861, B=942, idleC=41),
    "distance_high": dict(entry=8378, I=1609, F=1641, idleI=62, C=865, B=945.75, idleC=41),
    "waits": dict(entry=142, I=38, F=42, idleI=2, C=17, B=18.6875, idleC=2),
}
LOOP = (10, 59, 59, 1)


def counts(widths, cap, locality, *, inverse_first=False):
    """Minimize cumulative live images, then forward and inverse peak counts.

    Setting locality=False skips the area objective. For the parity kernel,
    inverse_first prioritizes inverse peaks, then area and inverse waves.
    At a fixed epoch the completed carries and inverses determine all
    remaining dependencies.
    Ordered tile prefixes suffice, with the eleven seam inverses done first.
    """
    assert sum(widths) == 2*TASKS and max(widths) <= 40
    costs = {(0, 0): (0, 0, 0)}
    history = []
    columns = 0
    for epoch, slots in enumerate(widths):
        next_costs, parents = {}, {}
        for (tiles, inverses), (first, second, inverses_high) in costs.items():
            forwards = columns-inverses
            # Only earlier carries release forwards. Allocate new inverses
            # before releasing this epoch's forward images.
            least = max(0, slots+forwards-WIDTH*tiles)
            most = min(slots, TASKS-inverses, cap+forwards-inverses)
            required = min(TASKS, WIDTH*(tiles+1)+SEEDS)
            ready = tiles < TILES and inverses >= required
            for carry in range(int(ready)+1):
                if not carry and (not slots or epoch == 1):
                    continue
                # One epoch after the last carry is needed for its forwards.
                remaining = max(0, len(widths)-epoch-2)
                if tiles+carry+remaining < TILES:
                    continue
                # The first eight blocks have no carry. On a narrow wave
                # any column runs on one of these blocks.
                free = 8 if carry and slots > 8 else 0
                for inv in range(least, most+1):
                    live = inverses+inv-forwards
                    area = live if locality else 0
                    if inverse_first:
                        cost = (first+int(inv > free), second+area, inverses_high+int(inv > 0))
                    else:
                        cost = (first+area, second+int(slots-inv > free), inverses_high+int(inv > 0))
                    state = tiles+carry, inverses+inv
                    if state not in next_costs or cost < next_costs[state]:
                        next_costs[state] = cost
                        parents[state] = tiles, inverses
        costs = next_costs
        history.append(parents)
        columns += slots

    state = TILES, TASKS
    if state not in costs:
        raise ValueError(f"infeasible width sequence at cap {cap}")
    result = []
    for slots, parents in zip(reversed(widths), reversed(history), strict=True):
        tiles, inverses = parents[state]
        inv = state[1]-inverses
        result.append((inv, state[0]-tiles, slots-inv))
        state = tiles, inverses
    assert state == (0, 0)
    return result[::-1]


def plan(cap, *, locality=True):
    return assign(counts(WIDTHS[cap], cap, locality))


def assign(waves):
    """Return (inverse, carried halves, forward) lists for seam.score/debit.

    Reserve adjacent jobs first and place any excess in deadline order.
    The empty leading marker places bootstrap at index 2 in lru.batches.
    """
    deadlines = [e for e, (_, carry, _) in enumerate(waves) if carry]
    assert len(deadlines) == TILES and deadlines[0] == 1
    forward, _ = seam.work.reserve([f for _, _, f in waves], deadlines, False)
    inverse = [[] for _ in waves]
    inverse[0] = sorted(seam.NEEDED)
    carry = [[] for _ in waves]
    backlog = deque()
    for tile, epoch in enumerate(deadlines):
        carry[epoch] = list(range(tile*WIDTH, (tile+1)*WIDTH))
        jobs = [j for j in carry[epoch] if j not in seam.NEEDED]
        space = waves[epoch-1][0]-len(inverse[epoch-1])
        split = max(0, len(jobs)-space)
        inverse[epoch-1].extend(jobs[split:])
        backlog.extend(jobs[:split])
    for jobs, (inv, _, _) in zip(inverse, waves, strict=True):
        jobs.extend(backlog.popleft() for _ in range(inv-len(jobs)))
        jobs.sort()
    assert not backlog
    trace = [([], [], []), *zip(inverse, carry, forward, strict=True)]
    assert seam.score(trace, 1)[1] == len(waves)
    return trace


def packed(trace, *, inverse_first=False):
    """Return epoch-major dispatch words for the physical address checker."""
    epochs = []
    for inverse, carry, forward in trace:
        if not (inverse or carry or forward):
            continue
        tile = carry[0]//WIDTH if carry else 255
        row = [255 << 24]*8+[tile << 24]*32
        groups = [(forward, 1), (inverse, 2)]
        if inverse_first:
            groups.reverse()
        block = 0
        for jobs, action in groups:
            for job in jobs:
                row[block] |= (job//2 << 13) | (job%WIDTH//2 << 4) | (job%2 << 3) | action
                block += 1
        epochs.append(row)
    return epochs


def check(trace, cap):
    epochs = packed(trace)
    groups, _ = order.schedule(epochs)
    assert all(times == groups[0] for times in groups)
    order.transfer(groups[0])
    assert seam.score(trace, 3)[1] == len(epochs)
    active = set()
    peak = 0
    for inverse, _, forward in trace:
        active.update(inverse)
        peak = max(peak, len(active))
        active.difference_update(forward)
    assert not active and peak <= cap
    if len(epochs) == 141:
        assert peak >= 108
    loads = tuple(retimed(trace, weights)-2*(142-len(epochs))*delta
                  for weights, delta in zip(PROFILES.values(), LOOP, strict=True))
    print(cap, len(epochs), peak, *loads, seam.debit(trace))
    return loads


def indexed_costs(trace):
    """Keep the 18 traffic prices paired by map, access order and capacity."""
    cases = {(name, striped, ways): (bare-control+extra+fills)/10000
             for name, striped, ways, control, bare, extra, fills, _ in indexed(trace)}
    assert len(cases) == 18
    worst = max(cases, key=cases.get)
    print("Indexed peak us, map, striped, ways", cases[worst], *worst)
    return cases


def replay_shorter(cap=140):
    """Compile the 141-row alternative and execute its full connected replay."""
    trace = plan(cap)
    epochs = packed(trace)
    assert len(epochs) == 141
    body = initializer(initializer(row) for row in zip(*epochs, strict=True))
    header = dispatch.HEADER
    for point in ("low", "high"):
        data = subset.sources(point)
        data[dispatch.TABLE] = body
        data[header] = _replace(data[header], "epochs = 142;", "epochs = 141;")
        print("Shortened schedule, cap", point, cap)
        with TemporaryDirectory() as folder:
            subset.device_checks(Path(folder), point, data)
        with TemporaryDirectory() as folder:
            subset.replay(Path(folder), point, data)


def study(traffic=False):
    base = seam.move(seam.work.make_plan(10, True)[0])
    assert packed(base) == order.words(table())
    print("Cap, epochs, peak live, visits, low/high distance, waits, phase debit (us)")
    reference = check(base, 89)
    assert reference == (171674, 360193, 360704.75, 8397.6875)
    if traffic:
        weights = dict(entry=294, I=897, F=899, C=475, B=493, idleI=23, idleC=13)
        control = retimed(base, weights)
        baseline = indexed_costs(base)
        assert control == 189218 and max(baseline.values()) == 115.0209
    for locality in (True, False):
        print("Minimize live area first" if locality else "Minimize path counts only")
        for cap in WIDTHS:
            trial = plan(cap, locality=locality)
            loads = check(trial, cap)
            assert all(a < b for a, b in zip(loads, reference, strict=True))
            if traffic and locality:
                saved = price.HALF_WEIGHT*(control-retimed(trial, weights))
                saved += price.BARRIER*(142-len(packed(trial)))
                costs = indexed_costs(trial)
                assert baseline.keys() == costs.keys()
                paired = {key: float(saved)+baseline[key]-costs[key] for key in baseline}
                worst = min(paired, key=paired.get)
                print("Work and wait us, saving at separate peaks",
                      float(saved), float(saved)+max(baseline.values())-max(costs.values()))
                print("Paired savings us, min, max, positive cases, worst map, striped, ways",
                      paired[worst], max(paired.values()), sum(v > 0 for v in paired.values()), *worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--traffic", action="store_true", help="run all 18 cache stresses per locality plan")
    parser.add_argument("--replay", type=int, nargs="?", const=140, choices=(108, 140),
                        help="execute a 141-round plan at the selected image cap (default 140)")
    args = parser.parse_args()
    study(args.traffic)
    if args.replay:
        replay_shorter(args.replay)
