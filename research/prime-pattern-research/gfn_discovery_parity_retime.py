"""Check the inverse-first parity dispatch, its live frontier and physical replay."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_discovery_parity_chain as chain
import gfn_discovery_parity_kernel as parity
import gfn_discovery_parity_work as work
import gfn_discovery_shift_schedule as shift
from gfn_discovery_shift_schedule import SEEDS, TASKS, TILES, WIDTH, dispatch, order, seam
from gfn_dither_device import initializer
from gfn_five_sources import _replace


EPOCHS = 141
BLOCKS = 40
FREE = 8
SLACK = EPOCHS*BLOCKS-2*TASKS
PEAKS = 54


def attainable(cap, limit):
    """Allow arbitrary slack and bootstrap placement. Keep the most forwards
    completed at each (carry, inverse, peak) triple. Earlier forwards free
    images sooner and any later vacated slots can stay empty.
    """
    states = {(0, 0, 0): 0}
    for epoch in range(EPOCHS):
        following = {}
        remaining = max(0, EPOCHS-epoch-2)
        for (tiles, inverses, peaks), forwards in states.items():
            ready = tiles < TILES and inverses >= min(TASKS, WIDTH*(tiles+1)+SEEDS)
            for carry in range(1+int(ready)):
                if tiles+carry+remaining < TILES:
                    continue
                # The last two epochs cannot have inverses. Give all other
                # future waves eight free slots, and each peak 32 more.
                for peak in range(1+int(peaks < limit)):
                    future = FREE*max(0, remaining-1)+(BLOCKS-FREE)*(limit-peaks-peak)
                    least = max(FREE*carry+1 if peak else 0, TASKS-inverses-future,
                                BLOCKS*(epoch+1)-SLACK-inverses-WIDTH*tiles)
                    most = min(BLOCKS if peak else FREE*carry, TASKS-inverses,
                               cap+forwards-inverses)
                    for inv in range(least, most+1):
                        key = tiles+carry, inverses+inv, peaks+peak
                        done = min(WIDTH*tiles, forwards+BLOCKS-inv)
                        if done > following.get(key, -1):
                            following[key] = done
        states = following
    return any(states.get((TILES, TASKS, k)) == TASKS for k in range(limit+1))


def make_trace(cap):
    widths = [BLOCKS]*(EPOCHS-1)+[BLOCKS-SLACK]
    return shift.assign(shift.counts(widths, cap, True, inverse_first=True))


def check_words(trace, epochs):
    """Validate the physical table independently of the solver and price model."""
    groups, gaps = order.schedule(epochs)
    assert all(g == groups[0] for g in groups)
    order.transfer(groups[0])
    assert seam.score(trace, 3)[1] == len(epochs)
    live = area = maximum = peaks = 0
    for row in epochs:
        live += sum(word & 3 == 2 for word in row)
        area += live
        maximum = max(live, maximum)
        live -= sum(word & 3 == 1 for word in row)
        busy = row[FREE:] if row[-1] >> 24 != 255 else row
        peaks += any(word & 3 == 2 for word in busy)
    assert live == 0
    print("Epochs, max live, area, inverse peaks, tile gaps",
          len(epochs), maximum, area, peaks, dict(gaps))
    return maximum, peaks


def staged(epochs):
    assert len(epochs) == EPOCHS
    data = parity.sources()
    data[dispatch.TABLE] = initializer(initializer(row) for row in zip(*epochs, strict=True))
    data[dispatch.HEADER] = _replace(data[dispatch.HEADER], "epochs = 142;", f"epochs = {EPOCHS};")
    assert order.words(data[dispatch.TABLE], EPOCHS) == epochs
    # A stale 142-iteration loop would execute the first implicit zero column.
    order.rejected(lambda: order.schedule(epochs+[[0]*BLOCKS]), "carry group")
    rejected = 0
    for slot, word in enumerate(epochs[0]):
        index = order.half_field(word)
        if index is None or (index >= WIDTH and index not in seam.NEEDED):
            continue
        reason = "late inverse" if index < WIDTH else "bootstrap dependency"
        bad = [row.copy() for row in epochs]
        bad[0][slot], bad[1][0] = bad[1][0], bad[0][slot]
        order.rejected(lambda: order.schedule(bad), reason)
        rejected += 1
    assert rejected == WIDTH+SEEDS
    return data


def loads(epochs, prices, loop):
    """Add the maximum paired load per epoch directly from the dispatch words."""
    def cost(row, weights):
        def pair(word):
            lower = ("idleI", "F", "I")[word & 3]
            tile = word >> 24
            upper = "idleC" if tile == 255 else "B" if tile == 0 else "C"
            return weights[lower]+weights[upper]
        return max(map(pair, row))

    return tuple(2*(price["entry"]-(142-len(epochs))*delta)+sum(cost(row, price) for row in epochs)
                 for price, delta in zip(prices, loop, strict=True))


def check_prices(root, variants):
    with redirect_stdout(None):
        baseline, raw = work.trial(root/"parity")
        code, times = work.inspect(root/"parity")
    prices = [raw[1, key] for key in work.AXES]
    loop = (10, 59, 1)
    for name, body in code.items():
        if "pipeline" in name:
            assert "0x8e" in body[2026]
            timing = [times[name][i] for i in (8, 9, *range(2025, 2033))]
            assert (len(timing), sum(d for d, _ in timing), sum(bool(w) for _, w in timing)) == loop
    for label, epochs in variants.items():
        value = loads(epochs, prices, loop)
        counts = work.role_counts(zip(*epochs, strict=True))
        total = tuple(sum(counts[k]*v for k, v in p.items())-counts["entry"]*(142-len(epochs))*step
                      for p, step in zip(prices, loop, strict=True))
        trial = dict(baseline, peak=tuple(work.WIDTH*x for x in value), sum=total)
        if label == "original":
            assert trial == baseline
        if label == "cap128":
            for p, step, actual in zip(prices, loop, value, strict=True):
                delta = p["I"]-p["F"]
                assert 0 < delta < p["C"]-p["idleC"] <= p["B"]-p["idleC"]
                assert 4*(p["B"]-p["idleC"]) <= 3*(p["F"]-p["idleI"])
                assert p["idleI"]+p["idleC"] > delta
                bound = EPOCHS*p["F"]+127*p["C"]+p["B"]+13*p["idleC"]+PEAKS*delta
                assert actual == bound+2*(p["entry"]-step)
            assert all(x < y for x, y in zip(trial["peak"], baseline["peak"], strict=True))
        print(label, "peak weights, boundary saving %", value, work.percent(baseline["peak"], trial["peak"]))
        for length in (32, 33):
            for mode in ("peak", "sum"):
                old = work.slice_work(baseline, length, mode)
                new = work.slice_work(trial, length, mode)
                print(label, length, mode, "slice saving %", work.percent(old, new))


def cache(trace):
    """Sensitivity only. Vary available capacity for data and draws together."""
    lru = seam.work.lru
    result = []
    for striped in (False, True):
        visits = seam.work.trace_for(trace, striped)
        for capacity in sorted(lru.CAPACITIES):
            assert lru.compressed(visits, 4, capacity) == lru.literal(visits, 4, capacity)
            result.append(sum(lru.compressed(visits, lru.ROWS, capacity)))
    return result


def study(root, replay, traffic):
    assert not attainable(127, PEAKS)
    assert attainable(128, PEAKS) and attainable(127, PEAKS+1)
    base = seam.move(seam.work.make_plan(10, True)[0])
    variants = {"original": shift.packed(base), "permuted": shift.packed(base, inverse_first=True)}
    assert variants["original"] == order.words(shift.table())
    for epochs in variants.values():
        check_words(base, epochs)
    if traffic:
        control = cache(base)
        print("Control data and draw sectors", control)
    # Compare a low-area plan on exactly the same 141 widths as the peak optimum.
    for label, cap, expected in (("local", 108, 128), ("cap108", 108, 68),
                                 ("cap126", 126, 55), ("cap128", 128, PEAKS)):
        trace = shift.plan(cap) if label == "local" else make_trace(cap)
        epochs = shift.packed(trace, inverse_first=True)
        assert check_words(trace, epochs) == (cap, expected)
        variants[label] = epochs
        if traffic:
            delta = [a-b for a, b in zip(cache(trace), control, strict=True)]
            print(label, "extra sectors, grouped then striped at 3, 3.5, 4 MiB", delta)
    check_prices(root, variants)
    data = staged(variants["cap128"])
    if replay:
        with TemporaryDirectory() as tmp:
            parity.compile_paths(Path(tmp), data, True)
        with TemporaryDirectory() as tmp:
            chain.replay(Path(tmp), data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule and native checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="archived 142-epoch build directory containing parity/")
    parser.add_argument("--replay", action="store_true", help="compile and replay the full-length CPU chain")
    parser.add_argument("--traffic", action="store_true", help="check data and draw cache sensitivity")
    args = parser.parse_args()
    study(args.root, args.replay, args.traffic)
