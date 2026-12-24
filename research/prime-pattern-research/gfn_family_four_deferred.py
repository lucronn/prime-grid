"""Defer one three-bit lookup per thread and replay the archived fourth-power screen."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import gfn_family_four_cascade as replay
import gfn_family_four_filter_model as model
import gfn_family_four_inline as inline
from gfn_family_four_filter_model import SIDE, TARGET, wave
from gfn_five_sources import _replace

LAST = "0ac5fb8a26d3c814c437d19b802273e56c960fa23d0aaba31aed7c4c495ce0e1"
THREADS = 320
ROWS = np.arange(SIDE, dtype=np.uint32)


def schedule(high, crossing, slots, threads):
    """Each lane holds its first slots single-bucket admissions until the drain."""
    eligible = high & ~crossing
    padded = np.pad(eligible, (0, -SIDE % threads)).reshape(-1, threads)
    order = np.cumsum(padded, axis=0).ravel()[:SIDE]
    immediate = ROWS[high & (~eligible | (order > slots))]
    drains = [ROWS[eligible & (order == i)] for i in range(1, slots+1)]
    assert np.array_equal(np.sort(np.concatenate([immediate, *drains])), ROWS[high])
    for group in drains:
        assert len(np.unique(group % threads)) == len(group)
    return immediate, drains


def score(left, query, slots, threads=THREADS, damage=None):
    head, link, _ = replay.lists(left)
    bitmap = replay.aggregate(left >> 22, model.signature(left, TARGET))
    high, crossing = model.admitted(bitmap, query, TARGET)
    assert np.all(high[crossing])
    immediate, drains = schedule(high, crossing, slots, threads)
    overflows = len(immediate)-crossing.sum() if slots else 0
    if damage == "overflow":
        immediate = immediate[crossing[immediate]]
    if damage == "drain":
        drains = []
    upper, lower = query >> 22, (query-np.uint32(12)) >> 22
    masks, banks = replay.requests(ROWS, upper)
    # Charge the original second bitmap access even when the new source
    # can tell from the query that both lists are required.
    extra, cost = replay.requests(ROWS[crossing], lower[crossing])
    masks += extra
    banks += cost
    groups = [(immediate, upper, query, ROWS), (ROWS[crossing], lower, query, ROWS)]
    for indices in drains:
        owners = indices % threads
        original = np.zeros(threads, dtype=np.uint32)
        original[owners] = indices
        groups.append((owners, upper[original], query[original], original))
    heads = links = compared = 0
    hits = []
    for lanes, bucket, values, original in groups:
        count, cost = replay.requests(lanes, bucket[lanes])
        heads += count
        banks += cost
        issued, service, checks, pairs = replay.walk(values, lanes, bucket, head[bucket[lanes]], link)
        links += issued
        banks += service
        compared += checks
        hits.extend((int(original[j]), i) for j, i in pairs)
    stats = (masks, heads, links, masks+heads+links, banks, compared, high.sum(), crossing.sum(), overflows)
    return stats, sorted(hits)


def controls():
    # Every query finds its own tag, so a dropped drain or overflow is visible.
    left = ROWS*np.uint32(1219193)
    left[:8] = [0, 0, 4092, 4095, 65532, model.SPAN-4, 2**32-4, 2**32-1]
    query = left & np.uint32(0xfffffffc)
    query[:8] = [0, 12, 4096, 4096, 65536, model.SPAN, 0, 8]
    expected = inline.oracle(left, query)
    assert len(expected) > SIDE
    for threads in wave.THREADS:
        for slots in (0, 1, 2):
            stats, pairs = score(left, query, slots, threads)
            assert pairs == expected and stats[6] == SIDE
    for damage in ("overflow", "drain"):
        assert score(left, query, 1, damage=damage)[1] != expected
    empty = np.full(SIDE, 1 << 23, dtype=np.uint32)
    assert score(np.zeros(SIDE, dtype=np.uint32), empty+128, 1)[0][6] == 0
    print("Dense pairs, overflow and drain faults caught, empty bitmap", len(expected))


def evaluate(rows, first):
    records = []
    for left, query, checks in rows:
        expected = inline.oracle(left, query)
        assert len(expected) == checks
        trials = []
        for slots in (0, 1, 2):
            stats, actual = score(left, query, slots)
            assert actual == expected
            trials.append(stats)
        assert all(s[5:8] == trials[0][5:8] for s in trials)
        records.append(trials)
    counts = np.asarray(records)
    assert rows["checks"].sum() == (3 if first else 1)
    if first:
        assert counts[:, 0, [6, 5, 2]].sum(axis=0).tolist() == [4291, 18590, 14016]
    passed = True
    print("Positions", "first" if first else "last", "exact checks", rows["checks"].sum())
    print("Panels, slots, masks, heads, links, total, banks, comparisons, high, low, overflow, savings")
    for label, section in (("8-9", counts[:32]), ("10-11", counts[32:]), ("all", counts)):
        totals = section.sum(axis=0)
        for i, line in enumerate(totals):
            print(label, i, *line, *(1-line[3:5]/totals[0, 3:5]))
        passed &= 4*totals[1, 3] <= 3*totals[0, 3] and 10*totals[1, 4] <= 9*totals[0, 4]
    return passed


def deferred(source):
    """Keep one shared list-walk body for overflows and the final drain."""
    code = model.filtered(source)
    code = _replace(code, """        // A zero mask admits both lists across a 4096-cell boundary.
        const U required = (r&4095u)<12u ? 0u : signature(r);
""", "")
    code = _replace(code, "            if ((bitmap[h]&required)!=required) continue;\n", "")
    return _replace(code, """        for (U i=lane; i<side; i+=stride) {
            const U rank = axis*side+i;
            const U value = table.key(p,plan.terms[rank],sample_keys ? audit+rank : nullptr);
            if (axis==0) table.insert(i,value);
            else table.probe(p,plan,scale,i,0u-value,out,hits,capacity);
        }""", """        if (axis==0) {
            for (U i=lane; i<side; i+=stride) {
                table.insert(i,table.key(p,plan.terms[i],sample_keys ? audit+i : nullptr));
            }
        } else {
#ifdef FOUR_WAVE_SERIAL
            for (U owner=0; owner<Threads; ++owner) {
#else
            const U owner = lane;
            {
#endif
                U held = end, saved = 0;
                // One final iteration drains all active lanes together.
                for (U base=0; base<side+Threads; base+=Threads) {
                    U j = held, r = saved;
                    if (base<side) {
                        j = base+owner;
                        if (j>=side) continue;
                        const U rank = side+j;
                        r = 0u-table.key(p,plan.terms[rank],sample_keys ? audit+rank : nullptr);
                        const U required = (r&4095u)<12u ? 0u : signature(r);
                        if ((table.bitmap[r>>22]&required)!=required) continue;
                        if (held==end && (r&0x3fffffu)>=12u) {
                            held = j;
                            saved = r;
                            continue;
                        }
                    } else if (held==end) {
                        continue;
                    }
                    table.probe(p,plan,scale,j,r,out,hits,capacity);
                }
            }
        }""")


def main():
    if not __debug__:
        raise RuntimeError("Enable archive and coverage checks")
    controls()
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, x, y = wave.graph.build(folder)
        sources = wave.headers(data, fast=True)
        first = model.capture(folder, sources, plan)
        assert sha256(first.tobytes()).hexdigest() == inline.ARCHIVE
        last = inline.holdout(folder, plan, first.dtype)
        assert sha256(last.tobytes()).hexdigest() == LAST
        gates = evaluate(first, True), evaluate(last, False)
        print("Read and bank gates", *gates)
        if not all(gates):
            raise RuntimeError("Insufficient savings in an archived half panel")
        original = sources[wave.HEADER_WAVE.name]
        sources[wave.HEADER_WAVE.name] = model.filtered(original)
        for name, body in sources.items():
            (folder/name).write_text(body)
        code = wave.gate.DEVICE + '#include "gfn_family_four_wave.cuh"\nnamespace four_wave {\n'
        code += 'template __global__ void screen<320>(const W*,const Plan*,U,Output*,Hit*,U,W,Digits*);\n}\n'
        (folder/"control.cu").write_text(code)
        control = wave.audit(folder, "control.cu")
        baseline, = [record for kernel, record in control.items() if "four_wave" in kernel]
        assert baseline["max_threads"] == 320 and baseline["min_blocks"] == 2
        assert baseline["shared"] == 32388 and baseline["barriers"] == 10 and not baseline["local"]
        sources[wave.HEADER_WAVE.name] = deferred(original)
        binary = wave.prepare(folder, sources)
        wave.replay(binary, plan, x, y)


if __name__ == "__main__":
    main()
