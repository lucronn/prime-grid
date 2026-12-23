"""Check the shared parity-grid join on synthetic high windows and known 41-bit data."""

from argparse import ArgumentParser
from array import array
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import gfn_aligned_octet_screen as host
from gfn_aligned_octet_axes import cover, packed
from gfn_discovery_parity_grid import HIGH, N, SIZE, VARIABLE, axis, select
from gfn_five_sources import _replace

SEEDS = (20261222071, 20261222072)
PAIRED_SEEDS = (20261222073, 20261222074)


def staged_slots(graph, marked, omitted, left, right, prefix, left_pairs):
    """Track logical node IDs in a proposed shared cache, with barriers between stages."""
    # Keep the 119 row operands first and the 54 column operands next.
    start = len(marked)+1
    left_start = start+prefix
    right_start = left_start+left_pairs
    stop = start+len(graph)
    middle = (right_start+stop)//2
    pinned = sorted(marked.values())+sorted(omitted.values())
    rest = sorted(set(range(1, left_start))-set(pinned))
    assert len(set(pinned)) == len(pinned) == 173
    slots = {node: i for i, node in enumerate(pinned+rest, 1)}
    peak = max(left_start, 1+len(pinned)+left_pairs, start+stop-middle)
    scratch = [None]*peak

    def inputs(code):
        a, b = code & 2047, code >> 11
        assert scratch[slots[a]] == a and scratch[slots[b]] == b
        return a, b

    for node in range(1, left_start):
        if node >= start:
            inputs(graph[node-start])
        scratch[slots[node]] = node

    def stage(first, end, live, outputs):
        for slot, node in enumerate(range(first, end), live+1):
            a, b = inputs(graph[node-start])
            assert slots[a] <= live and slots[b] <= live
            slots[node] = slot
            scratch[slot] = node
        indices = []
        for i, code in enumerate(outputs):
            if first <= (code & 2047) < end:
                _, b = inputs(code)
                assert slots[b] <= live
                indices.append(i)
        return indices

    inserted = stage(left_start, right_start, len(pinned), left)
    first = stage(right_start, middle, len(marked), right)
    second = stage(middle, stop, len(marked), right)
    assert inserted == sorted(first+second) == list(range(SIZE))
    shared = 12*peak+4*(4096+SIZE)
    assert shared <= 32768
    print("Staged slots, right probes by batch, shared bytes with bitmap",
          peak, len(first), len(second), shared)


def schedule(multiplier):
    """Scale every d by the same factor. Keep the original column and row order."""
    assert multiplier in (1, 5)
    columns = axis()
    rows = select(columns)
    ds = sorted({row.d for row in rows})
    d_index = {d: len(VARIABLE)+i for i, d in enumerate(ds)}
    right = [(multiplier*row.key, (*row.pair, d_index[row.d])) for row in rows]
    bases = [*VARIABLE, *(multiplier*d for d in ds)]
    assert all(value == prod(bases[i] for i in indices) for value, indices in columns+right)
    slots = {i: i+1 for i in range(len(bases))}
    graph = []

    def combine(a, b):
        graph.append(host.encode_pair(a, b))
        return len(bases)+len(graph)

    def outputs(items, powers):
        codes = cover(items)
        pairs = sorted({pair for pair, _ in codes})
        cache = {(a, b): combine(powers[a], powers[b]) for a, b in pairs}
        return [host.encode_pair(cache[pair], powers[c]) for pair, c in codes]

    fields = sorted({i for _, group in columns for i in group})
    cube, omitted = host.complement_tree(fields, slots, combine)
    marked = slots.copy()
    for i in d_index.values():
        marked[i] = combine(slots[i], cube)
    prefix = len(graph)
    left_keys = outputs(columns, omitted)
    left_pairs = len(graph)-prefix
    right_keys = outputs(right, marked)
    right_pairs = len(graph)-prefix-left_pairs
    assert (len(fields), prefix, left_pairs, right_pairs) == (54, 220, 223, 636)
    assert (len(bases), len(graph), len(left_keys), len(right_keys)) == (119, 1079, SIZE, SIZE)
    staged_slots(graph, marked, omitted, left_keys, right_keys, prefix, left_pairs)
    xs = [x for x, _ in columns]
    ys = [y for y, _ in right]
    if multiplier == 5:
        assert min(xs)*min(ys) > HIGH
    masks = [row.unique for row in rows]
    codes = array("I", graph+left_keys+right_keys).tobytes()
    payload = array("Q", bases).tobytes()+codes+packed(masks, SIZE)
    payload += b"".join(v.to_bytes(16, "little") for v in xs+ys)
    scale = prod(VARIABLE[i] for i in fields)**3
    bad = next(VARIABLE[i] for i in fields if (VARIABLE[i]-1) % (2*N) == 0)
    digest = sha256(codes).hexdigest()
    assert digest == "66f0e1bd34d4a83743bc26978cf8f4d1e968532c8e317d9b594e286a9f95c013"
    print("Axis scale, graph SHA-256", multiplier, digest)
    return host.Screen(payload, xs, ys, scale, scale, bad, masks)


def counts():
    calls = 119*21+1079+2*SIZE
    uncached = 119*21+220+4*SIZE
    print("Products, reduction %, passes count threshold", calls, 100*(1-calls/15364),
          100*calls <= 65*15364)
    print("Direct triples, product reduction %", uncached, 100*(1-calls/uncached))
    # All links use 12 bits for the row id. The all-ones id marks the end.
    assert SIZE < 4095
    cache = 12*(1+119+1079)
    index = 4*(2048+SIZE)
    print("Cache, index, fused bytes without and with bitmap, host keys and index with bitmap",
          cache, index, cache+index, cache+index+4*2048, 24*SIZE+index+4*2048)


def paired_source():
    """Use the direct triple arm as control inside the original host timing loop."""
    code = _replace(host.source(), "template<bool New, bool Audit=false>",
                    "template<bool New, bool Audit=false, bool Direct=false>")
    code = _replace(code, "build_keys<Audit>(k,data.anchor,keys)",
                    "build_keys<Audit,Direct>(k,data.anchor,keys)")
    code = _replace(code, "{screen<false>,screen<true>}",
                    "{screen<true,false,true>,screen<true>}")
    return _replace(code, "            ++round;", """            if (round==1)
                for (auto& row : reference) assert(row[0]==row[1]);
            ++round;""")


def panels(folder, paired):
    program = folder/"screen"
    path = folder/"screen.cpp"
    path.write_text(paired_source() if paired else host.source())
    command = [*host.anchor.build(folder)[:-1], "-I", host.anchor.ROOT, "-DBITMAP=1",
               "-DSMALL_GRID=1", "-DPARITY_GRID=1", path, "-o", program]
    start = perf_counter()
    known = schedule(1)
    print("Original setup seconds and bytes", perf_counter()-start, len(known.payload))
    run([*command, "-fsanitize=undefined", "-fno-sanitize-recover=all"], check=True, timeout=30)
    trials = []
    for seed in (PAIRED_SEEDS if paired else SEEDS):
        payload, windows, synthetic = host.matched_inputs(lambda: schedule(5), seed)
        assert synthetic.xs == known.xs and synthetic.ys == [5*y for y in known.ys]
        assert synthetic.canonical == known.canonical
        assert synthetic.payload[8*119:-16*SIZE] == known.payload[8*119:-16*SIZE]
        host.audit(program, payload, windows, synthetic, known=known)
        if paired:
            # Both arms run the shift-22 progression. Report its actual pass count twice.
            windows = [window for window in windows[1::2] for _ in range(2)]
        trials.append((payload, windows))
    run(command, check=True, timeout=30)
    limit = .90 if paired else .75
    results = []
    for payload, windows in trials:
        results.extend(host.timing(program, payload, windows, (limit,)))
    old, new = map(sum, zip(*results, strict=True))
    print("Host seconds, reduction %, speedup, passes all panels",
          old, new, 100*(1-new/old), old/new, all(b < limit*a for a, b in results))


def price_check():
    """Sensitivity using the published integration charges rounded to a microyear."""
    from gfn_discovery_height_blocks import PRIMARY_JOBS, PRIMARY_WINDOWS, WINDOWS, delivery, depth

    windows = (WINDOWS, PRIMARY_WINDOWS, (9*WINDOWS+7)//8)
    prices = (D("97663.461821"), D("97661.934990"), D("97666.565264"))
    late = [w-depth.EARLY for w in windows]
    annual = depth.YEAR
    current = D(".278581776") * D("1.25")**2 * (2*SIZE)/5300
    setup = D(".349272920")
    batches = [(n+63)//64 for n in late]
    assert abs(depth.late_bill(PRIMARY_WINDOWS)-late[1]*current/annual) < D("1e-25")
    print("Early, late, late share %", depth.GRID.EARLY*depth.SCALE*D("1.25"),
          depth.late_bill(PRIMARY_WINDOWS), 100*depth.late_bill(PRIMARY_WINDOWS)/prices[1])
    # Sensitivity only. The older 5,300-key plan already cached pairs.
    by_products = D(".278581776") * D("1.25")**2 * 8928/8716
    for label, fee, extra in (("original", current, D(0)), ("add setup", current, setup),
                              ("product scaling", by_products, D(0)),
                              ("product scaling and setup", by_products, setup),
                              ("higher fee", current*5300/4800, setup)):
        costs = [price+(n*(fee-current)+b*extra)/annual
                 for price, n, b in zip(prices, late, batches, strict=True)]
        print(label, "prices, middle savings vs W, 9W/8", *(round(c, 6) for c in costs),
              round(costs[0]-costs[1], 6), round(costs[2]-costs[1], 6))
    for i in (0, 2):
        tie = current+(prices[i]-prices[1])*annual/(late[1]-late[i])
        raw = (tie-setup*(batches[1]-batches[i])/(late[1]-late[i]))/D("1.25")**2
        print("Tie with", windows[i], "all-in and raw with both margins and setup",
              round(tie, 8), round(raw, 8))
        if i == 0:
            share = (raw*D("1.25")**2-current)/(by_products-current)
            print("Tie share for product scaling with setup", round(share, 6))

    def score(density):
        return delivery(PRIMARY_JOBS, density, PRIMARY_WINDOWS)[0]

    lo, hi = D(".99"), D(1)
    assert score(lo) < D(".5") < score(hi)
    for _ in range(34):
        mid = (lo+hi)/2
        if score(mid) < D(".5"):
            lo = mid
        else:
            hi = mid
    print("Density cut % to 50%, delivery % nominal, .99, .95", round(100*(1-hi), 8),
          *(round(100*score(d), 9) for d in (D(1), D(".99"), D(".95"))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the screen and pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--paired", action="store_true", help="time pair reuse at fixed geometry")
    args = parser.parse_args()
    counts()
    with localcontext() as decimal:
        decimal.prec = 50
        price_check()
    with TemporaryDirectory() as directory:
        panels(Path(directory), args.paired)
