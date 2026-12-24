"""Compare the shared-multiplier graph before and after trimming its axes."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from hashlib import sha256
from itertools import chain
from pathlib import Path
import re
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

import gfn_family_four_mark_host as benchmark
from gfn_family_four_even_order import load
from gfn_family_four_prune import choose
from gfn_five_sources import _replace
from structure import progression_primes


host = benchmark.host
REFERENCE = benchmark.REFERENCE
FULL, TRIMMED = 2, 3
ARMS = (FULL, TRIMMED)
PANELS = range(24, 28)
SEEDS, INVERSES, FIRST = 82, 77, 160


def trimmed_graph(original, axes, chosen):
    """Keep terms in order, deleting exactly the products no retained term needs."""
    words = np.frombuffer(original, dtype="<u4")
    side = len(axes[0])
    assert side == len(axes[1]) == 2675
    assert len(chosen[0]) == len(chosen[1]) < side
    seeds = words[:SEEDS].tolist()
    assert seeds[:2] == [2, 5]
    first_op = SEEDS+2*side
    first_term = first_op+2*1672
    assert words[SEEDS:first_op].tolist() == axes[0]+axes[1]
    operations = words[first_op:first_term].reshape(-1, 2)
    terms = words[first_term:first_term+4*side].reshape(-1, 2)
    transforms = words[first_term+4*side:]
    assert len(transforms) == 699

    maps = []
    retained = []
    for offset, (values, keep) in enumerate(zip(axes, chosen, strict=True)):
        mapping = np.full(side, -1, dtype=np.int32)
        indices = np.searchsorted(values, keep)
        assert np.array_equal(np.array(values)[indices], keep)
        assert np.all(indices[1:] > indices[:-1])
        mapping[indices] = np.arange(len(keep))
        maps.append(mapping)
        retained.extend(terms[offset*side+indices])

    used = sorted({int(i) for i, _ in retained})
    needed = {int(j) for _, j in retained}
    needed.update(int(transforms[i]) for i in used)
    for index in reversed(range(len(operations))):
        if FIRST+index in needed:
            needed.update(map(int, operations[index]))
    remap = {i: i for i in range(FIRST)}
    products = []
    # Each triple denotes (numerator/denominator)^(4N) times the scale^mark.
    labels = [(p, 1, 0) for p in seeds] + [(1, p, 0) for p in seeds[:INVERSES]]
    labels.append((1, 1, 1))
    assert len(labels) == FIRST

    def multiply(i, j):
        a, b, c = labels[i]
        d, e, f = labels[j]
        return a*d, b*e, c+f

    for index, (a, b) in enumerate(operations, FIRST):
        if index in needed:
            pair = remap[a], remap[b]
            remap[index] = len(labels)
            products.append(pair)
            labels.append(multiply(*pair))
    transform_map = {i: j for j, i in enumerate(used)}
    converted = [remap[transforms[i]] for i in used]
    outputs = [(transform_map[i], remap[j]) for i, j in retained]
    x, y = chosen
    expected = [(1, v, 0) for v in x] + [(v, 1, 1) for v in y]
    assert [multiply(converted[i], j) for i, j in outputs] == expected
    packed = array("I", chain(seeds, x, y, *products, *outputs, converted)).tobytes()
    print("Reduced side, products, transforms, bytes, SHA-256", len(x), len(products),
          len(converted), len(packed), sha256(packed).hexdigest())
    return packed, (len(products), len(x), len(converted)), maps


def specialize(folder, shape):
    """Give the two instances of the archived arm their own compile-time sizes."""
    path = folder/"benchmark.cpp"
    source = path.read_text()
    layout = source[source.index("template<U Products, U Extra>"):source.index("using Graph =")]
    resized = _replace(layout, "template<U Products, U Extra>",
                       "template<U Products, U Extra, U Side=count, U Slots=transforms>")
    body = resized.index("struct Plan {")
    resized = resized[:body]+resized[body:].replace("count", "Side").replace("transforms", "Slots")
    source = _replace(source, layout, resized)
    source = _replace(source, "void run() {\n    load_plans();", """void run() {
    const auto setup_begin = Clock::now();
    const auto setup_cpu = std::clock();
    load_plans();""")
    source = _replace(source, "    W start;\n    U arm;", """    if constexpr (!Audit) {
        const double cpu = double(std::clock()-setup_cpu)/CLOCKS_PER_SEC;
        const double wall = std::chrono::duration<double>(Clock::now()-setup_begin).count();
        std::fprintf(stderr,"Plan loads and masks, CPU / elapsed seconds %.9f %.9f\\n",cpu,wall);
    }
    W start;
    U arm;""")
    path.write_text(source)

    path = folder/"variants.hpp"
    variants = path.read_text()
    products, size, slots = shape
    plan = f"Plan<{products},1,{size},{slots}> trimmed;\n"
    join = variants[variants.index("template<bool Audit, U Scale, bool Marked"):
                    variants.index("template<bool Audit, U Scale>\nvoid run_arm")]
    sized = _replace(join, "U Products, U Extra>", "U Products, U Extra, U Side, U Slots>")
    sized = _replace(sized, "Plan<Products,Extra>", "Plan<Products,Extra,Side,Slots>")
    sized = re.sub(r"\bcount\b", "Side", sized)
    sized = re.sub(r"\btransforms\b", "Slots", sized)
    variants = _replace(variants, join, plan+sized)
    variants = _replace(variants, "shared_scale::graph,Wide{p,W(inv)},inv", "trimmed,Canonical{p},inv")
    variants = _replace(variants, "    shared_scale::graph.read();", """    shared_scale::graph.read();
    trimmed.read();
    require(std::equal(graph.prime,graph.prime+seeds,trimmed.prime),"trimmed seeds");""")
    path.write_text(variants)


def read_hits(binary, payload, arm, primes):
    result = run([binary, "--census", str(arm)], input=payload, stdout=PIPE,
                 cwd=binary.parent, timeout=50, check=True)
    records = np.frombuffer(result.stdout, dtype="<u4").reshape(-1, 3)
    rows = []
    cursor = probes = 0
    for q in primes:
        t, checks, count = map(int, records[cursor])
        assert q == 1+(t << 24) and count <= checks <= 2675**2
        rows.append(records[cursor+1:cursor+1+count])
        cursor += 1+count
        probes += checks
    assert cursor == len(records)
    hits = np.concatenate(rows)
    print("Census arm, true hits, false probes", arm, len(hits), probes-len(hits))
    return hits


def filtered(hits, maps):
    t, i, j = hits.T
    row, col = maps[0][i], maps[1][j]
    keep = (row >= 0) & (col >= 0)
    return np.column_stack((t[keep], row[keep], col[keep])).astype("<u4")


def census(binary, graph, maps):
    primes = [q for q in progression_primes(1 << 24, (1 << 40)-1) if q > 1 << 32]
    assert len(primes) == 4858
    payload = graph+"".join(f"{q >> 24}\n" for q in primes).encode()
    original = read_hits(binary, payload, FULL, primes)
    reduced = read_hits(binary, payload, TRIMMED, primes)
    assert np.array_equal(filtered(original, maps), reduced)
    for bits in (36, 40):
        previous = [q for q in primes if q < 1 << bits]
        prime_digest = sha256(np.asarray(previous, dtype="<u8")).hexdigest()
        count = original[:, 0].searchsorted(1 << (bits-24))
        assert (prime_digest, sha256(original[:count]).hexdigest()) == REFERENCE[bits][:2]
        retained = reduced[:, 0].searchsorted(1 << (bits-24))
        print("Census bits, primes, original, retained, digest",
              bits, len(previous), count, retained, sha256(reduced[:retained]).hexdigest())


def verify(binary, graph, axes, chosen, maps, panels, shape):
    shallow = np.array(host.shallow(*axes), dtype="<u8")
    assert len(shallow) == 461
    expected = {FULL: shallow, TRIMMED: filtered(shallow, maps)}
    order = [(host.SHALLOW, arm) for arm in ARMS]
    order.extend((t, arm) for _, t, _ in panels for arm in ARMS)
    reference = {}
    for (t, arm), summary, sample, hits, _ in host.invoke(binary, graph, order, True):
        position = host.passing(t, 24)[1][0]
        q = 1+(position << 24)
        values = host.direct(*(axes if arm == FULL else chosen), position)
        assert sample == host.key_hash(host.RADIX*v % q for v in chain(*values))
        if t == host.SHALLOW:
            assert np.array_equal(expected[arm], hits)
            print("Synthetic shallow arm, passes, probes, hits, digest", arm, *summary)
            if arm == TRIMMED:
                correct = sample
        else:
            assert not hits
            reference[t, arm] = summary
    for arm in ARMS:
        print("Synthetic high arm, passes, probes", arm,
              *(sum(reference[t, arm][i] for _, t, _ in panels) for i in (0, 1)))

    # Change a raw input of the first right terminal to the unscaled seed 2.
    _, side, slots = shape
    damaged = array("I")
    damaged.frombytes(graph)
    raw = len(damaged)-slots-2*side+1
    assert damaged[raw] != 0
    damaged[raw] = 0
    for _, _, sample, _, _ in host.invoke(binary, damaged.tobytes(), [(host.SHALLOW, TRIMMED)], True):
        assert sample != correct
    print("Detected the altered right terminal")
    return reference


def timing(binary, graph, panels, reference):
    order = [(host.WARM, arm) for arm in ARMS]
    for index, (_, start, first) in enumerate(panels):
        row = ARMS[::-1] if bool(first) ^ (index >= 32) else ARMS
        order.extend((start, arm) for arm in row+row[::-1])
    visits = Counter()
    clock = Counter()
    for (t, arm), summary, _, _, elapsed in host.invoke(binary, graph, order, False):
        if t == host.WARM:
            continue
        assert summary == reference[t, arm]
        visits[t, arm] += 1
        for j, seconds in enumerate(elapsed):
            clock[t, arm, j] += round(seconds*1e9)
    assert visits.keys() == reference.keys() and set(visits.values()) == {2}

    def totals(group, j):
        return [sum(clock[t, arm, j] for _, t, _ in group) for arm in ARMS]

    def ratio(row):
        return row[1]/row[0]

    for j, label in enumerate(("CPU", "wall")):
        groups = [totals(panels[i:i+16], j) for i in range(0, 64, 16)]
        widths = {b+2: totals([p for p in panels if p[0] == b], j) for b in range(71, 84)}
        halves = [ratio(totals(panels[i:i+32], j)) for i in (0, 32)]
        pooled = totals(panels, j)
        print(label, "panel ns", groups)
        print(label, "width ns", widths)
        print(label, "pooled ns", pooled)
        print(label, "first, repeat, pooled, worst panel and worst width ratios",
              *halves, ratio(pooled), max(map(ratio, groups)), max(map(ratio, widths.values())))


def main(folder, path):
    cpu, wall = process_time(), perf_counter()
    x, y, keep = choose(load(path, "<u8", REFERENCE[40][2]))
    chosen = list(x), list(y)
    assert sha256(np.array(chosen, dtype="<u8")).hexdigest() == (
        "3e29285b0624659c3a23e9a6191df4e533f3bd9e79e3be15039fba329f0e2bf7")
    print("Selected population, setup CPU and elapsed", keep.sum(), process_time()-cpu,
          perf_counter()-wall)
    old, marked, left, right = benchmark.prepare(folder)
    axes = left, right
    cpu, wall = process_time(), perf_counter()
    trimmed, shape, maps = trimmed_graph(marked, axes, chosen)
    print("Trim CPU and elapsed", process_time()-cpu, perf_counter()-wall)
    graph = old+marked+trimmed
    specialize(folder, shape)

    panels = [window for panel in PANELS for window in host.windows(panel)]
    starts = sorted(t for panel in range(PANELS.stop) for _, t, _ in host.windows(panel))
    assert len(panels) == 64 and host.WARM not in starts and starts[-1]+host.WIDTH <= 1 << 61
    assert all(b-a >= host.WIDTH for a, b in zip(starts, starts[1:]))
    audit = benchmark.compile_host(folder, True)
    census(audit, graph, maps)
    reference = verify(audit, graph, axes, chosen, maps, panels, shape)
    timer = benchmark.compile_host(folder, False)
    timing(timer, graph, panels, reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Sorted original 40-bit census")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        main(Path(tmp), args.live.resolve())
