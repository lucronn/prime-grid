"""Pack, verify and replay the forward-first fourth-power screen."""

from array import array
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, chain
from math import ceil, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_four_roots as roots
from gfn_family_four_overlap_check import check
from gfn_five_sources import _replace
from gfn_fourth_codegen import assembly

wave = roots.wave
HEADER = Path(__file__).with_suffix(".cuh")
SIDE = wave.graph.SIDE
SLOTS = wave.graph.SLOTS
LEVELS = (246, 672, 124, 576, 223, 31)
MARK = 159


def unpack(op):
    return op & 1023, (op >> 10) & 1023, op >> 20


def pack_op(row, level):
    a, b, dest = row
    offset = 160 if level%3 < 2 else 0
    assert 0 <= dest-offset < 1024 and 0 <= min(a, b) <= max(a, b) < 2048
    return a | b << 11 | (dest-offset) << 22


def move_leaves(levels, index, count, converted):
    """Delay terminal-only products that do not interact with the conversions."""
    used = {x for phase in levels[index+1:] for a, b, _ in phase for x in (a, b)}
    moved = []
    kept = []
    for op in levels[index]:
        if len(moved) < count and op[2] not in used and converted.isdisjoint(op):
            moved.append(op)
        else:
            kept.append(op)
    assert len(moved) == count
    levels[index] = kept
    levels[-1].extend(moved)


def conversions(levels, codes, terms, right):
    """Assign new products and their immediate conversions to identical lane numbers."""
    targets = {op & 1023: op >> 10 for op in codes}
    assert len(targets) == len(codes)
    move_leaves(levels, 1 if right else 0, 15 if right else 16, targets.keys())
    last = levels[-1]
    last.sort(key=lambda op: op[2] not in targets)
    early = [out for _, _, out in last if out in targets]
    operands = {x for a, b, _ in last for x in (a, b)}
    conflict = operands.intersection(targets.values())
    assert (len(early), len(conflict)) == ((9, 28) if right else (10, 14))
    # An in-place transform cannot replace an input another lane is still reading.
    reserved = set(range(82, 159)) if right else set()
    reserved.update(i & 1023 for i in terms)
    reserved.update(targets)
    reserved.update(targets.values())
    reserved.update(chain.from_iterable(last))
    free = iter(sorted(set(range(SLOTS))-reserved))
    sources = early+[src for src in targets if src not in early]
    for src in sources:
        if targets[src] in conflict:
            targets[src] = next(free)
    rank = {src: i for i, src in enumerate(sources)}
    operations = [src | targets[src] << 10 for src in sources]
    new_terms = []
    for word in terms:
        raw, _, old = unpack(word)
        src = codes[old] & 1023
        new_terms.append(raw | targets[src] << 10 | rank[src] << 20)
    return operations, new_terms


def compile_plan(base, grouped):
    words = array("I", base)
    levels = []
    start = 88
    for stop in words[82:88]:
        levels.append([unpack(op) for op in words[start:88+stop]])
        start = 88+stop
    left, right = levels[:3], levels[3:]
    left_ops, left_keys = conversions(left, words[1760:2118], words[2459:2459+SIDE], False)

    # Relocate the two recovery scratch layers to the unused link area.
    def slot(i):
        return SLOTS+i-160 if i >= 160 else i

    trailer = grouped[len(base):]
    offset = 78*16+13*20
    moves = array("I", trailer[offset:offset+800])
    assert moves.tolist() == roots.moves()
    for level, (start, stop) in enumerate(((0, 50), (50, 124), (124, 200))):
        right[level].extend(tuple(map(slot, unpack(op))) for op in moves[start:stop])
    # The last four recovery products still read the original seeds 73 through 76.
    right_ops, right_keys = conversions(right, words[2118:2459], words[2459+SIDE:7809], True)
    phases = right+left
    assert tuple(map(len, phases)) == LEVELS
    steps = [pack_op(op, i) for i, layer in enumerate(phases) for op in layer]
    body = array("I", chain(words[:82], accumulate(LEVELS), steps, left_ops, right_ops,
                            left_keys, right_keys, words[7809:])).tobytes()
    result = body+trailer[:offset]+trailer[offset+800:]
    assert len(result) == len(grouped) == 82708
    assert sha256(result).hexdigest() == "f1dd52c388cec99cf0f79bc04231aaaf0f1a722e288ecb5b83e436bd2f3d6c67"
    original = (50, 74, 76, 592, 223, 15, 196, 613, 33)
    rounds = [sum(ceil(k/32) for k in sizes) for sizes in (original, LEVELS)]
    assert rounds == [64, ceil(len(steps)/32)] == [64, 59]
    print("Packed bytes, SHA256, product rounds", len(result), sha256(result).hexdigest(), rounds)
    return result


def verify(plan, x, y):
    """Replay the packed concurrent events using exact rational monomials and mark counts."""
    data = array("I", plan)
    seeds = data[:82]
    assert data[82:88].tolist() == list(accumulate(LEVELS))
    assert data[8009:8009+2*SIDE].tolist() == x+y
    cache = {i: (Fraction(p), 0) for i, p in enumerate(seeds)}
    cache[82] = Fraction(1, 2), 0
    for i, group in enumerate(roots.groups(), 83):
        cache[i] = Fraction(1, prod(seeds[k] for k in group)), 0
    cache[MARK] = Fraction(1), 1
    begin = 0
    for layer, stop in enumerate(data[82:88]):
        right = layer < 3
        final = layer%3 == 2
        limit = SLOTS+124 if right else SLOTS
        written = {}
        reads = set()
        for lane, word in enumerate(data[88+begin:88+stop]):
            a, b = word & 2047, (word >> 11) & 2047
            dest = (word >> 22)+(0 if final else 160)
            assert dest < limit and dest not in written and a in cache and b in cache
            reads.update((a, b))
            v, r = cache[a]
            w, s = cache[b]
            written[dest] = (lane, (v*w, r+s))
        assert reads.isdisjoint(written)
        cache.update((i, value) for i, (_, value) in written.items())
        begin = stop
        if not final:
            continue
        ops = data[2318:2659] if right else data[1960:2318]
        sources = [op & 1023 for op in ops]
        dests = [op >> 10 for op in ops]
        assert len(set(sources)) == len(set(dests)) == len(ops)
        packed = {}
        for lane, (src, dest) in enumerate(zip(sources, dests, strict=True)):
            assert src in cache and dest < SLOTS and dest not in reads
            assert dest == src or dest not in sources
            for i in (src, dest):
                if i in written:
                    assert written[i][0] == lane
            packed[dest] = (lane, cache[src])
        for dest in packed:
            cache.pop(dest, None)
        start = 2659+SIDE*right
        for word, number in zip(data[start:start+SIDE], y if right else x, strict=True):
            raw, slot, rank = unpack(word)
            assert raw in cache and raw < SLOTS and slot in packed
            v, r = cache[raw]
            index, (w, s) = packed[slot]
            assert rank == index and r+s == int(right)
            assert v*w == (number if right else Fraction(1, number))
        if right:
            assert all(cache[82+i] == (Fraction(1, p), 0) for i, p in enumerate(seeds[:77]))
            cache = {i: cache[i] for i in range(82, 159)}


def damage_checks(plan, x, y):
    for first, second in ((88, 89), (1960, 1961), (2318, 2319), (2659, 2660)):
        bad = array("I", plan)
        if first == 88:
            bad[second] = bad[first]
        else:
            bad[first], bad[second] = bad[second], bad[first]
        try:
            verify(bad, x, y)
        except AssertionError:
            continue
        raise AssertionError("Damaged schedule accepted")
    print("Damaged schedule checks", 4)


def header(original):
    # Keep the original group starts and ladder conversions. Recovery moves
    # have been relocated to the main product stream, leaving the plan size fixed.
    prefix = original[:original.index("struct Table {")]
    prefix = _replace(prefix, 'steps[1672]', 'steps[1872]')
    group = roots.SOURCE.read_text().split("    __device__ __forceinline__ void recover(")[0]
    group = _replace(group, "    U moves[200];", "")+"};\n"
    prefix = _replace(prefix, '#include "'+roots.SOURCE.name+'"', group)
    start = original.index("    for (U i=lane; i<96;")
    ladder = original[start:original.index("    __syncthreads();", start)]
    ladder = _replace(ladder, "table.cache[i] = canonical(p,z);", "table.cache.put(i,canonical(p,z));")
    return prefix+_replace(HEADER.read_text(), "    // SEED_LADDERS\n", ladder)


def device(folder):
    code = wave.gate.DEVICE+'#include "gfn_family_four_wave.cuh"\nnamespace four_wave {\n'
    for n in wave.THREADS:
        code += (f"template __global__ void screen<{n}>(const W*,const Plan*,U,"
                 "Output*,Hit*,U,W,Digits*);\n")
    (folder/"overlap.cu").write_text(code+"}\n")
    compiled = wave.audit(folder, "overlap.cu")
    threads = []
    for name, item in compiled.items():
        if "four_wave" in name:
            assert item["shared"] == 32724 and item["barriers"] == 8
            assert item["min_blocks"] == 2 and item["local"] == 0
            assert not any("local." in op for op in item["ops"])
            threads.append(item["max_threads"])
    assert sorted(threads) == list(wave.THREADS)
    ptx = assembly(folder, "overlap.cu")
    entries = [entry for entry in ptx.split(".visible .entry ")[1:] if "four_wave" in entry.split("(")[0]]
    assert len(entries) == len(threads)
    for entry in entries:
        assert entry.count("vote.sync.ballot.b32") == 1 and "eq, 0xffffffff;" in entry
        assert entry.count("bar.warp.sync 3;") == 1
    print("PTX ballot and two-lane sync checked at", sorted(threads))


def controls():
    body = wave.HOST.read_text()
    body = body.replace("table.link[1]", "table.cache.link(1)")
    body = _replace(body, "r-(v&~3u)<=12", "v-(r&~3u)<=12")
    # Test individual last bits and first bits around flag word boundaries.
    extra = r"""
    for (U col : {0u,31u,32u,63u,64u,2655u,2656u,2674u}) {
        for (U edge : {0u,0x20000u,0x3e0000u,0x400000u}) {
            for (U offset=0; offset<16; ++offset) {
                const U left = edge-12+offset;
                for (U d=0; d<=24; ++d) {
                    const U right = (left&~3u)-4+d;
                    std::fill_n(table.head,buckets,end);
                    std::fill_n(table.bitmap,buckets,0u);
                    std::fill_n(table.aligned,(side+31)/32,0u);
                    table.insert(col,right);
                    Output checked{};
                    table.probe(p,plan,4,0,left,&checked,records,capacity);
                    require(!checked.errors && checked.checks==U(d>=4 && d<=16));
                }
            }
        }
    }
"""
    return _replace(body, "    const U values[]", extra+"    const U values[]")


def main():
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        base, x, y = wave.graph.build(folder)
        grouped, _, _ = roots.build(base)
        plan = compile_plan(base, grouped)
        verify(plan, x, y)
        check(plan)
        damage_checks(plan, x, y)
        sources = wave.headers(data, fast=True)
        baseline = roots.grouped(sources[wave.HEADER_WAVE.name], len(grouped))
        sources[roots.SOURCE.name] = roots.SOURCE.read_text()
        sources[wave.HEADER_WAVE.name] = header(baseline)
        for name, body in sources.items():
            (folder/name).write_text(body)
        device(folder)
        binary = roots.compile_host(folder, "replay", controls())
        wave.replay(binary, plan, x, y)
        roots.compare(folder, baseline, grouped, plan)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and scheduling checks")
    main()
