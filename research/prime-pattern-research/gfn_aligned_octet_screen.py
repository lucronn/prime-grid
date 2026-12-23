"""Compare the five-field screen and grouped control on matched high windows."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from dataclasses import dataclass
from io import BytesIO
from math import prod
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

import gfn_anchor_screen as anchor
from gfn_aligned_octet_supply import N, SHIFT, axes, bounds, key_plan, limits
from gfn_five_sources import _replace


@dataclass
class Screen:
    payload: bytes
    xs: list
    ys: list
    xscale: int
    yscale: int
    bad: int
    canonical: list | None = None

    @property
    def multiplier(self):
        scale, remainder = divmod(self.yscale, self.xscale)
        assert remainder == 0
        return scale

    def direct(self, q):
        a = [pow(self.xscale // x, N, q) for x in self.xs]
        b = [-pow(self.yscale * y, N, q) for y in self.ys]
        return [v * anchor.grouped.RADIX % q for v in a + b]

    def inside(self, i, j):
        if self.canonical is not None:
            return (self.canonical[j] >> i) & 1
        low, high = bounds()
        return low <= self.xs[i] * self.ys[j] <= high


def schedule():
    left, right = axes()
    seeds, codes, edges, factors, starts = key_plan()
    bases = [8*p for p in seeds] + sorted(factors)
    slots = {p: i for i, p in enumerate(sorted(factors), 33)}
    graph = []

    def combine(a, b):
        graph.append(anchor.encode(a, b))
        return len(bases) + len(graph)

    layers = [list(range(1, 33))]
    while len(layers[-1]) > 1:
        previous = layers[-1]
        layers.append([combine(a, b) for a, b in zip(previous[::2], previous[1::2], strict=True)])
    outside = layers[-2][::-1]
    for layer in reversed(layers[:-2]):
        outside = [combine(outside[i // 2], layer[i ^ 1]) for i in range(len(layer))]
    complements = dict(zip(seeds, outside, strict=True))
    root = layers[-1][0]
    cube = combine(combine(root, root), root)
    scaled = {p: combine(slots[p], cube) for p in sorted(starts)}
    pairs = {(a, b): combine(complements[a], complements[b]) for a, b in sorted(edges)}
    outputs = [anchor.encode(pairs[a, b], complements[c]) for a, b, c in codes]
    outputs += [anchor.encode(scaled[a], slots[b]) for _, (a, b) in right]
    assert (len(bases), len(graph), len(outputs)) == (139, 394, 7000)
    assert 21 * len(bases) + len(graph) + len(outputs) == 10313
    xs = [x for x, _ in left]
    intervals = [limits(xs, y) for y, _ in right]
    payload = array("Q", bases).tobytes() + array("I", graph + outputs).tobytes()
    payload += b"".join(pack("<II", i, j) for i, j in intervals)
    payload += b"".join(x.to_bytes(16, "little") for x, _ in left + right)
    cube = prod(8*p for p in seeds)**3
    bad = next(p for p in seeds if (p-1) % (2*N) == 0)
    return Screen(payload, xs, [y for y, _ in right], cube // SHIFT, cube, bad)


def encode_pair(a, b):
    assert 0 < a < 2048 and 0 < b < 2048
    return a + (b << 11)


def complement_tree(xpool, slots, combine):
    """Return the common cube and each product with one field omitted."""
    subtrees = {}
    complements = {}

    def subtree(items):
        if len(items) == 1:
            return slots[items[0]]
        mid = len(items) // 2
        a, b = subtree(items[:mid]), subtree(items[mid:])
        index = combine(a, b)
        subtrees[index] = a, b
        return index

    def propagate(index, outside):
        if index not in subtrees:
            complements[index] = outside
            return
        a, b = subtrees[index]
        propagate(a, combine(outside, b))
        propagate(b, combine(outside, a))

    root = subtree(xpool)
    a, b = subtrees[root]
    propagate(a, b)
    propagate(b, a)
    cube = combine(combine(root, root), root)
    omitted = {p: complements[slots[p]] for p in xpool}
    return cube, omitted


def small_schedule():
    from gfn_aligned_octet_axes import POOL, fixed_grid, packed, power_plan

    left, right, canonical = fixed_grid()
    xpool, pool, codes, edges, starts = power_plan(left, right)
    slots = {p: i+1 for i, p in enumerate(sorted(pool))}
    bases = [POOL[p] for p in sorted(pool)] + [SHIFT]
    graph = []

    def combine(a, b):
        graph.append(encode_pair(a, b))
        return len(bases) + len(graph)

    cube, omitted = complement_tree(xpool, slots, combine)
    scale = combine(cube, len(bases))
    marked = {p: combine(slots[p], scale) for p in sorted(starts)}
    cache = {(a, b): combine(omitted[a], omitted[b]) for a, b in sorted(edges)}
    outputs = [encode_pair(cache[pair], omitted[c]) for pair, c in codes]
    outputs += [encode_pair(marked[a], slots[b]) for _, (a, b), _ in right]
    assert (len(bases), len(graph), len(outputs)) == (116, 980, 5300)
    xs = [x for x, _ in left]
    ys = [y for y, _, _ in right]
    payload = array("Q", bases).tobytes() + array("I", graph + outputs).tobytes()
    payload += packed(canonical, len(left))
    payload += b"".join(v.to_bytes(16, "little") for v in xs + ys)
    cube_value = prod(POOL[p] for p in xpool)**3
    bad = next(POOL[p] for p in xpool if (POOL[p]-1) % (2*N) == 0)
    return Screen(payload, xs, ys, cube_value, SHIFT*cube_value, bad, canonical)


def inputs(small, seed):
    return matched_inputs(small_schedule if small else schedule, seed)


def matched_inputs(make_screen, seed):
    start = perf_counter()
    with redirect_stdout(None):
        old, _, x, y = anchor.grouped.schedule()
    old += anchor.mask(24)
    split = perf_counter()
    screen = make_screen()
    trial = screen.payload + anchor.mask(22)
    print("Old/new setup seconds and bytes", split - start, perf_counter() - split, len(old), len(trial))
    params = pack("<16I", *anchor.grouped.trial.parameters())
    controls = bytearray()
    windows = []
    rng = Random(seed)
    width = anchor.WIDTH
    for bits in (73, 79, 84, 74, 80, 83):
        first = width * rng.randrange(2**(bits - 25) // width,
                                     min(2**(bits - 24), anchor.STOP) // width)
        controls += pack("<Q", first)
        print("Old bit band and start", bits, first)
        for twos in (24, 22):
            struck, passes = anchor.window(first, twos)
            keys = bytearray()
            for k in (passes[0], passes[-1]):
                values = anchor.direct(k, twos, (x, y)) if twos == 24 else screen.direct(1 + (k << 22))
                keys += anchor.packed_keys(values)
            k = passes[0]
            q = 1 + (k << twos)
            assert fmpz(q).is_prime()
            root = next(pow(t, k, q) for t in range(2, 256) if pow(t, k << (twos - 1), q) == q - 1)
            factor = 16 * y[0] if twos == 24 else screen.multiplier * screen.ys[0]
            injection = root * pow(factor, -1, q) % q
            controls += injection.to_bytes(16, "little")
            windows.append((twos, struck, passes, bytes(keys)))
    return old + trial + params + controls, windows, screen


def source():
    # Keep the original mask, gate, old grouped arm, exact join audit and timers.
    code = (anchor.ROOT / "gfn_anchor_screen.cpp").read_text()
    start = code.index("struct Anchor")
    end = code.index("struct Input", start)
    code = code[:start] + '#include "gfn_aligned_octet_screen.h"\n\n' + code[end:]
    code = _replace(code, "Anchor anchor;", "Octet anchor;")
    start = code.index("template<bool Audit>\nvoid build_keys")
    end = code.index("template<U Twos>", start)
    code = code[:start] + code[end:]
    code = _replace(code, "data.anchor.values[0][i]", "data.anchor.values[i]")
    code = _replace(code, "data.anchor.values[1][j]", "data.anchor.values[triples+j]")
    code = _replace(code, "(y << 12)", "(y << scale_bits)")
    code = _replace(code, "    Digits z;\n    if constexpr (New) {", """
    if constexpr (New && !Plant) {
        if (!data.anchor.inside(i,j)) return false;
    }
    Digits z;
    if constexpr (New) {""")
    code = code.replace("const Keys& keys", "const Records<New>& keys")
    code = _replace(code, "void emit(", "template<bool New>\nvoid emit(")
    code = _replace(code, "        Keys keys;\n        if constexpr (New)",
                    "        Records<New> keys;\n        if constexpr (New)")
    code = _replace(code, "back()) emit(keys);", "back()) emit<New>(keys);")
    code = code.replace("keys[axes+", "keys[columns<New>+").replace("keys[axes]", "keys[columns<New>]")
    code = code.replace("for (U i=0; i<axes; ++i)", "for (U i=0; i<columns<New>; ++i)")
    code = code.replace("for (U j=0; j<axes; ++j)", "for (U j=0; j<rows<New>; ++j)")
    code = _replace(code, "std::array<std::pair<Big,U>,axes> right;",
                    "std::array<std::pair<Big,U>,rows<New>> right;")
    code = _replace(code, "assert(j < axes);", "assert(j < rows<New>);")
    code = _replace(code, "std::make_pair(x,axes)", "std::make_pair(x,rows<New>)")
    code = _replace(code, "    U links[axes];", """    static_assert(rows<New> <= end);
    U links[rows<New>];
#if BITMAP
    std::array<U,2048> bitmap{};
#endif""")
    code = _replace(code, "        head = j;", """        head = j;
#if BITMAP
        bitmap[tag&2047] |= 1u << ((tag>>11)&31);
#endif""")
    code = _replace(code, "        U j = heads[tag&2047];", """#if BITMAP
        if (!(bitmap[tag&2047] & (1u << ((tag>>11)&31)))) continue;
#endif
        U j = heads[tag&2047];""")
    start = code.index("        constexpr W nonunit")
    end = code.index("        W k;", start)
    code = code[:start] + """        Records<true> keys;
#if PARITY_GRID
        // Exchange the synthetic high-window keys for the known 41-bit control.
        data.anchor.load();
#endif
        W degenerate;
        read(degenerate);
        build_keys<true>(degenerate,data.anchor,keys);
        for (auto key : keys) assert(key.value()==0);
""" + code[end:]
    code = _replace(code, "k >= (1u << 19) && k < (1u << 20)",
                    "k >= (1u << positive_band) && k < (2u << positive_band)")
    code = _replace(code, "        Results restricted, full;", """#if PARITY_GRID
        emit<true>(keys);
#endif
        Results restricted, full;""")
    # The full-key audit also sees products outside the allowed interval.
    code = _replace(code, "full.count && exact_matches<true>(k,data,keys,full,0) == full.count",
                    "full.count && exact_matches<true>(k,data,keys,full,0) > full.count")
    # Excluded endpoint control on a genuine positive, with the same full key.
    code = _replace(code, "        assert(std::fwrite(&full.count", """        const auto [position0,i0,j0] = full.hits.front();
        assert(position0 == k);
        data.anchor.exclude(i0,j0);
        Results clipped;
        assert(join<true>(k,data,keys,clipped));
        assert(clipped.count < full.count);
        assert(std::fwrite(&full.count""")
    return code


def audit(program, payload, windows, screen, *, known=None):
    band = 19
    if known is not None:
        screen = known
        payload += known.payload
        band = 18
    bad = screen.bad
    k = next(i for i in range(1 << band, 2 << band) if fmpz(1 + (i << 22)).is_prime())
    extra = pack("<QQ", (bad**2 - 1) // (2*N), k)
    result = run([program], input=payload + extra, stdout=PIPE, check=True, timeout=30)
    output = BytesIO(result.stdout)
    totals = {24: [0, 0, 0], 22: [0, 0, 0]}
    for twos, struck, passes, keys in windows:
        raw = array("Q", passes).tobytes()
        assert output.read(len(struck)) == struck and output.read(len(raw)) == raw
        assert output.read(len(keys)) == keys
        walked, checks, hits = array("Q", output.read(24))
        assert hits == 0
        for i, count in enumerate((len(passes), walked, checks)):
            totals[twos][i] += count
    print("Passes, links, confirms", totals)
    q = 1 + (k << 22)
    if known is not None:
        keys = anchor.packed_keys(known.direct(q))
        assert q.bit_length() == 41 and output.read(len(keys)) == keys
    lookup = {}
    for j, y in enumerate(screen.ys):
        lookup.setdefault(-pow(screen.multiplier*y, -N, q) % q, []).append(j)
    real = [(i, j) for i, x in enumerate(screen.xs)
            for j in reversed(lookup.get(pow(x, N, q), ())) if screen.inside(i, j)]
    print("True low prime, emitted", q, real)
    assert real and output.read(8) == pack("<Q", len(real))
    for i, j in real:
        assert output.read(8) == pack("<II", i, j)
        assert pow(screen.multiplier * screen.xs[i] * screen.ys[j], N, q) == q - 1
    assert output.read() == b""


def timing(program, payload, windows, gates):
    result = run([program, "--time"], input=payload, stdout=PIPE, check=True, timeout=30)
    panel_results = []
    for start in (0, 3):
        seconds = [[[] for _ in range(3)] for _ in range(2)]
        for line in result.stdout.decode().splitlines():
            i, arm, elapsed = line.split()
            if start <= int(i) < start + 3:
                seconds[int(arm)][int(i) - start].append(float(elapsed))
        assert all(len(times) == 4 for arm in seconds for times in arm)
        times = [[sum(group) for group in arm] for arm in seconds]
        totals = list(map(sum, times))
        panel_results.append(totals)
        passes = [sum(len(windows[2*i+a][2]) for i in range(start, start+3)) for a in range(2)]
        per_pass = [t*1e6/(4*p) for t, p in zip(totals, passes, strict=True)]
        ratio = totals[1] / totals[0]
        print("Panel, elapsed, passes, us/pass", start // 3 + 1, totals, passes, per_pass)
        print("Ratios by window, pooled, gates", [b/a for a, b in zip(*times, strict=True)],
              ratio, [ratio < limit for limit in gates])
    return panel_results


def study(folder, small):
    command = anchor.build(folder)[:-1]
    path = folder / "screen.cpp"
    path.write_text(source())
    program = folder / "screen"
    results = []
    gates = (.75, .68, .53) if small else (.680, .485, 1.)
    payload, windows, screen = inputs(small, 20261221995 if small else 20261221994)
    for bitmap in ((1,) if small else (0, 1)):
        print("Bitmap", bitmap)
        flags = [*command, "-I", anchor.ROOT, f"-DBITMAP={bitmap}", f"-DSMALL_GRID={int(small)}",
                 path, "-o", program]
        run([*flags, "-fsanitize=undefined", "-fno-sanitize-recover=all"], check=True, timeout=30)
        audit(program, payload, windows, screen)
        run(flags, check=True, timeout=30)
        results.append(timing(program, payload, windows, gates))
    if small:
        if all(trial < .75*old for old, trial in results[0]):
            print("Second independent panel pair")
            payload, windows, screen = inputs(True, 20261221996)
            audit(program, payload, windows, screen)
            timing(program, payload, windows, gates)
        return
    for old, trial in zip(*results, strict=True):
        print("New bitmap vs original old, bitmap vs plain new", trial[1]/old[0], trial[1]/old[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the exact join and mask checks")
    parser = ArgumentParser()
    parser.add_argument("--small", action="store_true", help="use the fixed 5,300-key slice")
    with TemporaryDirectory() as directory:
        study(Path(directory), parser.parse_args().small)
