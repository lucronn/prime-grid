"""Generate and check two matched progression screens for the 2,400-axis grids."""

from array import array
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from io import BytesIO
from itertools import combinations
from math import ceil, gcd, prod
from pathlib import Path
from random import Random
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz

import gfn_anchor_grid as grid
import gfn_group_seeds as grouped
from gfn_five_sources import _replace
from gfn_seed_join import frequent_pairs
from gfn_strided_mask import ALL, PRIMES, STOP, WIDTH, parts


ROOT = Path(__file__).resolve().parent
NONUNIT = 281476923122178
FIELD_PRODUCT = prod(grid.PRIMES[6:])
WINDOWS = (
    ("cfcc1b884c6db92e32757cd7edc17c601f7b115cdcf03ed03c597f57474384ae",
     "a76062b0e7a6126c4cc6797f19b8cfe27d235d772add6f315a34fc0923f6e582"),
    ("43ac26dc3f2c9a51eabf7cff54d5afde0738cae4b6fa5e2ec5f6571e8bf5750f",
     "480e3122bf03803e15d8aade3c8937f943a3188e997b6052a3c01f7521615a40"),
    ("fdd48c41b1887f04c710110f41c938258c00132a504a5758f22c83284fba112c",
     "2b39a0e558aaaf0a696143759a916b813821dec8bc1af0e09ed3d6cd540a603f"),
    ("5b86e0fd2195629ef1de61cd4f9f15c0c7fdb3bab6c7f9b2ce938d365b78e3be",
     "8bcf3777f7fa44d2d552caf849024104821aaf296ab92448af053a24ebcd4991"),
    ("c645ccc91235b4ee73e91ba27042b35cd8cf810d812023043618a592c6f52242",
     "c1cab66806cc37744d8737bc740d8aebe68503798df355c04df48cf0f9592441"),
    ("3338ae2db3eb3d88c0dd7dca5694f66bf962a3d8c43f8585f1ba740479c0f6e2",
     "b6faed6bd60d6aba81eea2b4ce2af2b44f1c3d3eb216a7cfbe0ace29a920b9cb"),
)


def encode(a, b):
    assert 0 < a < 1024 and 0 < b < 1024
    return a+(b << 10)


class Products:
    """Assign a distinct slot to each base and order products by dependency level."""

    def __init__(self, seeds):
        self.slots = seeds.copy()
        self.depth = dict.fromkeys(seeds, 0)
        self.pairs = {}

    def add(self, a, b):
        value = a*b
        if value not in self.depth:
            self.pairs[value] = (a, b)
            self.depth[value] = max(self.depth[a], self.depth[b])+1
        return value

    def compile(self, start):
        codes = []
        for value in sorted(self.pairs, key=self.depth.get):
            a, b = self.pairs[value]
            codes.append(encode(self.slots[a], self.slots[b]))
            self.slots[value] = start+len(codes)-1
        assert start+len(codes) <= 1024
        levels = Counter(self.depth[v] for v in self.pairs)
        warps = sum(ceil(size/32) for size in levels.values())
        print("Products, levels, issues, last slot", len(codes), sorted(levels.items()),
              warps, start+len(codes)-1)
        return codes, warps


def fields(start):
    bases = [p*(64 if i < 6 else 1) for i, p in enumerate(grid.PRIMES)]
    assert max(bases)**2 < grouped.RADIX
    graph = Products({p: start+i for i, p in enumerate(bases)})
    # One pair from K3 or K2 is contained in any triple of the five left fields.
    edges = [*combinations(range(6, 9), 2), (9, 10)]
    for i, j in edges:
        graph.add(bases[i], bases[j])
    for triple in combinations(range(6, 11), 3):
        i, j = next(pair for pair in edges if set(pair).issubset(triple))
        k, = set(triple)-{i, j}
        graph.add(bases[i]*bases[j], bases[k])
    p = graph.add(prod(bases[6:9]), prod(bases[9:]))
    assert p == FIELD_PRODUCT
    for a in bases[:5]:
        graph.add(p, a)
    for a, b in combinations(bases[:6], 2):
        graph.add(p*a, b)
    codes, issues = graph.compile(start+len(bases))
    assert len(codes) == 35
    return bases, graph.slots, codes, issues


def residuals(axis):
    largest = grid.largest_factors(max(v for _, _, v in axis))
    rows = []
    for value in sorted({v for _, _, v in axis}):
        factors = []
        while value > 1:
            factors.append(largest[value])
            value //= largest[value]
        rows.append(sorted(factors))
    return rows, sorted({p for row in rows for p in row})


def axis_plan(axis, rows, slots, field_slots, start, right):
    graph = Products(slots)
    frequent_pairs(rows, graph.add)
    for row in rows:
        while len(row) > 1:
            row.sort(key=lambda term: (graph.depth[term], term))
            row = row[2:]+[graph.add(row[0], row[1])]
    codes, issues = graph.compile(start)
    outputs = []
    for value, pair, v in axis:
        f = prod(grid.PRIMES[j] for j in pair)
        assert value == f*v
        field = FIELD_PRODUCT*f*4096 if right else FIELD_PRODUCT//f
        outputs.append(encode(field_slots[field], graph.slots[v]))
    return codes, issues, outputs


def schedule():
    left, right = grid.axes()
    lx, xs = residuals(left)
    ry, ys = residuals(right)
    assert (len(xs), len(ys), xs[0], ys[0]) == (28, 186, 2, 2)
    assert max(xs) == 109 and max(ys)**8 < grouped.RADIX
    bases, slots, common, warps = fields(1+len(xs)+len(ys))
    start = max(slots.values())+1
    assert start == 261
    xslots = {p: i+1 for i, p in enumerate(xs)}
    yslots = {p: i+1+len(xs) for i, p in enumerate(ys)}
    a, aw, u = axis_plan(left, lx, xslots, slots, start, False)
    b, bw, v = axis_plan(right, ry, yslots, slots, start, True)
    table = bytearray()
    inverse = []
    for p in xs[1:]:
        inverse.extend((p, len(table)))
        for k in range(p):
            q = 1+(k << 22)
            table.append(-pow(q, -1, p) % p if q % p else 0)
    seed_calls = 15+27*22+16+185*19+11*21
    # One warp of left seeds, six of right seeds, one of field seeds.
    seed_warps = 22+6*19+21
    calls = seed_calls+len(common)+len(a)+len(b)+len(u)+len(v)
    rounded = seed_warps+warps+aw+bw+2*ceil(grid.SIZE/32)
    print("Signed seeds, calls, warp issues, relative to 13246 and 419",
          len(xs)+len(ys)+len(bases), calls, rounded, calls/13246, rounded/419)
    print("Inverse table bytes, packed graphs and outputs bytes", len(table),
          4*(len(common)+len(a)+len(b)+len(u)+len(v)))
    words = [calls, len(table), len(a), len(b), *inverse, *ys[1:], *common, *a, *b, *u, *v]
    packed = array("I", words).tobytes()+array("Q", bases).tobytes()+table
    values = [x for x, _, _ in left+right]
    packed += b"".join(x.to_bytes(16, "little") for x in values)
    return packed, (left, right)


def mask(twos):
    rows = bytearray()
    for p in PRIMES:
        origin = pow(-(1 << twos), -1, p)
        for i in range(parts(p)):
            rows += pack("<4I", p, (2**32-1)//p, (origin+i*p) | (1 << 13), parts(p)*p)
    assert len(rows) == 2696*16
    return rows


def window(first, twos):
    struck = 0
    passes = []
    composite_passes = 0
    for i in range(WIDTH):
        k = first+i
        q = (k << twos)+1
        if gcd(q, ALL) > 1:
            struck |= 1 << i
            continue
        passed = pow(2, k << (twos-1), q) == 1
        prime = bool(fmpz(q).is_prime())
        assert passed or not prime
        if passed:
            passes.append(k)
            composite_passes += not prime
    print("Shift, k0, survivors, passes, composite passes",
          twos, first, WIDTH-struck.bit_count(), len(passes), composite_passes)
    return struck.to_bytes(WIDTH//8, "little"), passes


def direct(k, twos, axes):
    q = (k << twos)+1
    n = 1 << (twos-1)
    left, right = axes
    if twos == 24:
        a = [pow(x, n, q) for x in left]
        b = [-pow(16*y, -n, q) for y in right]
    else:
        a = [pow(FIELD_PRODUCT//(x//v)*pow(v, -1, q), n, q) for x, _, v in left]
        b = [-pow(4096*FIELD_PRODUCT*y, n, q) for y, _, _ in right]
    return [z*grouped.RADIX % q for z in a+b]


def packed_keys(keys):
    return b"".join(x.to_bytes(12, "little") for x in keys)


def inputs():
    start = perf_counter()
    with redirect_stdout(None):
        old, _, x, y = grouped.schedule()
    old += mask(24)
    split = perf_counter()
    anchored, axes = schedule()
    anchored += mask(22)
    params = pack("<16I", *grouped.trial.parameters())
    print("Setup seconds old, new, payload bytes", split-start, perf_counter()-split,
          len(old), len(anchored))
    rng = Random(20261221562)
    windows = []
    controls = bytearray()
    for bits, digests in zip((73, 79, 84, 74, 80, 83), WINDOWS, strict=True):
        first = WIDTH*rng.randrange(2**(bits-25)//WIDTH, min(2**(bits-24), STOP)//WIDTH)
        controls += pack("<Q", first)
        for twos, sides in ((24, (x, y)), (22, axes)):
            struck, passes = window(first, twos)
            raw = array("Q", passes).tobytes()
            keys = b"".join(packed_keys(direct(k, twos, sides)) for k in (passes[0], passes[-1]))
            if twos == 22:
                assert (sha256(raw).hexdigest(), sha256(keys).hexdigest()) == digests
            k = passes[0]
            q = (k << twos)+1
            assert fmpz(q).is_prime()
            root = next(pow(t, k, q) for t in range(2, 256) if pow(t, k << (twos-1), q) == q-1)
            factor = 16*y[0] if twos == 24 else 4096*axes[1][0][0]
            injection = root*pow(factor, -1, q) % q
            controls += injection.to_bytes(16, "little")
            windows.append((twos, struck, passes, raw, keys))
    return old+anchored+params+controls, windows, axes


def check_nonunit(stream, axes):
    q = 1+(NONUNIT << 22)
    assert gcd(ALL, q) == 1 and gcd(q, FIELD_PRODUCT) == 1107296257
    assert pow(2, NONUNIT << 21, q) != 1
    keys = direct(NONUNIT, 22, axes)
    raw = packed_keys(keys)
    assert sha256(raw).hexdigest() == "27c60130811bb5859a6a37c1c5bf5c0b6730322a806efda65cf4d62b9eb67e20"
    assert stream.read(len(raw)) == raw
    index = defaultdict(list)
    for j, key in enumerate(keys[grid.SIZE:]):
        index[key].append(j)
    matches = [(i, j) for i, key in enumerate(keys[:grid.SIZE]) for j in index[key]]
    assert matches == [(239, 61), (861, 1143), (1382, 706), (1519, 2206), (2063, 126)]
    for i, j in matches:
        assert pow(4096*axes[0][i][0]*axes[1][j][0], grid.N, q) != q-1
    print("Nonunit exact collisions rejected", matches)


def check_positive(output, axes, k):
    q = 1+(k << 22)
    columns = defaultdict(list)
    for j, (y, _, _) in enumerate(axes[1]):
        columns[-pow(grid.SHIFT*y, -grid.N, q) % q].append(j)
    hits = [(i, j) for i, (x, _, _) in enumerate(axes[0])
            for j in reversed(columns[pow(x, grid.N, q)])]
    assert hits and output.read(8) == pack("<Q", len(hits))
    for i, j in hits:
        assert output.read(8) == pack("<II", i, j)
        assert pow(grid.SHIFT*axes[0][i][0]*axes[1][j][0], grid.N, q) == q-1
    print("Direct positive q, confirmed pairs", q, hits)


def audit(program, payload, windows, axes):
    k = next(i for i in range(1 << 19, 1 << 20) if fmpz(1+(i << 22)).is_prime())
    result = run([program], input=payload+pack("<Q", k), stdout=PIPE, check=True, timeout=30)
    output = BytesIO(result.stdout)
    totals = Counter()
    for twos, struck, passes, raw, keys in windows:
        assert output.read(len(struck)) == struck and output.read(len(raw)) == raw
        assert output.read(len(keys)) == keys
        walked, checks, hits = array("Q", output.read(24))
        assert hits == 0
        totals[twos, "walked"] += walked
        totals[twos, "checks"] += checks
        totals[twos, "passes"] += len(passes)
    check_nonunit(output, axes)
    check_positive(output, axes, k)
    assert output.read() == b""
    print("Join totals", sorted(totals.items()))


def timing(program, payload, windows):
    lines = run([program, "--time"], input=payload, stdout=PIPE, check=True, timeout=30)
    results = defaultdict(list)
    for line in lines.stdout.decode().splitlines():
        window_id, arm, elapsed = line.split()
        results[int(window_id), int(arm)].append(float(elapsed))
    assert len(results) == 12 and all(len(times) == 4 for times in results.values())
    for start in (0, 3):
        indices = range(start, start+3)
        sums = [[sum(results[i, a]) for i in indices] for a in range(2)]
        totals = list(map(sum, sums))
        passes = [sum(len(windows[2*i+a][2]) for i in indices) for a in range(2)]
        ratios = [y/x for x, y in zip(*sums, strict=True)]
        ratio = totals[1]/totals[0]
        print("Panel, seconds, pass counts, microseconds/pass", start//3+1, totals, passes,
              [t*1e6/(4*p) for t, p in zip(totals, passes, strict=True)])
        print("Window ratios, pooled raw ratio, saving %, speedup", ratios, ratio,
              100*(1-ratio), 1/ratio)
        print("Clears old and revised caps", [ratio < cap for cap in (1.01147, 1.06059, 1.063632, 1.108808)])


def build(folder):
    header = (ROOT/"gfn_progression.cuh").read_text()
    header = _replace(header, "Position(W k) : q((Big(k) << 24)",
                      "Position(W k, U twos=24) : q((Big(k) << twos)")
    header = _replace(header, "double(k)*0x1p24", "double(k)*double(W(1) << twos)")
    (folder/"gfn_progression.cuh").write_text(header)
    for path in ("gfn_group_seeds.h", "gfn_inverse_gate.cuh"):
        (folder/path).write_bytes((ROOT/path).read_bytes())
    return ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3", "-I", folder,
            ROOT/"gfn_anchor_screen.cpp"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable screen checks")
    payload, windows, axes = inputs()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        command = build(folder)
        program = folder/"screen"
        run([*command, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", program],
            check=True, timeout=30)
        audit(program, payload, windows, axes)
        run([*command, "-o", program], check=True, timeout=30)
        timing(program, payload, windows)
