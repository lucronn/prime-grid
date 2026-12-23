"""Replay full and partial fourth-power joins on authenticated public windows."""
from array import array
from contextlib import redirect_stdout
from hashlib import sha256
from io import BytesIO
from itertools import batched, permutations
from pathlib import Path
from random import Random
from struct import pack, unpack
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

import gfn_complete_screen as complete
import gfn_discovery_sieve_joint as joint
from gfn_balanced_groups import prepare
from gfn_group_seeds import POWER, RADIX

ROOT = Path(__file__).resolve().parent
WIDTHS = (73, 79, 84, 74, 80, 83)


def compile_graph(left, right):
    """Number each computed value once, in evaluation order on the host."""
    with redirect_stdout(None):
        axes, graphs = joint.search()
        front, back, _ = joint.staged(graphs)
    assert list(axes[0][0]) == list(left) and list(axes[1][0]) == list(right)
    forward, inverse = (model[0] for model in graphs)
    assert forward == complete.trial.compile_axis(axes[0], False)[2][1:256]
    groups = list(batched(forward[1:], 32))
    private = sorted({abs(p) for p in inverse}-set(forward))
    assert len(private) == 50
    table, factors = array("H"), array("I")
    operations = []

    def add(a, b):
        index = 315+len(operations)
        assert 0 <= a < index and 0 <= b < index
        operations.append((a, b))
        return index

    def entries(p, multiplier):
        offset = len(table)
        for i in range(p):
            v = (((i << 24)+1)*multiplier) % p
            table.append(pow(v, -1, p) if v else 0)
        return offset

    # Initial slots 0..254 are the forward powers, 255..262 the group
    # roots, 263..312 the private inverse powers, 313 the inverse power
    # of two, and 314 its fourth power.
    lhs = {p: i for i, p in enumerate(forward)}
    rhs = {2: 313}
    for g, primes in enumerate(groups):
        marked = primes[0] > 478
        modulus, columns, offsets, _ = prepare(primes, marked)
        factors.extend(offsets)
        for p, row in zip(primes, zip(*columns, strict=True), strict=True):
            factors.extend([p, entries(p, modulus//p), *row])

        # Propagate the inverse of the product down the same binary tree.
        tree = {32+i: lhs[p] for i, p in enumerate(primes)}
        for node in range(31, 1, -1):
            a = 2*node
            if a in tree:
                tree[node] = add(tree[a], tree[a+1]) if a+1 in tree else tree[a]

        def descend(node, first, span, root, scaled):
            if not scaled and primes[first] > 478:
                root = add(root, 314)
                scaled = True
            if span == 1:
                p = primes[first]
                assert scaled == (p > 478)
                rhs[-p if scaled else p] = root
                return
            a, b = 2*node, 2*node+1
            half = span//2
            if b in tree:
                descend(a, first, half, add(root, tree[b]), scaled)
                descend(b, first+half, half, add(root, tree[a]), scaled)
            else:
                descend(a, first, half, root, scaled)

        descend(1, 0, 32, 255+g, marked)
    assert len(operations) == 733
    for i, p in enumerate(private):
        # The singleton starts at (R/16 + q*t)/p, with t from this table.
        multiplier = -pow(RADIX//16, -1, p)
        factors.extend([p, entries(p, multiplier)])
        rhs[-p] = 263+i
    for label in inverse:
        if label not in rhs:
            assert -478 <= label < 0
            rhs[label] = add(rhs[-label], 314)
    assert set(rhs) == set(inverse) and len(operations) == 750
    assert len(table) == 283076 and table.count(0) == 304

    terms, convert = [], []
    for graph, stages, slots in zip(graphs, (front, back), (lhs, rhs), strict=True):
        for stage in stages:
            for a, b in stage:
                slots[a*b] = add(slots[a], slots[b])
        transformed = {}
        for a, b in graph[2]:
            if a not in transformed:
                transformed[a] = len(convert)
                convert.append(slots[a])
            terms.append((transformed[a], slots[b]))
    assert len(operations) == 1692 and len(convert) == 499 and len(terms) == 4800
    row = array("H", (v for pair in operations+terms for v in pair))
    row.extend(convert)
    return table.tobytes()+factors.tobytes()+row.tobytes()


def fixtures(right):
    windows, expected = bytearray(), []
    for second in (False, True):
        panels, controls = complete.panels(right[0], second)
        windows.extend(controls)
        expected.extend(panels)
    for bits in (45, 46):
        start = 1 << (bits-25)
        flags = complete.gate.flat(start, 1, complete.WIDTH)
        passes = [start+int(i) for i in np.flatnonzero(flags)
                  if pow(2, (start+int(i)) << 23, ((start+int(i)) << 24)+1) == 1]
        windows.extend(pack("<4Q", start, passes[0], 0, 0))
        expected.append((flags, passes, array("Q", passes).tobytes(), None))
    composite = [k for k in joint.positions() if k >= 1 << 48
                 and pow(2, k << 24, (k << 24)+1) != 1]
    assert len(composite) == 2
    boundary = (1 << 48)+104
    q = (boundary << 24)+1
    assert pow(2, boundary << 23, q) == 1
    for p in (1669, 1697):
        t = -(RADIX//16)*pow(q, -1, p) % p
        assert (RADIX//16+q*t)//p >= 2*q
    extra = [boundary, *composite]
    windows.extend(pack("<I", len(extra))+array("Q", extra).tobytes())
    return windows, expected


def audit(binary, payload, expected, left, right, *, device=False):
    stream = BytesIO(run([binary], input=payload, stdout=-1, check=True, timeout=45).stdout)
    total = 0
    for flags, passes, packed, digest in expected:
        assert stream.read(1024) == np.packbits(1-flags, bitorder="little").tobytes()
        assert unpack("<I", stream.read(4))[0] == len(passes)
        assert stream.read(len(packed)) == packed
        keys = stream.read(2*4800*12)
        if digest:
            assert sha256(keys).hexdigest() == digest
        else:
            exact = bytearray()
            for k in (passes[0], passes[-1]):
                q = (k << 24)+1
                values = [pow(x, POWER, q) for x in left]
                values.extend(-pow(16*y, -POWER, q) for y in right)
                for v in values:
                    exact += (v*RADIX % q).to_bytes(12, "little")
            assert keys == exact
        first_count, checks, hits, natural = unpack("<4Q", stream.read(32))
        assert hits <= checks and (digest or hits)
        if device:
            assert hits <= first_count
        for _ in range(hits):
            k, i, j = unpack("<QII", stream.read(16))
            q = (k << 24)+1
            assert k in passes and pow(16*left[i]*right[j], POWER, q) == q-1
        total += 4800*len(passes)
        label = "direct checks/packed checks/hits" if device else "partial walks/checks/hits"
        print(f"Bits, passes, {label}, full checks",
              ((passes[0] << 24)+1).bit_length(), len(passes), first_count, checks, hits, natural)
    assert unpack("<I", stream.read(4))[0] == 3
    print("Panel key comparisons, extra controls", total, "one prime, two composites")
    assert not stream.read()


def timing(binary, payload):
    rng = Random(20261223314)
    order = bytearray()
    for _ in WIDTHS:
        runs = list(permutations(range(3)))
        rng.shuffle(runs)
        for row in runs:
            order.extend(row)
    raw = run([binary, "--time"], input=payload+order, stdout=-1, check=True, timeout=60).stdout
    times = np.zeros((6, 6, 3, 2))
    for index, (line, expected) in enumerate(zip(raw.splitlines(), order, strict=True)):
        w, r, arm, cpu, wall = line.split()
        assert (int(w), int(r), int(arm)) == (index//18, index//3 % 6, expected)
        times[int(w), int(r), int(arm)] = float(cpu), float(wall)
    assert (times > 0).all()
    for c, kind in enumerate(("CPU", "Wall")):
        measured = times[:, :, :, c]
        totals = measured.sum(axis=(0, 1))
        windows = measured.sum(axis=1)
        groups = windows.reshape(2, 3, 3).sum(axis=1)

        def saving(data):
            return 100*(1-data[..., 2]/data[..., 0])

        print(kind, "seconds A/B/C", totals, "C/A saving, speedup", saving(totals), totals[0]/totals[2])
        print("C/B saving, B/A saving", 100*(1-totals[2]/totals[1]), 100*(1-totals[1]/totals[0]))
        print("Group savings", saving(groups), "widths", WIDTHS, "savings", saving(windows))
        print("Omit-one savings", saving(totals-windows), "wins", int((saving(measured)>0).sum()))
        if c == 0:
            passed = (min(saving(groups)) >= 30.456718 and min(saving(windows)) > 0
                      and totals[2] < totals[1])
            print("Host criterion", bool(passed))


def study(folder):
    payload, _, _, left, right, _ = complete.setup()
    start = process_time(), perf_counter()
    graph = compile_graph(left, right)
    print("Additional graph preparation CPU/wall, bytes", process_time()-start[0],
          perf_counter()-start[1], len(graph))
    windows, expected = fixtures(right)
    payload += graph+windows
    source = (ROOT/"gfn_complete_screen.cpp").read_text()
    (folder/"matched_screen.h").write_text(source[:source.index("void benchmark(")]+"}\n")
    (folder/"reference_euler.h").write_text(complete.gate.reference().replace("__clzll", "__builtin_clzll"))
    compiler = ["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
                "-isystem", folder, "-I", ROOT, ROOT/"gfn_fourth_partial.cpp"]
    checker, timer = folder/"audit", folder/"timer"
    run([*compiler, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", checker],
        check=True, timeout=30)
    audit(checker, payload, expected, left, right)
    run([*compiler, "-o", timer], check=True, timeout=30)
    timing(timer, payload)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
