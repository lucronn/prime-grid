"""Run checked M4 screens of synthetic 5C on matched window panels."""
from argparse import ArgumentParser
from array import array
from collections import defaultdict
from contextlib import redirect_stdout
from itertools import chain
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz
from gmpy2 import powmod

import gfn_discovery_sieve_joint as joint
from gfn_discovery_fingerprint_host import HEADER, PRIMARY, configuration, manifest, serial_source, windows
from gfn_discovery_grid_reference import RADIX, WIDTH, fold, keys
from gfn_family_four_twist import AXES, HIGH, N, SIZE, axis
from gfn_family_square_host import SOURCE, key_hash, passing


SHALLOW = 1 << 20
WARM = 3 << 57


def prepare(folder):
    data = configuration(0).payload()
    assert manifest(data) == PRIMARY
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/HEADER).write_text("#define FINGERPRINT_SERIAL\n"+data[HEADER])
    source = serial_source(folder, data)
    # Reuse the exact archived host table, cyclic boundary tests and word digest.
    shared = SOURCE.read_text()
    table = shared[shared.index("struct Table {"):shared.index("// The physical t index")]
    digest = shared[shared.index("W digest("):shared.index("void plant(")]
    header = source[:source.index("struct Screen {")]+"constexpr U heads=1024;\n"+table+digest+"}\n"
    (folder/"incumbent.hpp").write_text(header)


def build_graph(folder, even=False):
    start = process_time()
    if even:
        from gfn_family_four_even import axes
        x, y = axes()
    else:
        x, y = [axis(*limits) for limits in AXES]
    assert len(x) == len(y)
    assert 20*(min(x)*min(y))**4 > HIGH
    inputs = [sorted({p for row in table.values() for p in row}) for table in (x, y)]
    left, right = inputs
    seeds = left+sorted(set(right)-set(left))
    assert max(seeds)**8 < RADIX
    operations, terminals, transforms = [], [], []
    for reverse, table, primes in zip((True, False), (x, y), inputs, strict=True):
        with redirect_stdout(None):
            choices = joint.graph((list(table), list(table.values())), primes, False)
            _, products, pairs = joint.select(choices, 1, primes)
        offset = len(seeds) if reverse else 0
        slots = {p: i+offset for i, p in enumerate(seeds) if p in primes}
        for a, b in products:
            slots[a*b] = len(seeds)+len(left)+len(operations)
            operations.append((slots[a], slots[b]))
        converted = sorted({a for a, b in pairs})
        index = {a: i+len(transforms) for i, a in enumerate(converted)}
        transforms.extend(slots[a] for a in converted)
        for value, (a, b) in zip(table, pairs, strict=True):
            assert a*b == value
            terminals.append((index[a], slots[b]))
        if reverse:
            left_count = len(transforms)
    shape = dict(count=len(x), seeds=len(seeds), left=len(left), steps=len(operations),
                 transforms=len(transforms), left_transforms=left_count)
    assert len(terminals) == 2*len(x)
    if not even:
        assert tuple(shape.values()) == (SIZE, 214, 195, 1209, 474, 241)
    print("Graph shape", shape)
    (folder/"twist_shape.hpp").write_text(
        "".join(f"constexpr U {name} = {value};\n" for name, value in shape.items()))
    body = array("I", chain(seeds, x, y, *operations, *terminals, transforms)).tobytes()
    print("Twist graph bytes, CPU seconds", len(body), process_time()-start)
    return body, list(x), list(y)


def direct(x, y, t):
    q = 1+(t << 24)
    left = [int(powmod(a, -4*N, q)) for a in x]
    right = [int(-powmod(20*b**4, N, q) % q) for b in y]
    return left, right


def shallow(x, y):
    expected = []
    for t in passing(SHALLOW, 24)[1]:
        q = 1+(t << 24)
        assert fmpz(q).is_prime()
        left, right = direct(x, y, t)
        inverted = defaultdict(list)
        for i, value in enumerate(left):
            inverted[value].append(i)
        for j, value in enumerate(right):
            for i in inverted.get(value, ()):
                assert pow(20*(x[i]*y[j])**4, N, q) == q-1
                expected.append((t, i, j))
    assert expected
    return sorted(expected)


def invoke(binary, graph, order, audit):
    data = graph+"".join(f"{t} {arm}\n" for t, arm in order).encode()
    command = [binary] if audit else [binary, "--time"]
    result = run(command, input=data, cwd=binary.parent, stdout=PIPE, check=True, timeout=55)
    lines = iter(result.stdout.splitlines())
    for t, arm in order:
        row = next(lines).split()
        assert len(row) == 11 and tuple(map(int, row[:2])) == (t, arm)
        raw, passes, digest, sample, checks, count, hit_hash = map(int, row[2:9])
        total, accepted = passing(t, 24 if arm else 22)
        assert (raw, passes, digest) == (total, len(accepted), fold(accepted))
        cpu, wall = map(float, row[9:])
        assert min(cpu, wall) > 0
        hits = []
        if audit:
            for _ in range(count):
                marker, *fields = next(lines).split()
                assert marker == b"H"
                hits.append(tuple(map(int, fields)))
            assert hit_hash == fold(chain.from_iterable(hits))
        yield (t, arm), (passes, checks, count, hit_hash), sample, hits, (cpu, wall)
    assert next(lines, None) is None


def verify(folder, graph, x, y, panels):
    order = [(SHALLOW, 1)] + [(t, arm) for _, t, _ in panels for arm in (0, 1)]
    reference = {}
    for (t, arm), summary, sample, hits, _ in invoke(folder/"audit", graph, order, True):
        s = passing(t, 24 if arm else 22)[1][0]
        if arm:
            q = 1+(s << 24)
            expected = key_hash(RADIX*v % q for v in chain(*direct(x, y, s)))
        else:
            expected = key_hash(keys(s, 5))
        assert sample == expected
        if t == SHALLOW:
            assert hits == shallow(x, y)
            print("Shallow passes, checks, hits, digest", *summary)
        else:
            assert not hits
            reference[t, arm] = summary
    assert len(reference) == 2*len(panels)
    for arm in (0, 1):
        print("High arm, passes, checks", arm,
              *(sum(reference[t, arm][i] for _, t, _ in panels) for i in (0, 1)))
    return reference


def timing(folder, graph, panels, reference):
    order = [(WARM, 0), (WARM, 1)]
    for _, t, first in panels:
        order.extend((t, arm) for arm in (first, 1-first, 1-first, first))
    clock = defaultdict(float)
    seen = set()
    for (t, arm), summary, _, _, times in invoke(folder/"timer", graph, order, False):
        if t == WARM:
            continue
        assert reference[t, arm] == summary
        for j, elapsed in enumerate(times):
            clock[t, arm, j] += elapsed
        seen.add((t, arm))
    assert seen == set(reference)

    def totals(group, j):
        a, b = [sum(clock[t, arm, j] for _, t, _ in group) for arm in (0, 1)]
        return a, b, b/a

    for j, label in enumerate(("CPU", "wall")):
        groups = [totals(panels[i:i+16], j) for i in range(0, len(panels), 16)]
        print(label, "per panel (old, twist, ratio)", *groups)
        print(label, "pooled", totals(panels, j))
        bands = [(totals([p for p in panels if p[0] == bits], j)[2], bits)
                 for bits in range(71, 84)]
        print(label, "worst panel, worst width", max(g[2] for g in groups), max(bands))
        print(label, "ratios by width", [(b, round(v, 5)) for v, b in bands])


def main(folder, even=False):
    prepare(folder)
    graph, x, y = build_graph(folder, even)
    panels = windows(0)+windows(1)
    if even:
        panels.extend(windows(2)+windows(3))
    starts = sorted(t for _, t, _ in panels)
    assert len(starts) == (64 if even else 32) and WARM not in starts and starts[-1]+WIDTH <= 1 << 61
    assert all(b-a >= WIDTH for a, b in zip(starts, starts[1:]))
    compiler = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
                "-isystem", folder, Path(__file__).with_suffix(".cpp")]
    run([*compiler, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-o", folder/"audit"],
        check=True, timeout=45)
    reference = verify(folder, graph, x, y, panels)
    run([*compiler, "-o", folder/"timer"], check=True, timeout=45)
    timing(folder, graph, panels, reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--even", action="store_true", help="Allow up to three factors of two per axis")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        main(Path(directory), args.even)
