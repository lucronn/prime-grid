"""Supervise a matched parity-grid screen with full-width synthetic controls."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from pathlib import Path
from random import Random
import sys

import gfn_t4

DRIVER = Path(__file__).name
CASE = "gfn_discovery_grid_case.py"
HEADER = "gfn_discovery_grid_plan.h"
UNIT = "gfn_discovery_grid.cu"
TABLE = "grid.hex"
WIDTH = 1 << 22
AXIS = 2675
SEEDS = 119
PREFIX = 220
GRAPH = 1079
MASK = (AXIS+7)//8


def windows(run):
    rng = Random(20261222510+run)
    draws = []
    for bits in (*range(71, 84), 80, 81, 82):
        first = 1 << (bits-23)
        stop = min(2*first, 5 << 58)
        start = WIDTH*rng.randrange(first//WIDTH, stop//WIDTH)
        assert first < start and start+WIDTH <= stop and start != 3 << 57
        draws.append((bits, start))
    rng.shuffle(draws)
    return [(bits, start, (i+run) % 2) for i, (bits, start) in enumerate(draws)]


def unpack(code):
    return code & 2047, code >> 11


def plan(screen):
    """Pack simultaneous levels and alias temporary slots only after their last use."""
    from gfn_progression_t4 import parameters

    bases = array("Q", screen.payload[:8*SEEDS])
    data = array("I", screen.payload[8*SEEDS:8*SEEDS+4*(GRAPH+2*AXIS)])
    graph, left, right = data[:GRAPH], data[GRAPH:GRAPH+AXIS], data[GRAPH+AXIS:]
    start = 1+SEEDS
    pairs = start+PREFIX
    first_row = pairs+223
    middle = first_row+318
    end = start+GRAPH

    def operands(lo, hi, outputs):
        nodes = {b for _, b in map(unpack, outputs)}
        for n in range(lo, hi):
            nodes.update(unpack(graph[n-start]))
        return sorted(nodes)

    columns = operands(pairs, first_row, left)
    rows = operands(first_row, end, right)
    assert len(columns) == 54 and len(rows) == 119 and set(columns).isdisjoint(rows)
    free = sorted(set(range(1, pairs))-set(columns)-set(rows))
    slots = {node: i for i, node in enumerate(rows+columns+free, 1)}
    assert set(slots) == set(range(1, pairs))

    def pack(a, b, c=0):
        assert 0 < a < 438 and 0 < b < 438 and 0 <= c < 4096
        return a | (b << 10) | (c << 20)

    depths = {i: 0 for i in range(1, start)}
    layers = {}
    for node in range(start, pairs):
        a, b = unpack(graph[node-start])
        level = 1+max(depths[a], depths[b])
        depths[node] = level
        layers.setdefault(level, []).append(pack(slots[a], slots[b], slots[node]))
    steps, stops = [], []
    for level in sorted(layers):
        steps.extend(layers[level])
        stops.append(len(steps))
    assert stops[-1] == PREFIX and max(map(len, layers.values())) < 320

    direct = []
    for pair, c in map(unpack, [*left, *right]):
        a, b = unpack(graph[pair-start])
        direct.append(pack(slots[a], slots[b], slots[c]))

    products, cached = [], []

    def group(lo, hi, live, outputs):
        assert live+hi-lo < 438
        for node in range(lo, hi):
            a, b = unpack(graph[node-start])
            assert max(slots[a], slots[b]) <= live
            products.append(pack(slots[a], slots[b]))
        for index, (pair, c) in enumerate(map(unpack, outputs)):
            if lo <= pair < hi:
                assert slots[c] <= live
                cached.append(pack(live+1+pair-lo, slots[c], index))

    group(pairs, first_row, 173, left)
    group(first_row, middle, 119, right)
    split = len(cached)-AXIS
    group(middle, end, 119, right)
    assert len(products) == 859 and split == 2092
    assert [v >> 20 for v in cached[:AXIS]] == list(range(AXIS))
    assert sorted(v >> 20 for v in cached[AXIS:]) == list(range(AXIS))
    values = screen.xs+screen.ys
    words = array("I", [*parameters(), *bases, *(slots[i] for i in range(1, start)),
                        *stops, *steps, *products, *direct, *cached])
    for value in values:
        words.frombytes(value.to_bytes(12, "little"))
    ownership = b"".join(row.to_bytes(MASK, "little") for row in screen.canonical)
    words.frombytes(ownership+bytes(-len(ownership) % 4))
    return words, stops, steps, products, direct, cached, split


def controls(screen):
    from flint import fmpz

    # k is the first prime position at each width. At high widths plant two
    # signs and one false tag. At 41 bits, read the known control unmodified.
    for bits in (41, *range(71, 84)):
        start = 1 << (bits-23)
        k = next(i for i in range(start, start+8192) if fmpz(1+(i << 22)).is_prime())
        q = 1+(k << 22)
        if bits == 41:
            yield bits, k, 0, 0
            continue
        y = 5*screen.ys[0]
        root = next(pow(t, k, q) for t in range(2, 256) if pow(t, k << 21, q) == q-1)
        injection = root*pow(y, -1, q) % q
        assert pow(injection*y, 1 << 21, q) == q-1
        assert pow(screen.xs[2]*y, 1 << 21, q) != q-1
        key = -(1 << 87)*pow(screen.yscale*y, 1 << 21, q) % q
        yield bits, k, injection, key


def make_grid():
    from gfn_discovery_parity_screen import schedule

    with redirect_stdout(None):
        screen = schedule(1)
    return screen, plan(screen)


def metadata(run):
    from gfn_discovery_grid_reference import fold

    screen, table = make_grid()
    words, stops, *_, split = table
    entries = []
    for bits, k, x, key in controls(screen):
        limbs = [(key >> i) & ((1 << 29)-1) for i in (0, 29, 58)]
        entries.append(f"{{{bits}, {k}ULL, {x % (1<<64)}ULL, {x >> 64}, "
                       f"{limbs[0]}, {limbs[1]}, {limbs[2]}}}")
    cases = ",\n".join(f"{{{b}, {k}ULL, {arm}}}" for b, k, arm in windows(run))
    audit_rows = ",\n".join(entries)
    header = f"""constexpr U levels = {len(stops)}, split = {split};
constexpr W table_hash = {fold(words)}ULL;
constexpr U table_bytes = {4*len(words)};
const Control controls[] = {{
{audit_rows}
}};
const Window windows[] = {{
{cases}
}};
"""
    return {HEADER: header, TABLE: words.tobytes().hex()}


def arithmetic():
    """Specialize the existing 87-bit Montgomery and sieve code for shift 22."""
    from gfn_five_sources import _replace

    names = ("gfn_progression.cuh", "gfn_progression_gate.cuh", "gfn_inverse_gate.cuh")
    base, gate, inverse = [(gfn_t4.DIR/name).read_text() for name in names]
    base = _replace(base, "q((Big(k) << 24)", "q((Big(k) << 22)")
    base = _replace(base, "double(k)*0x1p24", "double(k)*0x1p22")
    base = base.replace("2^24 k", "2^22 k")
    inverse = _replace(inverse, "(Big(k) << 24)", "(Big(k) << 22)")
    inverse = _replace(inverse, "i<23", "i<21")
    inverse = inverse[:inverse.index("// Test z + t")]+"""
GATE_INLINE bool passes(W k) {
    const Position p(k);
    const Big z = inverse_power(k).value();
    return (z >= p.q ? z-p.q : z) == p.one.value();
}
} // namespace progression::inverse_gate
#undef GATE_INLINE
"""
    gate = _replace(gate, "i<18", "i<16")
    gate = _replace(gate, "i<24", "i<22")
    gate = _replace(gate, "(W(origin) << 24)", "(W(origin) << 22)")
    gate = _replace(gate, "if (gate_detail::euler(k))",
                    "if (k < (W(1)<<48) ? gate_detail::euler(k) : inverse_gate::passes(k))")
    gate = gate.replace("Eighteen", "Sixteen").replace("2^23", "2^21").replace("2^24", "2^22")
    gate = _replace(gate, '#include "gfn_progression.cuh"', '#include "gfn_inverse_gate.cuh"')
    return dict(zip(names, (base, gate, inverse), strict=True))


def configuration(run):
    if run not in (0, 1):
        raise ValueError("Expected a primary or replication run")

    class Trial(gfn_t4.Trial):
        name = f"gfn-discovery-grid-{run}"
        driver = DRIVER
        files = (DRIVER, gfn_t4.DRIVER, CASE, HEADER, TABLE, UNIT, "gfn_progression.cuh",
                 "gfn_progression_gate.cuh", "gfn_inverse_gate.cuh")
        identity = {"calibration": name}
        window = 150
        success = "PASS GRID"
        needs_gmp = False

        @staticmethod
        def build(compiler, local_gmp):
            gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected build")
            return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                    "-Xptxas=-v", "-o", "check", UNIT]

        @staticmethod
        def payload():
            files = {name: (gfn_t4.DIR/name).read_text() for name in (DRIVER, gfn_t4.DRIVER, UNIT)}
            files[CASE] = f"RUN = {run}\n"
            files.update(arithmetic())
            files.update(metadata(run))
            return files
    return Trial


def replay(trial, attempt, run):
    import json
    from hashlib import sha256
    from mersenne_guarded_replay import RACE
    from gfn_discovery_grid_receipt import verify

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in trial.payload().items()}
    print("Attempt and digest", attempt, entry["report_sha256"])
    print("Build, trial, lease, checks, estimated and billed CU", report["build_seconds"],
          report["trial_seconds"], entry["released"]-entry["started"], len(entry["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    result = verify(report, run)
    print("Verified trial", result)
    return result


def main():
    if "--remote" in sys.argv:
        from gfn_discovery_grid_case import RUN
        return gfn_t4.main(configuration(RUN), __doc__)
    if not __debug__:
        raise RuntimeError("Enable preflight checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replication", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    run = int(args.replication)
    trial = configuration(run)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)
    if args.verify:
        return replay(trial, args.verify, run)

    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_grid_preflight import preflight

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    preflight(data, run)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed after local preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return replay(trial, report["attempt"], run)


if __name__ == "__main__":
    main()
