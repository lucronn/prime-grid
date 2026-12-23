"""Isolate T4 integer/FP32 concurrency on matched, out-of-place middle stages."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import median
import sys

import gfn_t4
from gfn_t4 import require

DRIVER = Path(__file__).name
UNIT = "gfn_discovery_float_middle.cu"
ORDER = "gfn_discovery_float_order.h"
TRANSFORM = "gfn_discovery_float_transform.cuh"
LOCAL = (DRIVER, gfn_t4.DRIVER, UNIT, "gfn_warp_sensor.cuh", "gfn_dither_ntt.h",
         "gfn_discovery_float_roots.h", "gfn_discovery_float_ops.h", "gfn_discovery_float_pack.h")
ARMS = "KSBTFI"


def schedule():
    # Each block of six rounds balances position and within-round predecessors.
    order = [ARMS, ARMS[::-1]]
    for alphabet in (ARMS, "TIBSKF"):
        block = ["".join(alphabet[(i+j)%6] for j in (0, 1, 5, 2, 4, 3)) for i in range(6)]
        for slot in zip(*block, strict=True):
            require(Counter(slot) == Counter(ARMS), "unbalanced slots")
        pairs = Counter((a, b) for row in block for a, b in zip(row, row[1:]))
        require(pairs == Counter((a, b) for a in ARMS for b in ARMS if a != b), "unbalanced pairs")
        order.extend(block)
    return order


def float_rows(source):
    from gfn_five_sources import _replace

    source = _replace(source, "else __syncthreads();",
                      'else asm volatile("barrier.sync 1, 512;" ::: "memory");')
    head, body = source.split("// 768 models")
    body = body[body.index("    const int field ="):]
    body = _replace(body, "data.store(base+i*stride", "dst.store(base+i*stride")
    require(head.count("__syncthreads()") == 1 and "__syncthreads" not in body, "column barrier")
    return head+"""template<bool Small>
__device__ __forceinline__ void row_pair(Split dst, Split data, const Bank* __restrict__ banks,
                                         float* scratch) {
"""+body


class Trial(gfn_t4.Trial):
    driver = DRIVER
    name = "gfn-discovery-float-middle"
    identity = {"calibration": name, "order": schedule()}
    files = (*LOCAL, TRANSFORM, ORDER, "gfn_skipped_pair_transform.cuh",
             "gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h")
    needs_gmp = False
    success = "PASS FLOAT MIDDLE"
    window = 150

    @staticmethod
    def build(compiler, local_gmp):
        require(compiler == "g++-13" and not local_gmp, "unexpected compiler")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "--fmad=false", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", UNIT, "-ldl"]

    @staticmethod
    def payload():
        from gfn_discovery_float_bundle import integer_sources
        from gfn_discovery_float_emit import make_plan

        data = {name: (gfn_t4.DIR/name).read_text() for name in LOCAL}
        data.update(integer_sources())
        data[TRANSFORM] = float_rows((gfn_t4.DIR/TRANSFORM).read_text())
        orders = ",".join(map(json.dumps, schedule()))
        data[ORDER] = "constexpr char orders[14][7] = {"+orders+"};\n"
        for j, (q, *_) in enumerate(make_plan(484).fields):
            expr = f"k::primes[{j}]" if j < 8 else f"moduli[{j-8}]"
            data[ORDER] += f"static_assert({expr} == {q});\n"
        return data


def parse(output):
    lines = iter(output.splitlines())
    resources = {}
    for name, shared in zip(("K", "E", "FS", "FL", "BS", "BL"),
                            (17408, 17408, 32768, 32768, 50176, 50176), strict=True):
        label, arm, *values = next(lines).split()
        regs, size, local, active = map(int, values)
        require((label, arm) == ("KERNEL", name) and size == shared and 0 < regs <= 255 and
                local == 0 and active > 0, "unexpected kernel resources for "+name)
        if name in ("BS", "BL"):
            require(active == 1 and regs <= 80, "mixed occupancy")
        resources[name] = regs, active

    for expected in ("ORACLE K 23068672", "ORACLE FP 8388608", "DAMAGE 3"):
        require(next(lines) == expected, "failed arithmetic controls")
    clocks, temperatures = [], []
    timing = []
    for i, row in enumerate(schedule()):
        group = {}
        for j, arm in enumerate(row):
            sensor = next(lines).split()
            sample = next(lines).split()
            require(sensor[:3] == ["SENSOR", str(i), str(j)] and
                    sample[:5] == ["SAMPLE", str(i), str(j), arm, "32"], "unexpected trial order")
            mhz, temp = map(int, sensor[3:])
            event, wall = map(float, sample[5:])
            require(0 < mhz <= 2000 and 0 < temp < 100 and
                    all(isfinite(t) and t > 0 for t in (event, wall)), "invalid observation")
            clocks.append(mhz)
            temperatures.append(temp)
            group[arm] = event/32, wall/32
        if i >= 2:
            timing.append(group)
    require(list(lines) == [Trial.success], "incomplete or extra results")
    print("Registers and resident blocks", resources)
    print("SM MHz and Celsius ranges", min(clocks), max(clocks), min(temperatures), max(temperatures))
    return timing


def assess(groups):
    # Report every planned comparison. Overlap includes scheduling and memory effects.
    for index, clock in enumerate(("event", "wall")):
        times = [{arm: pair[index] for arm, pair in group.items()} for group in groups]
        print(clock, "mean ms", {a: sum(g[a] for g in times)/len(times) for a in ARMS})
        for arm in "BT":
            for ref in "KS":
                ratio = sum(g[arm] for g in times)/sum(g[ref] for g in times)
                paired = [1-g[arm]/g[ref] for g in times]
                print(clock, arm, "vs", ref, "pooled and median saving %, wins of 12",
                      100*(1-ratio), 100*median(paired), sum(delta > 0 for delta in paired))
        overlap = [(g["F"]+g["I"]-g["B"])/min(g["F"], g["I"]) for g in times]
        print(clock, "apparent overlap min, median, max", min(overlap), median(overlap), max(overlap))


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    require(entry["zero_balance"] and ledger["metered"] == 0, "unexpected charge")
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    hashes = {k: sha256(v.encode()).hexdigest() for k, v in Trial.payload().items()}
    require(hashes == report["source"], "source changed")
    print("Attempt, report SHA256, billed CU", report["attempt"], entry["report_sha256"], ledger["metered"])
    print("Compiler", report["version"].splitlines()[-1])
    assess(parse(report["trial"]))


def main():
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    require(__debug__, "enable validation checks")
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    if args.verify:
        return verify(args.verify)
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Manifest", digest, flush=True)
    if args.stage:
        args.stage.mkdir(parents=True)
        for name, body in data.items():
            (args.stage/name).write_text(body)
    if args.run:
        from gfn_inverse_t4 import run_free

        require(args.run == digest, "source changed after preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(report["attempt"])


if __name__ == "__main__":
    main()
