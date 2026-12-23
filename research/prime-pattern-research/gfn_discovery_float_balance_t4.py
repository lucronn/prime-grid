"""Compare fixed and independently scheduled 2:1 middle groups on a free T4."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import sys

import gfn_discovery_float_middle_t4 as middle
import gfn_t4
from gfn_t4 import require

DRIVER = Path(__file__).name
KERNELS = "gfn_discovery_float_balance.cuh"
SINGLE = "bb138494043c9faa99c836f7b849599a58697c8cc69448cc6658aa220599e236"


def section(source, start, stop):
    begin = source.index(start)
    return source[begin:source.index(stop, begin)]


def add_single(data, one):
    """Give the pinned single-row functions their own namespace beside the pair."""
    from gfn_discovery_float_single import OPS, TRANSFORM
    from gfn_five_sources import _replace

    address = section(one[OPS], "template<int Stride>", "} // namespace float_ntt")
    src = one[TRANSFORM]
    transfer = section(src, "template<bool Read, int Stride>", "#if defined(__CUDACC__)")
    reorder = section(src, "template<int From, int To>", "template<bool Inverse, bool Small>")
    row = section(src, "template<bool Small>\n__device__ __forceinline__ void row_single", "#endif")
    row = _replace(row, "float* scratch) {", "float* scratch, int physical) {")
    row = _replace(row, "    const int physical = int(blockIdx.x);\n", "")
    end = "#endif\n} // namespace float_ntt"
    extra = "namespace single {\n"+address+transfer+reorder+row+"} // namespace single\n"
    data[TRANSFORM] = _replace(data[TRANSFORM], end, extra+end)


def add_balanced_integer(data, one):
    """Only the 768-thread block requires a variable integer barrier."""
    from gfn_discovery_float_single import INTEGER
    from gfn_five_sources import _replace

    src = one[INTEGER]
    reorder = section(src, "template<int Planes, int From, int To>", "template<bool Inverse>")
    row = section(src, "template<int Planes>\nPAIR_INLINE void transform_row", "__global__")
    reorder = _replace(reorder, "void reorder(", "void balanced_reorder(")
    row = _replace(row, "void transform_row(", "void balanced_row(")
    require(row.count("reorder<") == 4, "integer exchanges")
    extra = reorder+row.replace("reorder<", "balanced_reorder<")
    end = "#endif\n} // namespace detail"
    data[INTEGER] = _replace(data[INTEGER], end, extra+end)


def driver(source):
    from gfn_five_sources import _replace

    previous = section(source, "// Mode 1 runs just", "template<class T>\n__global__ void compare")
    source = _replace(source, previous, '#include "'+KERNELS+'"\n\n')
    source = _replace(source, "8192*sizeof(float)+1088*sizeof(integer::TileWord)", "16384+2*17408")
    source = _replace(source, "shared == 50176", "shared == 51200")
    old = section(source, "        } else {\n            const bool partial", "        }\n    }\n\n    bool matches")
    source = _replace(source, old, """        } else if (arm=='T') {
            pooled<true><<<dim3(1536,2),256>>>(dst,src,tables);
            pooled<false><<<dim3(1536,2),256>>>(dst,src,tables);
        } else {
            const int mode = arm=='F' ? 1 : arm=='I' ? 2 : 3;
            balanced<true><<<dim3(512,2),768,shared>>>(dst,src,tables,mode);
            balanced<false><<<dim3(512,2),768,shared>>>(dst,src,tables,mode);
""")
    stats = section(source, '    stats("BS"', "    Experiment bench;")
    source = _replace(source, stats, """    stats("BS",balanced<true>,768,shared);
    stats("BL",balanced<false>,768,shared);
    stats("TS",pooled<true>,256,0);
    stats("TL",pooled<false>,256,0);
""")
    return _replace(source, middle.Trial.success, Trial.success)


class Trial(middle.Trial):
    driver = DRIVER
    name = "gfn-discovery-float-balance"
    identity = {"calibration": name, "order": middle.schedule()}
    success = "PASS FLOAT BALANCE"
    files = (*middle.Trial.files, DRIVER, KERNELS)

    @staticmethod
    def payload():
        from gfn_discovery_float_single import sources, MIDDLE
        from gfn_discovery_match_t4 import manifest

        data = middle.Trial.payload()
        one = sources()
        require(manifest(data) == MIDDLE and manifest(one) == SINGLE, "input study changed")
        add_single(data, one)
        add_balanced_integer(data, one)
        data[middle.UNIT] = driver(data[middle.UNIT])
        for name in (DRIVER, KERNELS):
            data[name] = (gfn_t4.DIR/name).read_text()
        return data


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    budget = json.loads((folder/"budget.json").read_bytes())
    entry, = budget["history"]
    require(entry["zero_balance"] and budget["metered"] == 0, "unexpected charge")
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    hashes = {k: sha256(v.encode()).hexdigest() for k, v in Trial.payload().items()}
    require(hashes == report["source"], "source changed")
    print("Attempt, SHA256, estimated CU, billed CU", report["attempt"], entry["report_sha256"],
          budget["elapsed_estimate"], budget["metered"])
    print("Build, trial, receipt, release seconds", report["build_seconds"], report["trial_seconds"],
          entry["received"]-entry["started"], entry["released"]-entry["started"])
    print("Meter checks", len(entry["meter_checks"]), "compiler", report["version"].splitlines()[-1])
    assess(report["trial"])


def assess(output):
    lines = iter(output.splitlines())
    for arm, size, active in (("K", 17408, 3), ("E", 17408, 3), ("FS", 32768, 1), ("FL", 32768, 1),
                              ("BS", 51200, 1), ("BL", 51200, 1), ("TS", 17408, 3), ("TL", 17408, 3)):
        line = next(lines)
        name, label, registers, shared, local, count = line.split()
        require((name, label, int(shared), int(local), int(count)) == ("KERNEL", arm, size, 0, active)
                and 0 < int(registers) <= (128 if arm.startswith("F") else 80), "resources "+arm)
        print(line)
    for control in ("ORACLE K 23068672", "ORACLE FP 8388608", "DAMAGE 3"):
        require(next(lines) == control, control)

    groups = []
    for i, row in enumerate(middle.schedule()):
        group = {}
        for j, arm in enumerate(row):
            sensor = next(lines).split()
            sample = next(lines).split()
            require(sensor[:3] == ["SENSOR", str(i), str(j)] and
                    sample[:5] == ["SAMPLE", str(i), str(j), arm, "32"], "unexpected sample order")
            frequency, degrees = map(int, sensor[3:])
            event, wall = map(float, sample[5:])
            require(0 < frequency <= 2000 and 0 < degrees < 100 and
                    all(isfinite(t) and t > 0 for t in (event, wall)), "bad measurements")
            group[arm] = event/32, wall/32
        if i >= 2:
            groups.append(group)
    require(list(lines) == [Trial.success] and len(groups) == 12, "incomplete trial")
    middle.assess(groups)
    for arm in "BT":
        wins = sum(all(group[arm][c] < group[ref][c] for c in (0, 1) for ref in "KS")
                   for group in groups)
        improves = all(sum(group[arm][c] for group in groups) < sum(group[ref][c] for group in groups)
                       for c in (0, 1) for ref in "KS")
        print(arm, "joint wins, screen", wins, wins >= 10 and improves)


def main():
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    require(__debug__, "enable source and arithmetic checks")
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--stage", type=Path)
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--status", action="store_true")
    args = parser.parse_args()
    if args.status:
        return gfn_t4.main(Trial, __doc__)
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
