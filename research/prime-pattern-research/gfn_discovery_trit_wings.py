"""Full 2^21 cubic field replay, carry-independent T4 transform probes and prices."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import log2, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_float_native as native

ROOT = Path(__file__).resolve().parent
HEADERS = ("gfn_discovery_trit_octet.cuh", "gfn_discovery_trit_wings.cuh")
PROBES = ("columns", "middle")
KINDS = ((0, 28), (0, 29), (1, 30), (2, 29), (2, 30))


def stage(root):
    for probe in PROBES:
        folder = root / probe
        folder.mkdir(parents=True)
        for filename in HEADERS:
            (folder / filename).write_bytes((ROOT / filename).read_bytes())
        source = f'#include "{HEADERS[-1]}"\nnamespace trit_wings {{\n'
        if probe == "middle":
            for kind, shift in KINDS:
                source += (f"template __global__ void middle_probe<{kind},{shift}>"
                           "(S*,const Bank*,int,S);\n")
        else:
            for shift in (28, 29, 30):
                for inverse, prefix in ((0, 0), (1, 0), (0, 1)):
                    if prefix and shift == 28:
                        continue
                    source += (f"template __global__ void column_probe<{shift},{inverse},{prefix}>"
                               "(S*,const Column*,int,S);\n")
        (folder / "square.cu").write_text(source + "}\n")
    print("Input map", native.fingerprint(root, PROBES))


def arguments():
    from gfn_discovery_trit_coset import N, EXTRA, RIGHT, R, T, VARIABLE, first, second
    from gfn_discovery_trit_octet import variant, CASES

    rng = Random(20261223234)
    assert CASES == KINDS and N == 1 << 21
    for plan in (first(), second()):
        fields = tuple(q for q in VARIABLE if plan.radix % q == 0) + EXTRA
        assert len(fields) == 12
        s = prod(fields)
        for q in fields + RIGHT:
            kind, shift = variant(q)
            part = (s // q if kind else T // q) % q
            for previous in ((1,) if kind else (1, 3, 9)):
                if kind:
                    scale = (1 + (shift == 30)) * R**2 * pow(part, -1, q)
                else:
                    scale = R**3 * (previous * part)**3 * pow(s * part, -1, q)
                scale = scale * pow(N//8, -1, q) % q
                faults = q == EXTRA[0]
                yield plan.d, (kind, shift, q, plan.radix % q, s % q, part, previous,
                               scale, rng.getrandbits(32), faults)


def host():
    import ctypes
    from gfn_discovery_trit_pairing import FORWARD, INVERSE

    source = (ROOT / HEADERS[-1]).read_text()
    for shift in (28, 29, 30):
        mask = "0" + INVERSE[shift][1:]
        assert f"0b{mask}u : 0b{FORWARD[shift]}u" in source
    blocks = Counter()
    damaged = 0
    with TemporaryDirectory() as tmp:
        module = Path(tmp) / "wings.so"
        run(["clang++", "-std=c++20", "-O3", "-fPIC", "-shared", "-fsanitize=undefined",
             "-fsanitize-trap=undefined", str(Path(__file__).with_suffix(".cpp")), "-o", module],
            check=True)
        library = ctypes.CDLL(str(module))
        library.check.argtypes = [ctypes.c_int32]*8 + [ctypes.c_uint32, ctypes.c_bool]
        library.check.restype = None
        for d, args in arguments():
            print("Checking d, q, previous", d, args[2], args[6], flush=True)
            library.check(*args)
            blocks[d] += 1
            if args[-1]:
                damaged += 3
    assert blocks == {484: 27, 538: 27} and damaged == 6
    print("Full field runs, residues, rejected faults", blocks.total(), blocks.total() << 21, damaged)


def inspect(root):
    import re
    from gfn_discovery_trit_budget import count
    from gfn_skip_counts import opcode

    with TemporaryDirectory() as tmp:
        stage(Path(tmp))
        assert native.fingerprint(Path(tmp), PROBES) == native.fingerprint(root, PROBES)
    results = {}
    for probe, size in (("columns", 8), ("middle", 5)):
        folder = root / probe
        print(probe, sha256((folder / "square.cubin").read_bytes()).hexdigest())
        bodies, schedules = native.listing(folder, size)
        middle = probe == "middle"
        records = {}
        for name, code in bodies.items():
            key = tuple(map(int, re.findall(r"L[ib](\d+)E", name)))
            regs, stack, shared = native.resources(folder, name)
            assert not stack and regs <= (80 if middle else 64)
            assert shared == (17408 if middle else 32768)
            end, = [i for i, line in enumerate(code) if opcode(line) == "EXIT"]
            assert code[end] == "EXIT"
            ops = Counter(map(opcode, code[:end]))
            assert not any(op.startswith(("BRA", "JMP", "CALL", "RET", "LDL", "STL")) for op in ops)
            assert ops["LDG.E.SYS"] == ops["STG.E.SYS"] == 16
            assert ops["BAR.SYNC"] == (2 if middle else 1)
            assert ops["STS"] == ops["LDS.U"] == (32 if middle else 16)
            assert ops["STS.128"] == ops["LDS.U.128"] == (8 if middle else 0)
            assert ops["SHFL.BFLY"] == (0 if middle else 8)
            assert key not in records
            records[key] = count(code, schedules[name], range(end + 1))
            print(probe, key, "regs", regs, "visits spacing waits wide", records[key])
        results[probe] = records
    assert set(results["middle"]) == set(KINDS)
    return results


def transforms(results, d, arm):
    """The three incoming T scales are alternatives for the same five fields."""
    counts = Counter((a[0], a[1]) for case, a in arguments() if case == d and a[6] == 1)
    assert counts == dict(zip(KINDS, (2, 3, 5, 1, 6), strict=True))
    columns = results["columns"]
    middle = sum(n * results["middle"][key] for key, n in counts.items())
    forward = sum(n * columns[shift, 0, int(kind == 2 and arm == "uniform")]
                  for (kind, shift), n in counts.items())
    inverse = sum(n * columns[shift, 1, 0] for (_, shift), n in counts.items())
    print(d, arm, "visits per field warp F, I, middle",
          *(round(v[0] / counts.total(), 3) for v in (forward, inverse, middle)))
    return 4096 * (forward + inverse + middle), 4096 * middle


def control(folder, d, probes):
    """Remove the old transform charges and grant free entry and root preload."""
    import numpy as np
    from gfn_discovery_trit_budget import BLOCKS, GROUP, MIDDLE, anchor, count, linked, overhead

    step, fixed = anchor(folder, d, probes)
    bodies, schedules, _, _ = linked.native(folder)
    mid, = [key for key in bodies if "middle" in key]
    middle = count(bodies[mid], schedules[mid], range(bodies[mid].index("EXIT") + 1))
    offsets = []
    for name, code in bodies.items():
        if "pipeline" not in name:
            continue
        paths, _ = linked.paths(code)
        timing = schedules[name]
        inverse = count(code, timing, paths["I"])
        forward = count(code, timing, paths["F"])
        assert (inverse[0], forward[0], middle[0]) == (641, 591, 1286)
        end = paths["C"][-1]
        # One epoch has the entry, preload and exactly one round of dispatch.
        dispatch = count(code, timing, [51, 52, *range(end + 1, end + 4)])
        setup = overhead(code, timing, end, 1, 2 * BLOCKS) - 2 * BLOCKS * GROUP * dispatch
        assert setup[0] == 41200
        offset = fixed - setup - MIDDLE * middle
        offsets.append((offset - MIDDLE * (inverse + forward), offset))
    assert len(offsets) == 2 and np.array_equal(*offsets)
    return step, *offsets[0]


def compare(results, carry, controls):
    import numpy as np
    import gfn_discovery_trit_native as probes
    from gfn_discovery_trit_budget import MIDDLE, allowance, prices

    with TemporaryDirectory() as tmp:
        probes.stage(Path(tmp))
        assert native.fingerprint(Path(tmp), probes.PROBES) == native.fingerprint(carry, probes.PROBES)
    for d in probes.CASES:
        rows = [control(controls / str(d) / arm, d, probes.profiles(carry, f"{d}/{arm}")[""])
                for arm in probes.BINARY]
        # Give the ternary variants the most favorable calibration for each
        # metric. Form the joint visits+wide price before taking any minima.
        scenarios_by_control = np.array([[prices(x) for x in row] for row in rows])
        step, offset, parity = scenarios_by_control.min(axis=0)
        slowest = scenarios_by_control[:, 0].max(axis=0)
        limit = allowance() * step
        print(d, "binary minima", step, "limit", limit.round(1))
        for arm in probes.TERNARY:
            full, middle = transforms(results, d, arm)
            # Giving away the entire cubic carry, grid and reset still leaves
            # the three transforms. Check both endpoints of visits + a*wide.
            loose = log2(3) * slowest[[0, 4]]
            endpoints = prices(full)[[0, 4]]
            print(d, arm, "transforms, slowest binary without reserve, excess %",
                  endpoints, loose.round(1), (100 * (endpoints / loose - 1)).round(4))
            assert np.all(endpoints > loose)
            groups = probes.profiles(carry, f"{d}/{arm}")
            best = np.min([prices(row[2]) for variants in groups.values()
                           for row in variants.values()], axis=0)
            scenarios = {
                "transforms alone": prices(full),
                "combined": prices(full) + offset + best,
                "binary column parity": prices(middle) + parity + best,
            }
            for label, value in scenarios.items():
                print(d, arm, label, "excess %", (100 * (value / limit - 1)).round(4))
            room = (limit - parity - best) / MIDDLE
            print(d, arm, "maximum middle at parity", room.round(3))
            print(d, arm, "middle reduction needed %", (100 * (1 - MIDDLE * room / prices(middle))).round(4))
            cheapest = min(row[0] for row in results["middle"].values())
            assert cheapest > room[0]
            print(d, arm, "excess % if every middle costs", cheapest,
                  round(100 * MIDDLE * (cheapest - room[0]) / limit[0], 4))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("host", "stage", "build", "inspect"))
    parser.add_argument("directory", type=Path, nargs="?")
    parser.add_argument("--toolkit", type=Path)
    parser.add_argument("--carry", type=Path, help="compiled cubic and binary carry probes")
    parser.add_argument("--controls", type=Path, help="linked compact lift binaries")
    args = parser.parse_args()
    if (args.carry or args.controls) and not (args.mode == "inspect" and args.carry and args.controls):
        parser.error("use --carry and --controls together with inspect")
    if args.mode == "host":
        host()
        return
    if args.directory is None:
        parser.error("specify a staging directory")
    root = args.directory.resolve()
    if args.mode == "stage":
        stage(root)
    elif args.mode == "build":
        if args.toolkit is None:
            parser.error("specify the CUDA toolkit")
        native.build(root, args.toolkit.resolve(), PROBES)
    else:
        results = inspect(root)
        if args.carry:
            compare(results, args.carry.resolve(), args.controls.resolve())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    main()
