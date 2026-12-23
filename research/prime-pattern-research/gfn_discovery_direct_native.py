"""Generate and audit the native 40-block retimed carry and standalone exit."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_direct_sass import build


ARMS = ("forward", "direct", "shift")
CASES = tuple(f"{arm}_{point}" for point in ("low", "high") for arm in ARMS)
REFERENCE = ("v_one", "v_four")
PINS = {
    CASES: "e16d645280c00c926f19a7d79e3c6e4edf892e70c4a00f6f919036a7d4dbb59d",
    REFERENCE: "ed258716c0383646b3d3c60c064e7e7b0207ea686b3ce89e1b58cd91f63edbf8",
}


def sources(name):
    import gfn_discovery_direct_exit as exit_study
    import gfn_discovery_direct_kernel as k

    arm, point = name.split("_")
    if arm == "v":
        from gfn_ring_sustained_t4 import configuration

        trial = configuration(point)
        data = trial.payload()
        flags = [arg[2:].replace("=", " ") for arg in trial.build("g++-13", False)
                 if arg.startswith("-D")]
        files = {key: data[key] for key in ("gfn_dither_ntt.h", "gfn_pair_transform.cuh",
                 "gfn_oriented.cuh", "gfn_oct_carry.cuh", "gfn_oct_plan.h", k.KERNEL)}
        files["square.cu"] = "".join(f"#define {flag}\n" for flag in flags)+k.UNIT.replace(
            "<gfn_ring_kernel.cuh>", '"gfn_ring_kernel.cuh"')
        return files
    s = {"low": k.LOW, "high": k.HIGH}[point]
    trial = arm != "forward"
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        layout = k.setup(folder, s)
        if trial:
            k.configure(folder, s, layout, arm)
        files = {k.dispatch.HEADER: k.header(trial)}
        for item in (k.dispatch.wide.LAYOUT, "gfn_oriented.cuh", k.dispatch.TABLE):
            files[item] = (folder/item).read_text()
        files["gfn_dither_ntt.h"] = (k.ROOT/"gfn_dither_ntt.h").read_text()
        unit = k.UNIT.replace("unsigned*,unsigned*,", "unsigned*,")
        if trial:
            for item in (k.RING, k.CARRY, "gfn_discovery_direct_exit.cuh"):
                files[item] = (k.ROOT/item).read_text()
            files[k.PLAN] = (folder/k.PLAN).read_text()
            files[k.KERNEL] = f'#include <{k.RING}>\n#include <{k.dispatch.HEADER}>\n'
            unit += exit_study.UNIT
        else:
            for item in ("gfn_dither_carry.cuh", "gfn_dither_plan.h"):
                files[item] = (folder/item).read_text()
            files[k.KERNEL] = k.dispatch.helpers(True)
        files["square.cu"] = unit
    # The isolated compiler has only local headers and the genuine CUDA SDK.
    return {item: re.sub(r'#include <(gfn_\w+\.\w+)>', r'#include "\1"', code)
            for item, code in files.items()}


def stage(root, names):
    for name in names:
        folder = root/name
        folder.mkdir(parents=True)
        for item, body in sources(name).items():
            (folder/item).write_text(body)


def compile_guest(root, toolkit, names):
    from resource import RUSAGE_CHILDREN, getrusage
    from time import monotonic

    start = monotonic()
    build(root, toolkit, names)
    timing = getrusage(RUSAGE_CHILDREN)
    print("Build CPU, wall, peak KiB", timing.ru_utime+timing.ru_stime,
          monotonic()-start, timing.ru_maxrss)


def audit(root, names):
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_root_stalls import controls

    total = 0
    pin = sha256()
    for name in names:
        folder = root/name
        for filename, body in sorted(sources(name).items()):
            assert (folder/filename).read_bytes() == body.encode()
            pin.update(f"{name}/{filename} {sha256(body.encode()).hexdigest()}\n".encode())
        binary = (folder/"square.cubin").read_bytes()
        pin.update(sha256(binary).digest())
        text = (folder/"assembly.txt").read_text()
        count = text.count("Function : ")
        first = instructions(text, False, kernel_count=count)
        second = instructions((folder/"second.txt").read_text(), True, kernel_count=count)
        assert first == second
        controls(folder, first)
        checked = []
        total += sum(map(len, first.values()))
        compiler = (folder/"compiler.txt").read_text()
        report = (folder/"resource.txt").read_text()
        for kernel, code in first.items():
            if not kernel.startswith(("_ZN4ring8pipeline", "_ZN11direct_exit5carry")):
                continue
            record, = [s for s in compiler.split("Compiling entry function '") if s.startswith(kernel+"'")]
            row = re.search(rf"Function {kernel}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
            sizes = tuple(map(int, row.groups()))
            spill = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads",
                              record)
            metrics = tuple(map(int, spill.groups()))
            syncs = [s for s in code if opcode(s).startswith("BAR.SYNC")]
            a = int(kernel.split("ILi")[1][0])
            exit_kernel = kernel.startswith("_ZN11direct_exit")
            checked.append((exit_kernel, a))
            if exit_kernel:
                assert sizes == (42, 0, 7168, 0) and syncs == ["BAR.SYNC 0x0"]*2
            elif name in REFERENCE:
                assert sizes == (64, 0, 32768, 0) and syncs == ["BAR.SYNC 0x0"]*9
            else:
                assert syncs.count("BAR.SYNC 0x1, 0x200") == 2
                assert syncs.count("BAR.SYNC 0x2, 0x200") == 2
                assert sizes == (64, metrics[0], 0, 0)
            if name.startswith("forward"):
                assert metrics == ((40, 84, 64) if a == 1 else (48, 92, 72))
            else:
                assert metrics == (0, 0, 0)
            print(name, "exit" if exit_kernel else "pipeline", a, len(code), sizes, metrics)
        expected = [(False, 1), (False, 3)]
        if name.startswith(("direct", "shift")):
            expected += [(True, 1), (True, 3)]
        assert sorted(checked) == expected
    assert pin.hexdigest() == PINS[names]
    print("Matched instructions and pin", total, pin.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--reference", action="store_true")
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    names = REFERENCE if args.reference else CASES
    if args.action == "stage":
        stage(args.root, names)
    elif args.action == "build":
        compile_guest(args.root, args.toolkit.resolve(), names)
    else:
        audit(args.root, names)
