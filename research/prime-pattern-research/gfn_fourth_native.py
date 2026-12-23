"""Stage Clang PTX, assemble it offline on Linux and inspect sm_75 machine code."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic


CASES = ("screen", "base", "low", "high")


def stage(root):
    from gfn_fourth_codegen import assembly, BOUNDS
    from gfn_fourth_device import device_check
    import gfn_fourth_port as port
    from gfn_discovery_rotated_sass import SHAPES

    root.mkdir()
    shared = port.variant(port.column.sources(), "shared_both")[port.rounded.LAYOUT]
    radices = dict(base=None, low=min(port.RADICES), high=max(port.RADICES))
    for case in CASES:
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            if case == "screen":
                device_check(folder)
                text = assembly(folder, "device.cu")
            else:
                radix = radices[case]
                port.ptx(folder, port.sources(radix, shared), radix is not None)
                runtime = folder/"cuda_runtime.h"
                runtime.write_text(runtime.read_text()+BOUNDS)
                text = assembly(folder, "square.cu", runtime=runtime)
        entries = text.split(".visible .entry ")[1:]
        assert len(entries) == (5 if case == "screen" else 7)
        for entry in entries:
            name = entry.split("(")[0]
            if case == "screen":
                shape = 416, 2
            else:
                shape, = [(t, n) for role, (t, _, _, n) in SHAPES.items() if role in name]
            header = entry.split("{", 1)[0]
            match = re.search(r"\.maxntid\s+(\d+)\s+\.minnctapersm\s+(\d+)", header)
            assert match and tuple(map(int, match.groups())) == shape, (name, header)
        (root/(case+".ptx")).write_text(text)
        print(case, "PTX SHA-256", sha256(text.encode()).hexdigest())


def build(root, tools):
    """Needs only the three NVIDIA bin tools and Python's standard library."""
    start = monotonic()
    for tool in ("ptxas", "nvdisasm", "cuobjdump"):
        run([tools/tool, "--version"], check=True, timeout=10)
    for case in CASES:
        folder = root/case
        folder.mkdir()
        source = root/(case+".ptx")
        print(case, "PTX SHA-256", sha256(source.read_bytes()).hexdigest())
        jobs = [
            ("compiler", "ptxas", "-v", "-arch=sm_75", "-O3", source, "-o", "square.cubin"),
            ("assembly", "cuobjdump", "--dump-sass", "square.cubin"),
            ("resource", "cuobjdump", "--dump-resource-usage", "square.cubin"),
            ("second", "nvdisasm", "--print-code", "square.cubin"),
        ]
        for name, tool, *args in jobs:
            with (folder/(name+".txt")).open("w") as stream:
                run([tools/tool, *args], cwd=folder, check=True, timeout=45, stdout=stream,
                    stderr=stream if name=="compiler" else None)
    usage = getrusage(RUSAGE_CHILDREN)
    print("Build and disassembly CPU, wall, peak KiB",
          usage.ru_utime+usage.ru_stime, monotonic()-start, usage.ru_maxrss)


def audit(root):
    from gfn_discovery_rotated_sass import standalone
    from gfn_fourth_port import stress
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    costs = {}
    for case in CASES:
        folder = root/case
        count = 5 if case == "screen" else 7
        code = instructions((folder/"assembly.txt").read_text(), False, kernel_count=count)
        other = instructions((folder/"second.txt").read_text(), True, kernel_count=count)
        assert code == other
        timing = controls(folder, code)
        print(case, "cubin SHA-256", sha256((folder/"square.cubin").read_bytes()).hexdigest())
        resources(folder, code)
        if case != "screen":
            symbol, = [key for key in code if "middle" in key]
            mode = "reference" if case=="base" else "negate"
            costs[case] = standalone(code[symbol], timing[symbol], "middle", mode)
    assert costs["low"] == costs["high"]
    changes = [trial/base-1 for trial, base in zip(costs["low"], costs["base"], strict=True)]
    print("Middle weighted changes, visits, spacing, waits, loads, logical bytes",
          [f"{change:.6%}" for change in changes])
    for name, change in zip(("visits", "spacing"), changes[:2], strict=True):
        print("Sensitivity if elapsed time scaled with", name)
        stress(change)


def resources(folder, code):
    from gfn_discovery_rotated_sass import SHAPES

    report = (folder/"resource.txt").read_text()
    log = (folder/"compiler.txt").read_text()
    if folder.name != "screen":
        assert "CONSTANT[3]:24320" in report
    for name, body in code.items():
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"' for 'sm_75'")]
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        regs, stack, shared, local = map(int, row.groups())
        assert f"Used {regs} registers" in entry and local == 0
        assert re.findall(r"(\d+) bytes smem", entry) == ([str(shared)] if shared else [])
        if folder.name == "screen":
            threads, expected, dynamic, blocks = 416, 30080 if "wave_join" in name else 32596, 0, 2
        else:
            (threads, expected, dynamic, blocks), = [s for role, s in SHAPES.items() if role in name]
        assert shared == expected and blocks*(shared+dynamic) <= 65536
        assert blocks*threads*((regs+7)//8*8) <= 65536
        frame = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", entry)
        spills = tuple(map(int, frame.groups()))
        assert stack == spills[0]
        # Clang uses a single-block stand-in for grid sync in the pipeline.
        # Report its spills independently from the actual standalone middle.
        if "pipeline" not in name:
            assert spills == (0, 0, 0)
        print(name.split("EEEv")[0], "regs, smem, frame/store/load, sites incl padding",
              regs, shared, spills, len(body))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compiler checks")
    parser = ArgumentParser()
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--bin", type=Path)
    args = parser.parse_args()
    if args.action == "stage":
        stage(args.root.resolve())
    elif args.action == "build":
        build(args.root.resolve(), args.bin.resolve())
    else:
        audit(args.root.resolve())
