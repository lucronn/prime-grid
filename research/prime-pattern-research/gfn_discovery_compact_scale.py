"""Compile and audit both checkpoint conversions for short and compact carries."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from struct import pack
from subprocess import run


CASES = (484, 538)
ARMS = ("short", "packed")
UNIT = """#include <gfn_even_scale.cuh>
template __global__ void even_scale::convert<true>(unsigned*,unsigned*);
template __global__ void even_scale::convert<false>(unsigned*,unsigned*);
"""


def table(source, target):
    """Reconstruct the device records independently from the field ratios."""
    radix = 1 << 32
    records = bytearray()
    for old, new in zip(source.fields, target.fields, strict=True):
        q, _, _, src = old
        dst = new[-1]
        assert q == new[0] and 0 < q < radix//2
        weight = (radix*dst*pow(src, -1, q)+q//2) % q - q//2
        # q-1 is divisible by 2^19 so q*(2-q) == 1 modulo 2^32.
        folded = weight*(2-q) % radix
        assert (weight*src-radix*dst) % q == (folded*q-weight) % radix == 0
        records.extend(pack("<iiiI", q, q//2, weight, folded))
    assert len(records) == 11*16
    return bytes(records)


def sources(root):
    import gfn_discovery_even_scale as scale
    from gfn_discovery_compact_lift import CompactPlan
    from gfn_five_sources import _replace

    for d, factory in zip(CASES, (scale.parity.plan, scale.ordinary.plan), strict=True):
        original = factory()
        assert original.d == d
        short = scale.one_plan(original, bits=15)
        packed = CompactPlan(original)
        header = scale.header(original)
        for arm, target in zip(ARMS, (short, packed), strict=True):
            if arm == "packed":
                header = _replace(header, scale.weights(original, short), scale.weights(original, packed))
                header = _replace(header, scale.weights(short, original), scale.weights(packed, original))
            records = table(original, target)+table(target, original)
            folder = root/"scales"/str(d)/arm
            yield d, arm, folder, {"scale.cu": UNIT, "gfn_even_scale.cuh": header}, records


def stage(root):
    for d, arm, folder, files, records in sources(root):
        folder.mkdir(parents=True, exist_ok=True)
        for name, content in files.items():
            (folder/name).write_text(content)
        print(d, arm, "table", sha256(records).hexdigest())


def build(root, toolkit):
    """Run in the Linux guest with just the staged sources and the standard library."""
    nvcc = toolkit/"bin/nvcc"
    dump = toolkit/"bin/cuobjdump"
    disasm = toolkit/"bin/nvdisasm"

    def execute(command, folder=root):
        return run(command, cwd=folder, text=True, capture_output=True, check=True, timeout=120)

    assert "V13.0.88" in execute([nvcc, "--version"]).stdout
    assert execute(["g++-13", "-dumpfullversion"]).stdout.strip() == "13.3.0"
    for d in CASES:
        for arm in ARMS:
            folder = root/"scales"/str(d)/arm
            assert not (folder/"cuda_runtime.h").exists()
            command = [nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75",
                       "-Xcompiler=-pthread", "-I.", "-Xptxas=-v", "--cubin", "scale.cu",
                       "-o", "scale.cubin"]
            with (folder/"compiler.txt").open("w") as log:
                result = run(command, cwd=folder, stderr=log, timeout=120)
            if result.returncode:
                print((folder/"compiler.txt").read_text()[-1800:])
                result.check_returncode()
            for name, tool, flag in (("resource", dump, "--dump-resource-usage"),
                                     ("assembly", dump, "--dump-sass"),
                                     ("second", disasm, "--print-code")):
                output = execute([tool, flag, "scale.cubin"], folder)
                (folder/(name+".txt")).write_text(output.stdout)
            print(d, arm, "cubin", sha256((folder/"scale.cubin").read_bytes()).hexdigest())


def resources(folder, symbols):
    """Require consistent ptxas and cubin counts and space for four 256-lane blocks."""
    log = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    assert report.count("Function ") == log.count("Compiling entry function '") == len(symbols)
    registers = []
    for name in symbols:
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"' for 'sm_75'")]
        assert f"Function properties for {name}\n" in entry
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert re.findall(r"(\d+) bytes smem\b", entry) in ([], ["0"])
        count, = re.findall(r"Used (\d+) registers\b", entry)
        row, = re.findall(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        assert row == (count, "0", "0", "0")
        # Register allocation rounds up to multiples of 256 registers per warp.
        rounded = (int(count)+7)//8*8
        assert 0 < rounded*256*4 <= 65536
        registers.append(int(count))
    return registers


def conversion(code, times):
    """Count the successful path through each standalone scale kernel."""
    from gfn_discovery_even_receipt import CONVERSIONS
    from gfn_skip_counts import opcode

    totals = []
    # ToShort=true uses the first table at offset zero, saving an instruction
    # compared with the linked pilot where both tables require a base offset.
    for name, end in zip(CONVERSIONS, (32, 31), strict=True):
        path = code[name]
        assert path.index("EXIT")+1 == end
        assert path[end-17] == f"@P0 BRA {hex(16*end)}"
        assert not any(opcode(s).startswith(("CALL", "LDL", "STL")) for s in path)
        assert [opcode(s) for s in path[:end] if opcode(s).startswith(("BRA", "LDG", "STG", "RED"))] == [
            "LDG.E.SYS", "BRA", "STG.E.SYS"]
        # A partial warp sets the alarm in each active lane and exits.
        # A full warp delegates the same OR to lane zero.
        assert path[end:end+10] == [
            "VOTE.ANY R0, PT, PT",
            "ULDC.64 UR4, c[0x0][0x168]",
            "MOV R2, 0x1",
            "ISETP.EQ.U32.AND P0, PT, R0, -0x1, PT",
            "@!P0 RED.E.OR.STRONG.GPU [UR4], R2",
            "@!P0 EXIT",
            "S2R R0, SR_LANEID",
            "ISETP.EQ.U32.AND P0, PT, R0, RZ, PT",
            "@P0 RED.E.OR.STRONG.GPU [UR4], R2",
            "EXIT",
        ]
        steps = times[name][:end]
        totals.append((end, sum(t for t, _ in steps), sum(bool(mask) for _, mask in steps)))
    warps = 11*(1 << 21)//32
    return tuple(warps*sum(row) for row in zip(*totals, strict=True))


def audit(root):
    """Validate staged inputs, embedded tables and both instruction decoders."""
    from gfn_discovery_even_receipt import CONVERSIONS
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    results = {}
    for d, arm, folder, files, records in sources(root):
        assert all((folder/name).read_bytes() == content.encode() for name, content in files.items())
        raw = (folder/"scale.cubin").read_bytes()
        assert raw.count(records) == 1
        code = instructions((folder/"assembly.txt").read_text(), False, kernel_count=2)
        assert sorted(code) == CONVERSIONS
        assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=2)
        times = controls(folder, code, binary="scale.cubin")
        registers = resources(folder, CONVERSIONS)
        results[d, arm] = conversion(code, times)
        print(d, arm, "cubin", sha256(raw).hexdigest(), "registers", registers,
              "both directions visits, spacing, waits", results[d, arm])
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable scale validation")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "build":
        build(args.root, args.toolkit.resolve())
    elif args.action == "stage":
        stage(args.root)
    else:
        audit(args.root)
