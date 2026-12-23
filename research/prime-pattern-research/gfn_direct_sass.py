"""Generate the GFN transform arms and audit offline NVIDIA sm_75 machine code."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
from subprocess import run


UNIT = """#include "gfn_pair_transform.cuh"

void launch(const unsigned* input, unsigned* work, const pair_transform::Bank* bank) {
    pair_transform::square(input, work, bank);
}
"""
CONTROLS = ("scalar8", "vector8", "original8", "row8", "pitch8", "original16",
            "row16", "pitch16", "center16", "wide16")
FIXED = tuple("fixed_"+arm for arm in CONTROLS[2:8])
ARMS = CONTROLS+FIXED


def fixed(source, *, direct):
    """Use the already expanded column layers with sixteen fixed register positions."""
    from gfn_five_sources import _replace

    # Only the last parent changes orientation for a direct sixteen-term square.
    if direct:
        source = _replace(source, "constexpr bool swap = Depth>0 && (Group&1);",
                          "constexpr bool swap = Depth>0 && (Group&1) && !(Base==8192 && Depth==3);")
    signature = "template<bool Inverse, int Levels, int Base>\nPAIR_INLINE void run("
    start = source.index(signature)
    end = source.index("\n}\n", start)+3
    source = source[:start]+source[end:]
    values = ", ".join(f"x[{i}]" for i in range(16))
    stores = "\n".join(f"        x[{i}] = result.r{i};" for i in range(16))
    pairs = "\n".join(f"        split(x[{i}],x[{i+8}],w,q,false,false);" for i in range(8))
    wrapper = f"""{signature}S* x, S q, const Bank* table, int start) {{
    if constexpr (Levels==1) {{
        static_assert(!Inverse && Base==131072);
        const Root w = load<Base>(table,start,q);
{pairs}
    }} else {{
        static_assert(Levels==4 && (Base==512 || Base==8192));
        const ColumnWords words{{{values}}};
        const auto result = column_run<Inverse,4,Base>(words,q,table,start);
{stores}
    }}
}}

"""
    marker = "template<bool Inverse>\nPAIR_INLINE ColumnWords exchange("
    return _replace(source, marker, wrapper+marker)


def generate():
    from gfn_direct_sixteen import floor, layout, middle_layout, octet, padded, vector

    scalar = octet.layout()
    old = floor.layout(forward=True, inverse=True)
    direct = layout("high")
    sources = {
        "scalar8": scalar,
        "vector8": vector.layout(scalar),
        "original8": old,
        "row8": middle_layout(old),
        "pitch8": padded(old),
        "original16": direct,
        "row16": middle_layout(direct),
        "pitch16": padded(direct),
        "center16": middle_layout(layout("center")),
        "wide16": middle_layout(layout("wide")),
    }
    for arm in CONTROLS[2:8]:
        sources["fixed_"+arm] = fixed(sources[arm], direct=arm.endswith("16"))
    return sources


def stage(root):
    from gfn_direct_sixteen import rounded

    sources = generate()
    assert tuple(sources) == ARMS
    for arm, source in sources.items():
        assert source.count("__launch_bounds__(256,3) middle") == 1
        assert source.count("__launch_bounds__(512,2) columns") == 1
        folder = root/arm
        folder.mkdir(parents=True, exist_ok=True)
        (folder/rounded.LAYOUT).write_text(source)
        (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
        (folder/"gfn_dither_ntt.h").write_bytes((rounded.ROOT/"gfn_dither_ntt.h").read_bytes())
        (folder/"square.cu").write_text(UNIT)
    print("Source map", fingerprint(root))


def fingerprint(root, arms=ARMS):
    manifest = []
    for arm in arms:
        folder = root/arm
        for name in ("gfn_pair_transform.cuh", "gfn_oriented.cuh", "gfn_dither_ntt.h", "square.cu"):
            digest = sha256((folder/name).read_bytes()).hexdigest()
            manifest.append(f"{arm}/{name} {digest}\n")
    return sha256("".join(manifest).encode()).hexdigest()


def command(folder, args):
    result = run(args, capture_output=True, text=True, cwd=folder, timeout=60)
    if result.returncode:
        raise RuntimeError(result.stderr[-2400:])
    return result


def build(root, toolkit, arms=ARMS):
    """Use an unpacked CUDA toolkit. Only the generated sources enter the include path."""
    nvcc = str(toolkit/"bin/nvcc")
    version = command(root, [nvcc, "--version"]).stdout
    assert "V13.0.88" in version
    print(version.splitlines()[-2], command(root, ["g++-13", "-dumpfullversion"]).stdout.strip())
    print("Source map", fingerprint(root, arms))
    for arm in arms:
        folder = root/arm
        assert not (folder/"cuda_runtime.h").exists()
        result = command(folder, [nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75",
                                  "-Xptxas=-v", "--cubin", "square.cu", "-o", "square.cubin"])
        (folder/"compiler.txt").write_text(result.stderr)
        for name, tool, flag in (("resource", "cuobjdump", "--dump-resource-usage"),
                                 ("assembly", "cuobjdump", "--dump-sass"),
                                 ("second", "nvdisasm", "--print-code")):
            output = command(folder, [str(toolkit/"bin"/tool), flag, "square.cubin"])
            (folder/(name+".txt")).write_text(output.stdout)
        print(arm, sha256((folder/"square.cubin").read_bytes()).hexdigest())

def check_host():
    from tempfile import TemporaryDirectory
    from gfn_direct_sixteen import padded_host, quartet, rounded

    sources = generate()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
        for name, eight in (("fixed_row8", True), ("fixed_row16", False)):
            print("Host replay", name)
            (folder/rounded.LAYOUT).write_text(sources[name])
            quartet.check(folder, host_program=lambda: padded_host(eight, row=True),
                          omitted_scale=4 if eight else 8)


def assembly(text, second):
    """Resolve both disassemblers' branch targets, including end padding."""
    assert re.search(r"\.target\s+sm_75\b", text)
    delimiter = r"\.section\s+\.text\." if second else r"Function : "
    kernels = {}
    for block in re.split(delimiter, text)[1:]:
        name = re.match(r"\w+", block).group()
        labels = {}
        instructions = []
        for line in block.splitlines():
            stripped = line.strip()
            if stripped.startswith(".L_x_") and stripped.endswith(":"):
                labels[stripped[:-1]] = len(instructions)*16
            match = re.match(r"/\*([a-f0-9]+)\*/\s+([^;]+);", stripped)
            if match:
                assert int(match[1], 16) == 16*len(instructions)
                instructions.append(" ".join(match[2].replace(".reuse", "").split()))
        assert instructions.count("EXIT") == 1
        for i, line in enumerate(instructions):
            if second and "BRA " in line:
                reference = re.search(r"[(](\.L_x_\d+)[)]", line)
                instructions[i] = line.partition("BRA ")[0]+"BRA "+hex(labels[reference[1]])
        end = instructions.index("EXIT")+1
        assert instructions[end] == "BRA "+hex(end*16)
        assert set(instructions[end+1:]) <= {"NOP"}
        assert name not in kernels
        kernels[name] = instructions[:end]
    assert len(kernels) == 3
    return kernels


def verify_loop(lines, start, stop):
    """The only allowed branch is a uniform four-at-a-time count through eight positions."""
    pred = lines[stop].split()[0].removeprefix("@")
    block = lines[start:stop]
    check, = (line for line in block if line.startswith(f"ISETP.NE.AND {pred}, PT, "))
    reg, = re.findall(r"\bU?R\d+\b", check)
    if reg.startswith("U"):
        assert check == f"ISETP.NE.AND {pred}, PT, RZ, {reg}, PT"
        initializers = {f"UMOV {reg}, 0x8"}
        decrement = f"UIADD3 {reg}, {reg}, -0x4, URZ"
    else:
        assert check == f"ISETP.NE.AND {pred}, PT, {reg}, -0x8, PT"
        pair = int(reg[1:]) & ~1
        initializers = {f"CS2R R{pair}, SRZ", f"MOV {reg}, RZ",
                        f"IMAD.MOV.U32 {reg}, RZ, RZ, RZ"}
        decrement = f"IADD3 {reg}, {reg}, -0x4, RZ"
    writes = re.compile(rf"(?:@\S+ )?[\w.]+ {reg},")
    init = next(line for line in reversed(lines[:start])
                if line in initializers or writes.match(line))
    assert init in initializers
    assert [line for line in block if writes.match(line)] == [decrement]
    assert block.index(decrement) < block.index(check)
    assert not any(re.match(rf"[\w.]+ {pred},", line) for line in block[block.index(check)+1:])


def path(lines):
    """Expand verified disjoint two-trip loops. Count every instruction site through EXIT."""
    visits = []
    previous = 0
    spans = []
    for i, line in enumerate(lines):
        op = line.split()[int(line.startswith("@"))]
        assert not op.startswith(("CALL", "JMP", "RET", "BRX", "BSSY", "BSYNC"))
        if op == "BRA":
            assert re.fullmatch(r"@P\d+ BRA 0x[0-9a-f]+", line)
            address = int(line.split()[-1], 16)
            assert address % 16 == 0
            start = address//16
            assert previous <= start < i
            verify_loop(lines, start, i)
            visits.extend(lines[previous:start])
            visits.extend(lines[start:i+1]*2)
            spans.append(i+1-start)
            previous = i+1
    visits.extend(lines[previous:])
    ops = Counter(s.split()[int(s.startswith("@"))] for s in visits)
    return ops, spans, sum(s.startswith("@") for s in visits)


def resources(folder):
    compiler = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    found = {}
    for block in compiler.split("Compiling entry function '")[1:]:
        name, target = block.split("'", 1)
        assert target.startswith(" for 'sm_75'")
        stack, stores, loads = map(int, re.search(
            r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", target).groups())
        regs, shared = map(int, re.search(r"Used (\d+) registers, .*?(\d+) bytes smem", target).groups())
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        assert tuple(map(int, row.groups())) == (regs, stack, shared, 0)
        threads = 256 if "6middle" in name else 512
        resident = min(1024//threads, 65536//(threads*((regs+7)//8)*8),
                       65536//(((shared+255)//256)*256))
        assert resident == (3 if threads == 256 else 2)
        found[name] = regs, stack, stores, loads, shared
    assert len(found) == 3
    return found


def inspect(folder):
    first = assembly((folder/"assembly.txt").read_text(), False)
    second = assembly((folder/"second.txt").read_text(), True)
    usages = resources(folder)
    assert first.keys() == second.keys() == usages.keys()
    counts = {}
    for name, lines in first.items():
        assert lines == second[name], f"disassemblers disagree on {name}"
        ops, spans, predicated = path(lines)
        regs, stack, stores, loads, shared = usages[name]
        if "6middle" not in name:
            assert not any((spans, stack, stores, loads, predicated))
            assert ops["BAR.SYNC"] == 1 and shared == 32768
            assert ("ILb1E" in name) != ("ILb0E" in name)
            counts["inverse" if "ILb1E" in name else "forward"] = (regs, ops.total())
            continue
        arm = folder.name
        assert len(spans) == (0 if arm in FIXED else 4)
        assert ops["BAR.SYNC"] == 2
        if arm in FIXED:
            assert not predicated
        print(arm, "regs/frame/store/load/shared", *usages[name],
              "body", len(lines), "extra", spans, "visits", ops.total(), "predicated", predicated)
        counts["middle"] = usages[name], ops, predicated
    return counts


def audit(root):
    digest = fingerprint(root)
    print("Source map", digest)
    assert digest == "288022941497736be0fcc6c5522ce4c9d070d737efe7cb97c55f3aef72896af8"
    records = {arm: inspect(root/arm) for arm in ARMS}
    for arm, record in records.items():
        if arm not in ("scalar8", "vector8"):
            assert record["forward"] == (63, 803) and record["inverse"] == (63, 800)
    assert records["scalar8"]["middle"][0] == (80, 8, 8, 8, 16384)
    for arm in ("vector8", "original8", "row8"):
        expected = (79, 0, 0, 0, 17408) if arm == "row8" else (80, 0, 0, 0, 16384)
        assert records[arm]["middle"][0] == expected
    _, original_ops, conditional = records["original8"]["middle"]
    original = original_ops.total()
    assert original == 2582 and conditional == 520
    for arm in ("fixed_row8", "fixed_row16"):
        usage, ops, _ = records[arm]["middle"]
        assert usage == (80, 0, 0, 0, 17408)
        assert ops.total() < original-conditional
        print(arm, "savings % if every old predicated instruction were free",
              round(100*(1-ops.total()/(original-conditional)), 6))
    for arm in ("original8", "row8", "row16", "fixed_original8", "fixed_row8", "fixed_row16"):
        usage, ops, _ = records[arm]["middle"]
        assert usage[1:4] == (0, 0, 0)

        def group(*prefixes):
            return sum(v for op, v in ops.items() if op.startswith(prefixes))

        print(arm, "MOV, wide, high, IADD3, global, shared, savings %",
              group("MOV", "IMAD.MOV"), group("IMAD.WIDE"), group("IMAD.HI"), group("IADD3"),
              group("LDG", "STG"), group("LDS", "STS"), round(100*(1-ops.total()/original), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all resource and arithmetic checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = cli.add_subparsers(dest="action", required=True)
    commands.add_parser("host")
    commands.add_parser("stage").add_argument("folder", type=Path)
    commands.add_parser("audit").add_argument("folder", type=Path)
    compile_cli = commands.add_parser("build")
    compile_cli.add_argument("folder", type=Path)
    compile_cli.add_argument("toolkit", type=Path)
    args = cli.parse_args()
    if args.action == "stage":
        stage(args.folder)
    elif args.action == "build":
        build(args.folder, args.toolkit.resolve())
    elif args.action == "audit":
        audit(args.folder)
    else:
        check_host()
