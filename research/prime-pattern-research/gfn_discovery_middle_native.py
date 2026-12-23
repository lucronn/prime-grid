"""Stage integrated shifted squares and measure middle paths in native Turing code."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re

from gfn_direct_sass import path
from gfn_discovery_direct_native import compile_guest

LOW = ("original", "high", "fixed_original", "fixed_high", "fixed_mixed")
ROWS = ("row_fixed_original", "row_fixed_high", "row_fixed_mixed")
HIGH = ("original", "fixed_mixed", "row_fixed_original", "row_fixed_mixed")
PINS = {
    "low": "0324edd218ee3def510229d2f623b80cc65fe586cc270315b43f61e24884a72c",
    "high": "a7f02cb030d0d5158bc93fd2985d2f0e3763dcfda2067f7c916791ea33566ead",
}


def stage(root, point, choices):
    from gfn_discovery_middle_seven import sources

    for choice in choices:
        folder = root/choice
        folder.mkdir(parents=True)
        for name, body in sources(point, choice).items():
            (folder/name).write_text(body)


def resources(folder, name):
    compiler = (folder/"compiler.txt").read_text()
    stats = (folder/"resource.txt").read_text()
    record, = [s for s in compiler.split("Compiling entry function '") if s.startswith(name+"'")]
    assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in record
    match = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", stats)
    registers, stack, shared, local = map(int, match.groups())
    assert stack == local == 0 and registers == int(re.search(r"Used (\d+) registers", record)[1])
    if "middle" in name:
        assert registers <= 80 and shared == (17408 if folder.name in ROWS else 16384)
    else:
        assert registers <= 64
    return registers, shared


def profile(code, timing):
    from gfn_skip_counts import opcode

    # The existing path checker verifies both iterations, predicate definitions,
    # aligned back edges and disjoint spans before the control words are counted.
    end = code.index("EXIT")+1
    assert code.count("EXIT") == 1 and code[end] == "BRA "+hex(16*end)
    ops, spans, predicated = path(code[:end])
    indices = []
    for i in range(end):
        indices.append(i)
        if opcode(code[i]) == "BRA":
            indices.extend(range(int(code[i].split()[-1], 16)//16, i+1))
    assert Counter(opcode(code[i]) for i in indices) == ops
    assert ops["BAR.SYNC"] == 2
    memory = {op: n for op, n in ops.items() if op.startswith(("LD", "ST", "ULD"))}
    distance = sum(timing[i][0] for i in indices)
    waits = sum(timing[i][1] != 0 for i in indices)
    print("Sites, loops, predicated, visits, distance, waits, wide, high", end, spans,
          predicated, len(indices), distance, waits, ops["IMAD.WIDE"], ops["IMAD.HI"])
    print("Memory", memory)
    return len(indices), distance, waits, sum(memory.values())


def encoded_middle(folder):
    blocks = (folder/"assembly.txt").read_text().split("Function : ")[1:]
    tag = "10oct_detail6middle" if folder.name.startswith("v_") else "6detail6middle"
    middle, = [body for body in blocks if tag in body.split()[0]]
    return bytes.fromhex("".join(re.findall(r"/\* 0x([0-9a-f]{16}) \*/", middle)))


def audit(root, point, choices):
    from gfn_discovery_middle_seven import sources
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    others = None
    digest = sha256()
    profiles = {}
    for choice in choices:
        folder = root/choice
        for name, body in sorted(sources(point, choice).items()):
            assert (folder/name).read_bytes() == body.encode()
            digest.update(f"{choice}/{name} {sha256(body.encode()).hexdigest()}\n".encode())
        binary_hash = sha256((folder/"square.cubin").read_bytes())
        digest.update(binary_hash.digest())
        first = instructions((folder/"assembly.txt").read_text(), False, kernel_count=7)
        second = instructions((folder/"second.txt").read_text(), True, kernel_count=7)
        assert first == second
        times = controls(folder, first)
        name, = [symbol for symbol in first if "middle" in symbol]
        common = {n: (body, times[n], resources(folder, n)) for n, body in first.items() if n!=name}
        if others is None:
            others = common
        assert common == others
        print(point, choice, binary_hash.hexdigest(), resources(folder, name))
        profiles[choice] = profile(first[name], times[name])
    print("Source and binary manifest", digest.hexdigest())
    if tuple(choices) == (HIGH if point == "high" else LOW+ROWS):
        assert digest.hexdigest() == PINS[point]
    for choice, values in profiles.items():
        original = profiles[choices[0]]
        print(choice, "relative percent reductions", [round(100*(1-v/r), 5)
              for v, r in zip(values, original, strict=True)])
    return profiles


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the independent checks")
    parser = ArgumentParser()
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--point", choices=("low", "high"), default="low")
    parser.add_argument("--choices", nargs="+", choices=LOW+ROWS)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.choices is None:
        args.choices = HIGH if args.point == "high" else LOW+ROWS
    if args.action == "build":
        compile_guest(args.folder, args.toolkit, args.choices)
    else:
        function = stage if args.action == "stage" else audit
        function(args.folder, args.point, args.choices)
