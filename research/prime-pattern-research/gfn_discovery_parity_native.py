"""Build the archived full GFN trials offline and check their embedded T4 kernels."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from resource import RUSAGE_CHILDREN, getrusage
from tempfile import TemporaryDirectory
from time import monotonic

from gfn_direct_sass import command


MANIFESTS = {
    "shift": "d5e8c68e642985b0d2da3bca44ac606a04f0212b2b8e136348a6f897afee8eab",
    "parity": "5ab4af47341d85091964259b2f0b72ae317498aaacabd1e94d5ff69443595edc",
}
BINARIES = {
    "shift": "e63885abcb4832e8529f5c3327026ef1b6da2f1d95096ca9f62ed88f8591fe40",
    "parity": "05bf3a28fda39af2f08d619053dfd831596bccf91faf96167b7383c4289bb6d6",
}


def options(arm):
    return ["-ccbin", "g++-13", "-std=c++17", "-O3", "-I.", "-arch=sm_75",
            "-Xptxas=-v", "-o", "check", f"gfn_discovery_{arm}_trial.cu", "-ldl"]


def check_sources(root, arm, *, stage=False):
    import gfn_discovery_parity_t4 as parity
    import gfn_discovery_shift_t4 as shift
    import gfn_t4

    trial = {"shift": shift, "parity": parity}[arm].Trial
    folder = root/arm
    assert trial.build("g++-13", False) == ["nvcc", *options(arm)]
    payload = trial.payload()
    assert set(payload) == set(trial.files)
    if stage:
        folder.mkdir(parents=True)
    for item, body in payload.items():
        if stage:
            (folder/item).write_text(body)
        assert (folder/item).read_bytes() == body.encode()
    hashes = gfn_t4.sources(folder, trial.files)
    digest = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    print(arm, "files, manifest", len(hashes), digest)
    assert digest == MANIFESTS[arm]


def build(root, toolkit, *, arms=MANIFESTS):
    """Keep the linked executable so its embedded code can be checked separately."""
    start = monotonic()
    nvcc = str(toolkit/"bin/nvcc")
    dump = str(toolkit/"bin/cuobjdump")
    disassemble = str(toolkit/"bin/nvdisasm")
    version = command(root, [nvcc, "--version"]).stdout
    assert "V13.0.88" in version
    print(version.splitlines()[-2], command(root, ["g++-13", "-dumpfullversion"]).stdout.strip())
    for arm in arms:
        folder = root/arm
        result = command(folder, [nvcc, *options(arm)])
        (folder/"compiler.txt").write_text(result.stderr)
        # The linked runtime also embeds an empty sm_75 module.
        with TemporaryDirectory(dir=folder) as tmp:
            command(tmp, [dump, "--extract-elf", "all", str((folder/"check").resolve())])
            modules = {p: command(tmp, [dump, "--dump-resource-usage", p.name]).stdout
                       for p in Path(tmp).glob("*.cubin")}
            assert sum(row.count("Function ") for row in modules.values()) == 8
            cubin, = (p for p, row in modules.items() if row.count("Function ") == 8)
            cubin.replace(folder/"square.cubin")
        for name, tool, flag in (("resource", dump, "--dump-resource-usage"),
                                 ("assembly", dump, "--dump-sass"),
                                 ("second", disassemble, "--print-code")):
            text = command(folder, [tool, flag, "square.cubin"]).stdout
            (folder/(name+".txt")).write_text(text)
        print(arm, "cubin", sha256((folder/"square.cubin").read_bytes()).hexdigest())
    usage = getrusage(RUSAGE_CHILDREN)
    print("Build CPU, wall, peak KiB", usage.ru_utime+usage.ru_stime, monotonic()-start,
          usage.ru_maxrss)


def inspect(folder, *, expected_digest=None):
    from gfn_discovery_shift_receipt import native
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_root_stalls import controls

    build_log = (folder/"compiler.txt").read_text()
    native(build_log)
    first = instructions((folder/"assembly.txt").read_text(), False, kernel_count=8)
    assert first == instructions((folder/"second.txt").read_text(), True, kernel_count=8)
    timing = controls(folder, first)
    digest = sha256((folder/"square.cubin").read_bytes()).hexdigest()
    assert digest == (BINARIES[folder.name] if expected_digest is None else expected_digest)
    print(folder.name, "cubin", digest, "instructions", sum(map(len, first.values())))
    report = (folder/"resource.txt").read_text()
    assert "CONSTANT[3]:24320" in report
    found = []
    for symbol, code in first.items():
        row = re.search(rf"Function {symbol}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        reg, stack, shared, local = map(int, row.groups())
        record, = [s for s in build_log.split("Compiling entry function '") if s.startswith(symbol+"'")]
        assert stack == local == 0 and f"Used {reg} registers" in record
        sync = [s for s in code if opcode(s) == "BAR.SYNC"]
        if "pipeline" in symbol:
            shape, threads, required, dynamic = "pipeline", 1024, 1, 65536
            assert sync.count("BAR.SYNC 0x1, 0x200") == sync.count("BAR.SYNC 0x2, 0x200") == 2
            assert shared == 0
        elif "columns" in symbol:
            shape, threads, required, dynamic = "columns", 512, 2, 0
            assert shared == 32768 and len(sync) == 1
        elif "middle" in symbol:
            shape, threads, required, dynamic = "middle", 256, 3, 0
            assert shared == (17408 if folder.name == "parity" else 16384) and len(sync) == 2
        elif "direct_exit" in symbol:
            shape, threads, required, dynamic = "carry", 256, 2, 0
            assert shared == 7168 and sync == ["BAR.SYNC 0x0"]*2
        else:
            assert "compare" in symbol and not shared
            shape, threads, required, dynamic = "compare", 256, 1, 0
        found.append(shape)
        # sm_75 reserves registers per warp in multiples of 256.
        rounded = (reg+7)//8*8
        capacity = min(1024//threads, 65536//(threads*rounded))
        if shared+dynamic:
            capacity = min(capacity, 65536//(shared+dynamic))
        assert capacity >= required
        print(shape, "registers, static, dynamic, capacity", reg, shared, dynamic, capacity)
    assert sorted(found) == ["carry"]*2 + ["columns"]*2 + ["compare", "middle"] + ["pipeline"]*2
    return first, timing


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable native validation")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "build":
        build(args.root, args.toolkit)
    else:
        for name in MANIFESTS:
            check_sources(args.root, name, stage=args.action == "stage")
            if args.action == "audit":
                inspect(args.root/name)
