"""Build and compare the complete K/B pilot against the individual sm_75 binaries."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import PIPE, run
import sys
from tempfile import TemporaryDirectory
from time import monotonic


def stage(folder, d, write):
    from gfn_discovery_even_t4 import configuration
    from gfn_discovery_match_t4 import manifest

    trial = configuration(d)
    data = trial.payload()
    assert set(data) == set(trial.files)
    if write:
        folder.mkdir(parents=True)
        for name, content in data.items():
            (folder/name).write_text(content)
    assert all((folder/name).read_bytes() == content.encode() for name, content in data.items())
    print(d, len(data), "files, manifest", manifest(data))


def build(folder, d, toolkit):
    """Use the packaged worker's exact compile command inside a Linux guest."""
    sys.path.insert(0, str(folder))
    from gfn_discovery_even_t4 import configuration

    def execute(command, cwd=folder):
        return run(command, cwd=cwd, text=True, stdout=PIPE, check=True, timeout=120).stdout

    nvcc = toolkit/"bin/nvcc"
    dump = toolkit/"bin/cuobjdump"
    assert "V13.0.88" in execute([nvcc, "--version"])
    assert execute(["g++-13", "-dumpfullversion"]).strip() == "13.3.0"
    command = configuration(d).build("g++-13", False)
    assert command[0] == "nvcc"
    with (folder/"compiler.txt").open("w") as log:
        result = run([nvcc, *command[1:]], cwd=folder, stderr=log, timeout=120)
    if result.returncode:
        print((folder/"compiler.txt").read_text()[-1800:])
        result.check_returncode()
    with TemporaryDirectory(dir=folder) as tmp:
        execute([dump, "--extract-elf", "all", folder/"check"], tmp)
        images = {p: execute([dump, "--dump-resource-usage", p]) for p in Path(tmp).glob("*.cubin")}
        assert sum(data.count("Function ") for data in images.values()) == 29
        module, = [p for p, data in images.items() if data.count("Function ") == 29]
        (folder/"resource.txt").write_text(images[module])
        module.replace(folder/"square.cubin")
    (folder/"assembly.txt").write_text(execute([dump, "--dump-sass", "square.cubin"]))
    (folder/"second.txt").write_text(execute([toolkit/"bin/nvdisasm", "--print-code", "square.cubin"]))
    print(d, "module", sha256((folder/"square.cubin").read_bytes()).hexdigest())


MODULES = {
    484: "960be7aa33a1e9838d12735195ba5de9a30c040ce32bc978289242177c58fa92",
    538: "015ddbf873c968cc68ddd0e03d6bee390c2272d2afe3bdd7cf351b3e298781a1",
}


def linked(folder, d):
    from collections import Counter
    import re

    from gfn_discovery_even_receipt import check_build
    from gfn_discovery_match_receipt import native
    from gfn_skip_counts import instructions

    raw = (folder/"square.cubin").read_bytes()
    assert raw and (folder/"check").read_bytes().count(raw) == 1
    private = re.compile(rb"(_ZN61_GLOBAL__N__|_ZN59_INTERNAL_)([0-9a-f]{8})(?=_28_gfn_discovery_match_trial_cu_)")
    tags = private.findall(raw)
    assert len(tags) == 17 and len({tag for _, tag in tags}) == 1
    canonical = private.sub(lambda m: m[1]+b"00000000", raw)
    assert sha256(canonical).hexdigest() == MODULES[d]
    build_log = (folder/"compiler.txt").read_text()
    check_build(build_log)
    assert native(build_log) == [64, 64]
    assert native(build_log.replace("parity_", "unused_").replace("folded_", "parity_")) == [64, 64]
    assert build_log.count("0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads") == 29
    listing = (folder/"assembly.txt").read_text()
    code = instructions(listing, False, kernel_count=29)
    assert code == instructions((folder/"second.txt").read_text(), True, kernel_count=29)
    # Several pairs of kernels are byte-identical. Check their multiplicity
    # before using the embedded dependency masks and issue distances.
    times, copies = {}, Counter()
    for block in listing.split("Function : ")[1:]:
        name = block.split()[0]
        words = [int(w, 16) for w in re.findall(r"/\* 0x([0-9a-f]{16}) \*/", block)]
        assert len(words) == 2*len(code[name])
        copies[b"".join(w.to_bytes(8, "little") for w in words)] += 1
        times[name] = [(w >> 41 & 15, w >> 52 & 63) for w in words[1::2]]
    assert all(raw.count(body) == count for body, count in copies.items())
    return code, times


def conversion(code, times):
    """One successful path per warp in each direction. Exclude the alarm branch."""
    from gfn_discovery_even_receipt import CONVERSIONS
    from gfn_skip_counts import opcode

    totals = []
    for name in CONVERSIONS:
        path = code[name]
        end = path.index("EXIT")+1
        assert end == 32 and path[15] == "@P0 BRA 0x200"
        assert [opcode(s) for s in path[:end] if opcode(s).startswith(("BRA", "LDG", "STG"))] == [
            "LDG.E.SYS", "BRA", "STG.E.SYS"]
        steps = times[name][:end]
        totals.append((end, sum(t for t, _ in steps), sum(bool(mask) for _, mask in steps)))
    warps = 11*(1 << 21)//32
    return tuple(warps*sum(row) for row in zip(*totals, strict=True))


def linked_profile(folder, d, archive, arm, code, times):
    """Use standalone counts only for paths with matching instructions and schedules."""
    from contextlib import redirect_stdout
    from gfn_discovery_direct_paths import pipeline_metrics
    from gfn_discovery_even_native import inspect
    from gfn_discovery_parity_work import AXES, schedule
    from gfn_discovery_signed_traffic import protocol
    from gfn_skip_counts import instructions
    from gfn_skip_root_stalls import controls

    stem, exit_name = ("parity", "direct_exit") if arm == "K" else ("folded", "folded_exit")
    base = archive/f"{d}_{arm}"/"parity"
    with redirect_stdout(None):
        table, poll = inspect(archive, str(d), arm)
    prior = instructions((base/"assembly.txt").read_text(), False, kernel_count=8)
    previous_times = controls(base, prior)
    for key, path in prior.items():
        if "compare" in key:
            continue
        name = key.replace("14pair_transform", "16"+stem+"_transform")
        name = name.replace("4ring", "11"+stem+"_ring").replace("direct_exit", exit_name)
        if "pipeline" in key:
            assert protocol(code[name], times[name])[1] == poll
        else:
            assert code[name] == path and times[name] == previous_times[key]
    # Relocating the dispatch tables changes the compiled loop prologue.
    # Recount the actual linked paths for all 142 epochs of both multipliers.
    weights = schedule(folder)
    costs = pipeline_metrics(code, times, False, "_ZN11"+stem+"_ring8pipeline")
    assert all(costs[1, metric] == costs[3, metric] for metric in AXES)
    new = tuple(sum(weights[k]*v for k, v in costs[1, m].items()) for m in AXES)
    assert new[0]-table["sum"][0] == 142*40*32
    print(d, arm, "dispatch delta per cooperative square", tuple(x-y for x, y in zip(new, table["sum"], strict=True)))
    table["sum"] = new
    return table, poll


def audit(folder, d, archive):
    from gfn_discovery import MIXED, PLAIN
    from gfn_discovery_even_native import interval
    from gfn_discovery_parity_work import percent

    code, times = linked(folder, d)
    control, short = [linked_profile(folder, d, archive, a, code, times) for a in ("K", "short")]
    both = conversion(code, times)
    print(d, "both scale passes, visits, spacing, wait sites", both)
    for length in (MIXED, PLAIN):
        original = interval(control, length, "sum")
        candidate = tuple(x+y for x, y in zip(interval(short, length, "sum"), both, strict=True))
        print(d, length, "K/B and reductions %", original, candidate, percent(original, candidate))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and binary assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("stage", "build", "audit"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    cli.add_argument("--standalone", type=Path)
    args = cli.parse_args()
    start = monotonic()
    for case in (484, 538):
        path = args.root.resolve()/str(case)
        if args.action == "build":
            build(path, case, args.toolkit.resolve())
        else:
            stage(path, case, args.action == "stage")
            if args.action == "audit":
                if args.standalone is None:
                    cli.error("Pass the K/short archive with --standalone")
                audit(path, case, args.standalone)
    if args.action == "build":
        usage = getrusage(RUSAGE_CHILDREN)
        print("Build CPU seconds, wall, peak KiB", usage.ru_utime+usage.ru_stime,
              monotonic()-start, usage.ru_maxrss)
