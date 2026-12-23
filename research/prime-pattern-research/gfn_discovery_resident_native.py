"""Build both complete resident trials offline and reconcile native sm_75 resource reports."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_discovery_parity_native import build

CASES = ("484", "538")


def sources(root, write, layout):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_parity_folds_native import stage
    from gfn_discovery_parity_t4 import SEGMENT, UNIT
    from gfn_discovery_resident import payload
    from gfn_discovery_resident_launch import segment

    with TemporaryDirectory() as tmp:
        with redirect_stdout(None):
            stage(Path(tmp), True)
        for case in CASES:
            folder = root/case/"parity"
            if write:
                folder.mkdir(parents=True)
            original = Path(tmp)/case/"parity"
            data = payload({p.name: p.read_text() for p in original.iterdir()}, layout)
            data[SEGMENT] = segment()
            if case == "538":
                # The warm-up also queries both kernels outside the segment.
                unit = data[UNIT].replace("ring::pipeline", "resident::pipeline")
                unit = unit.replace("ring::block_threads", "resident::rows")
                data[UNIT] = unit.replace("ring::shared_bytes", "parity_segment::resident_bytes")
                assert "ring::" not in data[UNIT]
            for name, body in data.items():
                if write:
                    (folder/name).write_text(body)
                assert (folder/name).read_bytes() == body.encode()
            print(case, "sources", manifest(data))


def inspect(folder):
    from gfn_skip_counts import instructions, opcode
    from gfn_skip_root_stalls import controls

    first = instructions((folder/"assembly.txt").read_text(), False, kernel_count=8)
    assert first == instructions((folder/"second.txt").read_text(), True, kernel_count=8)
    timings = controls(folder, first)
    print("cubin", sha256((folder/"square.cubin").read_bytes()).hexdigest())
    report = (folder/"resource.txt").read_text()
    log = (folder/"compiler.txt").read_text()
    ok = True
    pipelines = set()
    for name, body in first.items():
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:(\d+) SHARED:(\d+) LOCAL:(\d+)", report)
        reg, stack, shared, local = map(int, row.groups())
        record, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"'")]
        assert f"Used {reg} registers" in record
        stores, loads = map(int, re.search(r"(\d+) bytes spill stores, (\d+) bytes spill loads", record).groups())
        ok &= not (stack or local or stores or loads)
        if "pipeline" in name:
            a = int(name.split("ILi")[1][0])
            assert "resident" in name
            pipelines.add(a)
            ops = Counter(map(opcode, body))
            ok &= 0 < reg <= 128 and shared == 0
            print(a, "registers, stack, static, local, spill stores/loads", reg, stack, shared, local,
                  stores, loads, "sites", len(body), {k: n for k, n in ops.items()
                  if k.startswith(("LDL", "STL", "LDG", "STG", "BAR.SYNC", "SHFL"))})
    assert pipelines == {1, 3}
    print("Resource check", "pass" if ok else "reject")
    return ok, first, timings


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable resource checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    parser.add_argument("--layout", default="four")
    args = parser.parse_args()
    if args.action == "build":
        for case in CASES:
            build(args.root/case, args.toolkit, arms=("parity",))
    else:
        sources(args.root, args.action == "stage", args.layout)
        if args.action == "audit":
            passed = [inspect(args.root/case/"parity")[0] for case in CASES]
            if not all(passed):
                raise SystemExit("Exclude from timing")
