"""Replay the nine-layer schedules against a full-size negacyclic oracle."""

from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys

from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_kernel import ROOT, plan, rounded, sources
from gfn_discovery_phase_lanes import LAYOUT, measure
from gfn_half_fold_check import K, R, folded_bound, raw_bounds


def setup(folder):
    records = plan().fields
    payload = sources()
    assert sha256(payload[rounded.LAYOUT].encode()).hexdigest() == LAYOUT
    for name in (rounded.ARITHMETIC, rounded.LAYOUT):
        (folder/name).write_text(payload[name])
    rows = []
    for q, denominator, target, scale in records:
        expected = target*pow(denominator, -1, q) % q
        assert (scale**2*(1 << 18)-expected*R) % q == 0
        # Both sides of each pair enter the unchanged signed octet code.
        loose = folded_bound(3*K//2-1, q)
        raw = max(raw_bounds(q, loose, 0xff))
        sibling = folded_bound(raw, q)
        assert raw+sibling < R//2
        rows.append(f"{q} {scale} {expected} {raw} {sibling} {output_limit(q)}")
    return "\n".join(rows)+"\n"


def replay(folder):
    records = setup(folder)
    binary = folder/"square"
    search = folder/"search"
    flags = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]
    run([*flags, ROOT/"gfn_discovery_phase_search.cpp", "-o", search], check=True)
    run([*flags, "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", ROOT, ROOT/"gfn_discovery_phase_square.cpp", "-o", binary], check=True)
    original = run([search, "9", "2000"], stdout=PIPE, text=True, check=True).stdout
    revised = run([sys.executable, "-B", ROOT/"gfn_discovery_phase_search.py"],
                  input=original, stdout=PIPE, text=True, check=True).stdout
    output = run([binary], input=records+original+revised, text=True, check=True,
                 stdout=PIPE, timeout=180).stdout
    print(output, end="")
    counts = [line.split() for line in output.splitlines() if line.startswith("warp ")]
    for name, schedule, row in zip(("natural", "searched", "polished"),
                                   (None, original, revised), counts, strict=True):
        phases = [0]*2048
        if schedule:
            phases = [int(x) for line in schedule.splitlines()[-8:] for x in line.split()]
        assert len(phases) == 2048
        expected = measure(name, phases, 2141 if schedule else 2304)
        assert (int(row[3]), int(row[6])) == expected[-2:]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
