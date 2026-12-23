"""Time the same full-length redraw with and without the verified export carries."""

from argparse import ArgumentParser
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_boundary import REPLAY
from gfn_discovery_direct_budget import OVERLAP
from gfn_discovery_direct_gain import FIXED, HIGH, LOW
from gfn_discovery_direct_kernel import CASES, ROOT
from gfn_discovery_direct_short import ShortPlan
from gfn_discovery_shift_checkpoint import generate


def compare(folder, s, planes):
    plan = ShortPlan(s, 1, raw=True)
    fields = plan.primes if s == OVERLAP else CASES[s][0]+FIXED
    if s == OVERLAP:
        assert len(set(REPLAY).intersection(fields)) == 4
    generate(folder, plan, fields)
    base = plan.radix
    rng = Random(20261221640)
    panel = [rng.randint(-base, base) for _ in range(8192)]
    panel.extend((-base, 1-base, -1, 0, 1, base-1, base, -base//16384))
    binary = folder/"refresh"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-I", folder, "-I", ROOT, "-isystem", "/opt/homebrew/include",
         "-L/opt/homebrew/lib", Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp",
         "-o", binary], check=True, timeout=30)
    command = [binary, "--planes"] if planes else [binary]
    outputs = run(command, input="\n".join(map(str, panel))+"\n", stdout=-1,
                  text=True, check=True, timeout=60).stdout.splitlines()
    print("Endpoint", s, outputs[0])
    records = {}
    for line in outputs[1:]:
        pair, mode, wall, cpu, projections, exact = line.split()
        records[int(pair), int(mode)] = float(wall), float(cpu), int(projections), int(exact)
    assert len(records) == 18
    direct = [records[i, 0] for i in range(8)]
    retained = [records[i, 1] for i in range(8)]
    print("Paired wall ms, projections, exact",
          [(round(1000*x[0], 3), round(1000*y[0], 3), *y[2:])
           for x, y in zip(direct, retained, strict=True)])
    passed = True
    for column, label in enumerate(("Wall", "CPU")):
        a = [x[column] for x in direct]
        b = [y[column] for y in retained]
        ratios = [x/y for x, y in zip(a, b, strict=True)]
        passed &= median(b) <= .9*median(a) and min(ratios) > 1
        print(label, "median ms, min/max paired speedup, pooled speedup, saving %",
              *(round(z, 6) for z in (1000*median(a), 1000*median(b), min(ratios),
                                      max(ratios), sum(a)/sum(b), 100*(1-sum(b)/sum(a)))))
    print("Timing criterion", passed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable physical replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--planes", action="store_true", help="process contiguous fields")
    args = parser.parse_args()
    for endpoint in (LOW, HIGH, OVERLAP):
        with TemporaryDirectory() as tmp:
            compare(Path(tmp), endpoint, args.planes)
