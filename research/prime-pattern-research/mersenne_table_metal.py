"""Bounded, paced Metal comparison at the 389151821 CUDA crossover exponent."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from mersenne_crossover_t4 import EARLIER, EXPONENT, LEADS
from mersenne_guarded_replay import (
    ARCHIVE, EXPONENT as LOCK_EXPONENT, check_host, digest, metal_source, run_worker,
)
from mersenne_native_build import build
from mersenne_native_checked import CANDIDATE, checked_source
from mersenne_native_guard import _replace
from mersenne_native_probe import PLANS, kernel_overrides


SPECS = {8: "4:1K:8:512:101", 10: PLANS["10x1024"], 11: PLANS["11x1024"]}
ORDER = (8, 10, 11, 11, 10, 8)
HELD_SHA256 = "58911c9ecb64c341df7b0a375c0c081a0c73f54d10f9f1ba9b9bcea4c56dc368"


def trial_source(folder):
    """Reuse the direct benchmark's seed, GMP product, and canonical export."""
    check_host()
    original, _ = metal_source(9)
    source = checked_source(folder, original)
    alias = folder / "mersenne_native_alias.hpp"
    header = alias.read_text()
    alias.write_text(header[header.index("mpz_class asInteger("):])
    direct = Path(__file__).with_name("mersenne_direct_t4.hpp").read_text()
    methods = direct[:direct.index("    void warm(")]
    begin = source.index("    // Regression only.")
    end = source.index("\n};\n\nint run(", begin)
    source = source[:begin] + methods + Path(__file__).with_suffix(".hpp").read_text() + source[end:]
    source = _replace(source, f"constexpr unsigned exponent = {CANDIDATE};",
                      f"constexpr unsigned exponent = {EXPONENT};")
    return "#include <cstring>\n" + source


def compile_trial(folder):
    return build(folder, trial_source(folder), kernel_overrides(), table=True)


def parse(log, order, trials):
    plans = []
    times = {}
    for line in log.splitlines():
        if line.startswith("PLAN "):
            _, visit, size, spec, maximum = line.split()
            if (int(visit) != len(plans) or spec != SPECS.get(int(size)) or int(maximum) < EXPONENT
                    or int(size) == 8 and int(maximum) != 416_410_496
                    or int(size) == 10 and int(maximum) != 409_909_920):
                raise ValueError(line)
            plans.append(int(size))
        elif line.startswith(("CHAIN ", "PRODUCT ")):
            tag, visit, size, index, *rest = line.split()
            key = int(visit), int(index), int(rest[0]) if tag == "CHAIN" else 0
            elapsed = float(rest[-1])
            if (key in times or not isfinite(elapsed) or elapsed <= 0 or
                    int(visit) != len(plans)-1 or int(size) != plans[-1]):
                raise ValueError(line)
            times[key] = elapsed
    expected = {(v, i, n) for v in range(len(order)) for i in range(trials) for n in (0, 2, 8)}
    if (tuple(plans) != tuple(order) or times.keys() != expected or
            log.count("PASS GMP step 30") != len(order) or
            log.count("PASS GMP unequal product") != len(order) or
            log.count("PASS GMP chain") != 2*len(order)*trials or
            log.count("PASS GMP product") != len(order)*trials or
            log.count("PASS preserved operand") != len(order)*trials or
            log.count("TABLE_TRIAL 10485760 bytes verified") != order.count(10) or
            log.count("PASS width wrap, differing input and both sides of half") != order.count(10)):
        raise ValueError("Incomplete device comparison")
    return times


def steady_records(log, order):
    if tuple(order) != (8, 10):
        raise ValueError("expected the 8M hybrid and the 10M table")
    expected = [(pair, order[i]) for pair, lead in enumerate(LEADS) for i in (lead, 1-lead)]
    parse(log, [size for _, size in expected], 0)
    checks = []
    times = {}
    for line in log.splitlines():
        if line.startswith("PLAN "):
            if checks:
                raise ValueError("missing evidence at the previous visit")
            if int(line.split()[2]) == 10:
                checks.extend(["TABLE_TRIAL 10485760 bytes verified",
                               "PASS width wrap, differing input and both sides of half"])
            checks.extend(["PASS GMP step 30", "PASS GMP unequal product",
                           "PASS GMP held product", "STEADY"])
        elif line.startswith(("PASS ", "TABLE_TRIAL ", "STEADY ")):
            timing = line.startswith("STEADY ")
            if not checks or checks.pop(0) != ("STEADY" if timing else line):
                raise ValueError(line)
            if not timing:
                continue
            _, pair, size, start, run, stop = line.split()
            values = tuple(map(float, (start, run, stop)))
            key = int(pair), int(size)
            if key in times or not all(isfinite(t) and t > 0 for t in values):
                raise ValueError(line)
            times[key] = values
    if checks or list(times) != expected:
        raise ValueError("missing or out-of-order steady trial")
    return times


def verify_seeds(folder, *, steady=False):
    for name in ("seed-30.bin", "multiply-30.bin"):
        if digest(folder / name) != EARLIER[name]:
            raise RuntimeError("historical GMP digest differs")
    if steady and digest(folder / "held-14.bin") != HELD_SHA256:
        raise RuntimeError("held GMP reference differs")


def prepare_steady(binary, folder):
    """Cache the independent GMP endpoint across interrupted Metal runs."""
    if not (folder / "held-14.bin").exists():
        log = run_worker([binary, "prepare"], folder, limit=60)
        if log.splitlines().count("PASS GMP reference 14") != 1:
            raise ValueError("missing independent GMP reference")
    verify_seeds(folder, steady=True)


def measure(binary, folder, order=ORDER, trials=2, *, steady=False):
    check_host()
    with (ARCHIVE / f"prp-{LOCK_EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if steady:
            if tuple(order) != (8, 10):
                raise ValueError("expected the 8M hybrid and the 10M table")
            prepare_steady(binary, folder)
            check_host()
        args = [binary, "steady" if steady else str(trials), *(SPECS[n] for n in order)]
        log = run_worker(args, folder, limit=85)
        verify_seeds(folder, steady=steady)
        if steady:
            (folder / "steady.log").write_text(log)
    times = steady_records(log, order) if steady else parse(log, order, trials)
    for line in log.splitlines():
        if line.startswith(("PLAN ", "TABLE_TRIAL ", "PASS width", "CHAIN ", "PRODUCT ", "STEADY ")):
            print(line)
    if steady:
        baseline, tested = order
        for label, indices in (("all", range(8)), ("first", range(4)), ("last", range(4, 8)),
                               ("stock leads", (0, 3, 5, 6)), ("table leads", (1, 2, 4, 7))):
            left, right = (mean(times[i, size][1] for i in indices)/12 for size in (baseline, tested))
            print(label, f"ms per step {left:.6f} vs {right:.6f}, saved {1-right/left:.4%}, "
                         f"speedup {left/right:.5f}")
    elif trials:
        for size in sorted(set(order)):
            def average(count):
                return mean(value for (v, _, n), value in times.items()
                            if n == count and order[v] == size)
            short, long, product = map(average, (2, 8, 0))
            print(f"{size}M two {short:.5f} eight {long:.5f} product {product:.5f} "
                  f"increment {(long-short)/6:.5f} ms")
    return times


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Pinned bundle checks require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steady", action="store_true", help="paired width-to-width squares")
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        folder = Path(work).resolve()
        order = (8, 10) if args.steady else ORDER
        measure(compile_trial(folder), folder, order, steady=args.steady)
