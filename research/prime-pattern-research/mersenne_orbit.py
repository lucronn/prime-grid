"""Compare three native M61 passes with a single five-row Metal kernel."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from mersenne_guarded_replay import ARCHIVE, EXPONENT, check_host, run_worker
from mersenne_native_build import PRPLL, build
from mersenne_native_guard import _replace


ORDER = ((0, 1, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0), (0, 2, 1), (1, 0, 2))
SOURCE = Path(__file__)


def subgroups(text, routines):
    # The stock tail has just one group of 64. In the five-group
    # variant scope these three helpers to their own 64-thread group.
    for routine in routines:
        start = text.index("void OVERLOAD " + routine)
        end = text.index("\n}", start)
        body = _replace(text[start:end], "u32 me = get_local_id(0);",
                        """u32 me = get_local_id(0);
#if defined(ORBIT_TEST)
  me %= G_H;
#endif""")
        text = text[:start] + body + text[end:]
    return text


def compile_trial(folder):
    check_host()
    cl = PRPLL / "src/cl"
    util = subgroups((cl / "tailutil.cl").read_text(),
                     ("reverse(local T2_GF61", "reverseLine(local T2_GF61"))
    tail = subgroups((cl / "tailsquare.cl").read_text(), ("pairSq(u32 N, GF61",))
    tail += "\n" + SOURCE.with_suffix(".cl").read_text()
    return build(folder, SOURCE.with_suffix(".cpp").read_text(),
                 {"tailutil.cl": util, "tailsquare.cl": tail})


def parse(log, timed=True):
    times = {}
    matches = []
    for line in log.splitlines():
        if line.startswith("MATCH "):
            matches.append(tuple(map(int, line.split()[1:])))
        if line.startswith("STAGE "):
            _, group, mode, repeats, ms = line.split()
            key = int(group), int(mode)
            if key in times or repeats != "6" or not isfinite(float(ms)) or float(ms) <= 0:
                raise ValueError(line)
            times[key] = float(ms)
    seeds = (0, 20261220, 1048583) if timed else (0, 20261220)
    if matches != [(seed, mode, 5242880) for seed in seeds for mode in (1, 2)]:
        raise ValueError("missing full-field comparison")
    expected = [(i, mode) for i, order in enumerate(ORDER) for mode in order] if timed else []
    if list(times) != expected or "FFT: 10M 3:2K:5:512:101" not in log:
        raise ValueError("unexpected configuration or timing order")
    return times


def report(log):
    times = parse(log)
    for name, indices in (("all", range(6)), ("first", range(3)), ("last", range(3, 6))):
        base, natural, packed = (mean(times[i, j] for i in indices) for j in range(3))
        print(f"{name} ms {base:.6f} natural {natural:.6f} saved {1-natural/base:.5%}, "
              f"packed {packed:.6f} saved {1-packed/base:.5%}")
    for j in (1, 2):
        print("wins", j, sum(times[i, j] < times[i, 0] for i in range(6)))


def measure(binary, folder, timed=False):
    check_host()
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        log = run_worker([binary, "time" if timed else "check"], folder, limit=42)
    print(log, end="")
    (folder / ("orbit.log" if timed else "check.log")).write_text(log)
    if timed:
        report(log)
    else:
        parse(log, False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true")
    parser.add_argument("--log", type=Path)
    args = parser.parse_args()
    if args.log:
        report(args.log.read_text())
    else:
        with TemporaryDirectory() as temporary:
            folder = Path(temporary).resolve()
            measure(compile_trial(folder), folder, timed=args.time)
