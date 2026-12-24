"""Paired timing of direct screening and recovery on the two published evaluation sets."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns, process_time_ns

import numpy as np

from gfn_family_four_axis import EVALUATION_TWO, split_panels
from gfn_family_four_sign_temporal import direct_screen
from prime_thirteen_four_rank import PROVED, euler


DIGEST = {2: EVALUATION_TWO, 4: PROVED[4]}
OMITTED = {2: 54_624, 4: 27_167}


def run(z, power, arm):
    wall = perf_counter_ns()
    cpu = process_time_ns()
    if arm == "B":
        z = z[direct_screen(z, power)]
    positives = np.fromiter((x for x in memoryview(z) if euler(x, power)), dtype="<u8")
    return positives, len(z), process_time_ns()-cpu, perf_counter_ns()-wall


def trial(z, power, reverse, batches):
    assert np.array_equal(run(z[:2048], power, "A")[0], run(z[:2048], power, "B")[0])
    clocks = np.zeros((batches, 2, 2), dtype=np.int64)
    passed = []
    tests = [0, 0]
    for i, part in enumerate(np.array_split(z, batches)):
        lead = power == 2 if batches == 1 else i in (0, 3, 5, 6)
        order = "AB" if lead != reverse else "BA"
        results = {}
        for arm in order:
            index = "AB".index(arm)
            hits, calls, cpu, wall = run(part, power, arm)
            tests[index] += calls
            clocks[i, index] = cpu, wall
            results[arm] = hits
        assert np.array_equal(results["A"], results["B"])
        passed.append(results["A"])
        print(power, i, order, "A/B CPU and wall ns", clocks[i].tolist(), flush=True)
    total = np.concatenate(passed)
    assert sha256(total).hexdigest() == DIGEST[power]
    assert tests == [len(z), len(z)-OMITTED[power]]
    print("Power, Euler counts, verified positives", power, tests, len(total))
    checks = []
    sections = [clocks] if batches == 1 else [clocks[:4], clocks[4:], clocks]
    for section in sections:
        a, b = section.sum(axis=0)
        print("A, B seconds and savings %", *(a/1e9), *(b/1e9), *(100*(1-b/a)))
        checks.append(np.all(b < a))
    return all(checks)


def main(path, reverse, batches):
    wall, cpu = perf_counter_ns(), process_time_ns()
    panels = split_panels(path)[2]
    print("Common preparation CPU and wall", (process_time_ns()-cpu)/1e9,
          (perf_counter_ns()-wall)/1e9)
    results = [trial(z, n, reverse, batches) for n, z in panels.items()]
    print("Reversed, batches, lower on both clocks throughout", reverse, batches, results)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable output checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--batches", type=int, choices=(1, 8), default=8)
    args = parser.parse_args()
    main(args.live, args.reverse, args.batches)
