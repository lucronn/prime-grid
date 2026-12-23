"""Time the last weighted comparison of six spans on identical GMP inputs."""

from collections import defaultdict
from random import Random
from time import process_time_ns

import gmpy2 as mp

from gfn_discovery_pair_check import scan as two
from gfn_discovery_pair_transfer import sample
from gfn_discovery_triple_scan import scan as three


def run(exponent, rng):
    modulus = mp.mpz(12)**exponent+1
    totals = defaultdict(int)
    print("Ring exponent and bits", exponent, modulus.bit_length())
    for case in range(-1, 8):
        seed = mp.mpz(rng.randrange(int(modulus)))
        records = []
        for _ in range(6):
            row = sample(seed, modulus, rng)
            records.append(row)
            seed = row.end
        first = 2+case%2
        times = {}
        for width in (first, 5-first):
            scan = two if width == 2 else three
            start = process_time_ns()
            for i in range(0, 6, width):
                segment = records[i:i+width]
                assert scan(*segment, modulus)[0] == segment[-1].end
            times[width] = process_time_ns()-start
            if case >= 0:
                totals[first, width] += times[width]
        if case >= 0:
            print("Case, first width, CPU ms", case+1, first,
                  round(times[2]/1e6, 4), round(times[3]/1e6, 4))
    for order in (2, 3):
        old, new = totals[order, 2], totals[order, 3]
        print("First, CPU ms and ratio", order, round(old/1e6, 4),
              round(new/1e6, 4), round(old/new, 6))
    old = totals[2, 2]+totals[3, 2]
    new = totals[2, 3]+totals[3, 3]
    print("Total CPU ms, ratio and percent saved",
          round(old/1e6, 4), round(new/1e6, 4), round(old/new, 6), round(100*(1-new/old), 6))
    return all(0 < totals[i, 3] < totals[i, 2] for i in (2, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable endpoint checks")
    stream = Random(20261222982)
    passed = [run(exponent, stream) for exponent in (2048, 4096)]
    if not all(passed):
        raise SystemExit("At least one order or size did not save CPU time")
