"""Check same-z prime transfer by product gcd screens and Pocklington proofs."""

from argparse import ArgumentParser
from array import array
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import perf_counter, process_time

from gfn_family_four_yield_check import CUTS, certify, inventory, screen


P4_SCREEN = "f57552a3b5b82b5e77dedc79f2dc3b52e191c5744be9412eb63d934becb5f2ef"


def compare(rows):
    prime2 = array("Q")
    prime4 = array("Q")
    both = array("Q")
    strata = defaultdict(lambda: [0, 0, 0])
    for z in rows:
        hit2 = certify(z, 2)
        hit4 = certify(z, 4)
        if hit2:
            prime2.append(z)
        if hit4:
            prime4.append(z)
        if hit2 and hit4:
            both.append(z)
        counts = strata[z & -z, z >> 30]
        counts[0] += 1
        counts[1] += hit2
        counts[2] += hit4

    # Conditional on each pair of margins, a prime P2 row has P4 rate b / n.
    expected = sum(Fraction(a*b, n) for n, a, b in strata.values())
    print("Strata and expected P4 primes on P2 prime rows", len(strata), float(expected))
    print("P2 by P4", "P4 prime", "P4 composite")
    print("P2 prime", len(both), len(prime2)-len(both))
    print("P2 composite", len(prime4)-len(both), len(rows)-len(prime2)-len(prime4)+len(both))
    for name, values in (("P2 prime", prime2), ("P4 prime", prime4), ("Both prime", both)):
        print(name, "count and z SHA-256", len(values), sha256(values).hexdigest())


def main(path):
    cpu, wall = process_time(), perf_counter()
    sample = inventory(path)[::8]
    survivors4 = screen(sample, 4)
    if CUTS[-1] != 14 or sha256(survivors4).hexdigest() != P4_SCREEN:
        raise ValueError("Unexpected 14-bit P4 screen")
    joint = screen(survivors4, 2)
    print("Joint survivors count and z SHA-256", len(joint), sha256(joint).hexdigest())
    compare(joint)
    print("Total CPU and wall seconds", process_time()-cpu, perf_counter()-wall)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Public sorted 40-bit check-live.bin")
    main(parser.parse_args().live)
