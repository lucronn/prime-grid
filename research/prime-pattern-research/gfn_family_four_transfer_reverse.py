"""Retest the reduced joint-prime deficit in disjoint intervals above the grid."""

from time import process_time

import numpy as np

from gfn_family_four_transfer import compare, deeper_four, digest, member
from gfn_family_four_twist import MAXIMUM, MINIMUM
from gfn_family_four_yield import labels, screen


def intervals():
    blocks = np.arange(600, 664, dtype="<u8") << 30
    z = (blocks[:, None]+np.arange(1 << 16, dtype="<u8")).ravel()
    assert z[0] > MAXIMUM and z[-1] < 2*MINIMUM
    return z[(z % 3 != 0) & (z % 128 != 0)]


def run():
    start = process_time()
    z = intervals()
    joint = screen(screen(z, 2)[14], 4)[14]
    print("External rows, survivors, joint digest, CPU", len(z), len(joint),
          digest(joint), process_time()-start)
    start = process_time()
    pilot = member(joint, labels(joint, 2))
    print("Pilot proof CPU", process_time()-start)
    start = process_time()
    direct = deeper_four(joint)
    print("Direct 14 to 16 CPU", process_time()-start)
    start = process_time()
    outcome = member(joint, labels(joint, 4))
    print("Fourth power proof CPU", process_time()-start)
    compare(joint, pilot, outcome, direct, 20261223812, deficit=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    run()
