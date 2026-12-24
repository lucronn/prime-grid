"""Time six exact square schedules on matched signed and scalar inputs."""

import argparse
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_four_sign_single_center as center
from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_match import inputs
from gfn_family_four_sign_vector import bounds, SIZES


ARMS = ("Base", "Fold", "Wrap", "Fold+wrap", "Center", "All")
FOLDED = {1, 3, 5}


def check_tables():
    bounds()
    assert tuple(sorted(FIELDS)) == center.FIELDS
    for q in FIELDS:
        center.check_uniform(q)
        assert 8*(q-1)**2+7*(q-1) < 2**64
        for n in (64, 128, 256, *SIZES):
            m = n//8
            slopes = center.slopes(q, m)
            for depth in (0, min(8, n.bit_length()-6)):
                center.tree(q, m, slopes, depth)


def table_bytes(n):
    m = n//8
    stop = min(4 << 8, m)
    # Five fields, two full row tables, one root per pair and one correction per terminal.
    return 5*(2*stop*64+8*(m//2+m))


def report(samples, ticks):
    expected = {(n, k, scalar, trial, arm) for n, count in SIZES.items()
                for k, scalar, trial, arm in product(range(3), range(2), range(count), range(6))}
    assert set(samples) == expected
    print("Matched endpoint sets, timing rows", len(samples)//6, len(samples))
    print("Seconds for setup, added plan, draws, projection, squares, decode")
    for n, count in SIZES.items():
        print("Length, bytes, squares per family per arm", n, table_bytes(n), 9*count)
        for clock, divisor in enumerate((ticks, 10**9)):
            name = ("CPU", "wall")[clock]
            pooled = [0.0]*6
            for scalar, family in enumerate(("signed", "scalar")):
                totals = []
                for arm, method in enumerate(ARMS):
                    rows = [samples[n, k, scalar, trial, arm][clock::2]
                            for k, trial in product(range(3), range(count))]
                    costs = tuple(sum(col)/divisor for col in zip(*rows, strict=True))
                    totals.append(costs)
                    pooled[arm] += costs[4]
                    print(n, name, family, method, *(f"{x:.6f}" for x in costs))
                for reference, arm in ((0, 1), (0, 5), (4, 5)):
                    gain = totals[reference][4]-totals[arm][4]
                    crossover = 3*totals[arm][1]/gain if gain > 0 else float("inf")
                    print(n, name, family, ARMS[reference], "to", ARMS[arm], "saving %, crossover",
                          f"{100*gain/totals[reference][4]:.4f}", f"{crossover:.4f}")
            print(n, name, "pooled", *(f"{x:.6f}" for x in pooled))


def run(data, binary, check):
    head, *rows, controls = invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    assert head.startswith("clock ") and controls == "checks 486 225 90 810"
    print("UBSan" if check else "Optimized", controls)
    if check:
        assert not rows
        return
    samples = {}
    for row in rows:
        tag, *numbers = row.split()
        n, k, scalar, trial, arm, size, *times = map(int, numbers)
        key = n, k, scalar, trial, arm
        assert tag == "sample" and key not in samples and len(times) == 12
        assert size == (table_bytes(n) if arm in FOLDED else 0)
        assert min(times) >= 0 and min(times[8:10]) > 0
        samples[key] = times
    report(samples, int(head.split()[1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    check_tables()
    data = inputs(args.reverse)
    with TemporaryDirectory() as work:
        binary = Path(work)/"fused"
        run(data, binary, True)
        if not args.check_only:
            run(data, binary, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable arithmetic checks")
    main()
