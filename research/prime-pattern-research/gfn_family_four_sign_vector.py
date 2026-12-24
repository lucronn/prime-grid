"""Compare bounded signed NEON and canonical field arithmetic on the matched inputs."""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_family_four_sign_host import FIELDS, invoke
from gfn_family_four_sign_match import inputs, QUOTAS
from gfn_family_four_sign_restart import verify_bounds


SIZES = {32768: 6, 2**21: 1}


def bounds():
    verify_bounds()
    cap = Fraction(3, 2)
    for q in FIELDS:
        assert 1_050_000_000 <= q <= 1_104_000_000
        assert cap*q < 2**31 and 8*q*q < 2**64
        constant_error = Fraction(1, 2)+cap*abs(Fraction(q, 2**30)-1)
        rotation_error = Fraction(1, 2)+cap*Fraction(q, 2**32)
        assert constant_error < Fraction(545, 1000) and rotation_error < Fraction(887, 1000)
        assert constant_error+rotation_error < cap and 2*constant_error < cap
        assert q > 2*(2**21)
    assert (4097*4098//2+1)*2**32 < 2**64


def report(samples, ticks):
    expected = {(n, k, scalar, trial, fast) for n, count in SIZES.items()
                for k, scalar, trial, fast in product(range(3), range(2), range(count), range(2))}
    assert set(samples) == expected
    for n, count in SIZES.items():
        for clock, divisor in enumerate((ticks, 10**9)):
            name = "CPU" if clock == 0 else "wall"
            costs = {}
            for k, scalar, fast in product(range(3), range(2), range(2)):
                rows = [samples[n, k, scalar, t, fast][clock::2] for t in range(count)]
                setup, entry, square, mixed, restart, end = (sum(c)/divisor for c in zip(*rows, strict=True))
                core = square+mixed
                costs[k, scalar, fast] = (entry+core+restart+end, core, square, mixed,
                                           restart, entry+end, setup)
            for scalar, family in enumerate(("signed", "scalar")):
                totals = []
                for fast in range(2):
                    rows = [costs[k, scalar, fast] for k in range(3)]
                    pooled = tuple(map(sum, zip(*rows, strict=True)))
                    totals.append(pooled)
                    print(n, name, family, fast, "all core squares product snapshot edges setup",
                          *(f"{x:.6f}" for x in pooled))
                print(n, name, family, "saving % all core squares product",
                      *[f"{100*(1-b/a):.5f}" for a, b in zip(*totals, strict=True)][:4])
            for fast in range(2):
                def premium(col):
                    return sum(q*costs[k, 0, fast][col]/costs[k, 1, fast][col]
                               for k, q in enumerate(QUOTAS))/sum(QUOTAS)
                print(n, name, fast, "family prices all, squares",
                      f"{premium(0):.7f}", f"{premium(2):.7f}")


def run(data, binary, check):
    result = invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    assert result[0] == "transforms 440" and result[1].startswith("clock ")
    print("UBSan" if check else "Optimized", "transforms 440, raw controls 72, snapshot faults 810")
    samples = {}
    for row in result[2:]:
        tag, *numbers = row.split()
        n, k, scalar, trial, fast, *times = map(int, numbers)
        key = n, k, scalar, trial, fast
        assert tag == "sample" and key not in samples and len(times) == 12
        samples[key] = times
    if check:
        assert not samples
    else:
        report(samples, int(result[1].split()[1]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable arithmetic checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    bounds()
    data = inputs(args.reverse)
    with TemporaryDirectory() as work:
        binary = Path(work)/"vector"
        run(data, binary, True)
        if not args.check_only:
            run(data, binary, False)
