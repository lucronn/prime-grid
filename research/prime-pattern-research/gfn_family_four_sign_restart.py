"""Check restarted Euler steps against packed arithmetic and small integer powers."""

import argparse
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_four_sign_host as host
import gfn_family_four_sign_match as match
from gfn_family_four_sign_units import grid, power, unit


SIZES = {32768: (32, 2), 2**21: (12, 1)}
WORD = 0xB163E498F02D57AC
U = prod(host.FIELDS[:5])
V = prod(host.FIELDS[5:])


def verify_bounds():
    match.resident.bounds()
    # Bounds hold for the signed height guard and the matched scalar radices.
    r = 5*1_087_000**8//4
    d = 833_544_587_590**8
    tail = Fraction((1+U)*(r+2)*r*r, d*(d-r))
    assert 2*tail < 1 and 1024*(r+2) < V
    error = Fraction(sum(host.FIELDS[5:]), 2**35)
    assert error < Fraction(1, 5)
    assert Fraction(host.FIELDS[0], max(host.FIELDS[5:])) > Fraction(7, 10)+Fraction(1, 1024)
    assert 6*1_104_000_000*552_000_000+7*552_000_000 < 2**62-1_104_000_000
    print("Witness tail, level error, payload bytes", float(tail), float(error), 28*2**21)


def short_target(row, scalar, resident, digits):
    """Evaluate both endpoints at the radix in the original quadratic order."""
    x, y, k, sign, z = row
    n = len(digits)
    assert n == 64
    if scalar:
        a, b = 4*z**4, 0
        modulus = a**n+1
    else:
        a, b = grid.eighth(x, y)
        generator = power.components(x, y, 2*n)[int(sign == -1)]
        modulus = generator[2]
    assert gcd(1_000_003*U, modulus) == 1
    value = pow(3, WORD, modulus)*pow(1_000_003, -(2**64), modulus) % modulus
    if resident:
        digits = power.shift(digits, 1)
        value = value*U % modulus
    c, d = power.project(digits, [0]*n, a, b)
    u, v = unit(0 if scalar else k)
    restored = c*u+2*d*v, c*v+d*u
    if scalar:
        assert restored[0] % modulus == value and restored[1] == 0
    else:
        assert power.agrees(restored, generator, value)


def report(samples, ticks):
    for n, (steps, trials) in SIZES.items():
        print("Words, steps, trials", n, steps, trials)
        for clock, scale in enumerate((ticks, 10**9)):
            name = "CPU" if clock == 0 else "wall"
            times = {}
            for k, scalar, resident in product(range(3), range(2), range(2)):
                records = [samples[n, k, t, scalar, resident][clock::2] for t in range(trials)]
                plan, entry, draws, core, save, restore, exit_time = (
                    sum(column)/scale for column in zip(*records, strict=True)
                )
                total = entry+draws+core+save+restore+exit_time
                times[k, scalar, resident] = total, core, plan, entry+exit_time, draws, save, restore
            for scalar, family in enumerate(("signed", "scalar")):
                for k in range(3):
                    packed, field = (times[k, scalar, m] for m in (0, 1))
                    print(n, name, family, k, "packed, field, ratio, field core",
                          *(f"{t:.7f}" for t in (packed[0], field[0], field[0]/packed[0], field[1])))
                sums = []
                for path, mode in enumerate(("packed", "field")):
                    rows = [times[k, scalar, path] for k in range(3)]
                    costs = [sum(col) for col in zip(*rows, strict=True)]
                    sums.append(costs[0])
                    print(n, name, family, mode, "total core plan edges draws save restore",
                          *(f"{value:.7f}" for value in costs))
                print(n, name, family, "pooled ratio, saving %", f"{sums[1]/sums[0]:.7f}",
                      f"{100*(1-sums[1]/sums[0]):.5f}")
            for pos, mode in enumerate(("total", "core")):
                price = sum(q*times[k, 0, 1][pos]/times[k, 1, 1][pos]
                            for k, q in enumerate(match.QUOTAS))/sum(match.QUOTAS)
                print(n, name, mode, "signed / scalar, proxy work",
                      f"{price:.7f}", f"{price*sum(match.QUOTAS)/1_540_626:.7f}")


def run(data, binary, check):
    source = Path(__file__).with_suffix(".cpp")
    candidates = [tuple(map(int, line.split())) for line in data.splitlines()[2:]]
    head, *lines = host.invoke(source, binary, data, check)
    tag, ticks = head.split()
    assert tag == "clock"
    short, samples = set(), {}
    for line in lines:
        mode, *values = line.split()
        numbers = list(map(int, values))
        if mode == "short":
            k, scalar, resident, *digits = numbers
            key = k, scalar, resident
            assert key not in short
            short_target(candidates[k], scalar, resident, digits)
            short.add(key)
        else:
            n, steps, k, t, scalar, resident, *times = numbers
            assert mode == "sample" and SIZES[n][0] == steps
            key = n, k, t, scalar, resident
            assert key not in samples and len(times) == 14 and min(times[6:8]) > 0
            samples[key] = times
    assert short == set(product(range(3), range(2), range(2)))
    print("UBSan" if check else "Optimized", "integer endpoints", len(short),
          "short steps", len(short)*64, "damaged checkpoint trials", 6*(7+7*64))
    if check:
        assert not samples
        return
    expected = {(n, k, t, scalar, resident) for n, (_, count) in SIZES.items()
                for k, t, scalar, resident in product(range(3), range(count), range(2), range(2))}
    assert set(samples) == expected
    reverse = int(data.splitlines()[1])
    for n, k, t, scalar, resident in list(samples)[::2]:
        assert resident == (k+scalar+t+reverse) % 2
    print("Verified timed pairs", len(samples)//2)
    report(samples, int(ticks))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    verify_bounds()
    data = match.inputs(args.reverse)
    with TemporaryDirectory() as work:
        binary = Path(work)/"restart"
        run(data, binary, True)
        if not args.check_only:
            run(data, binary, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
