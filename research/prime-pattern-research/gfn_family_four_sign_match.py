"""Compare the new family to a matching scalar fourth power on the same CPU."""

import argparse
from bisect import bisect_right
from collections import Counter
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import ctx, fmpz

import gfn_family_four_even as even
import gfn_family_four_sign_host as host
import gfn_family_four_sign_resident as resident
from gfn_family_four_sign_recount import direct_norm


QUOTAS = (573944, 767536, 181232)
SIZES = {32768: 6, 2**21: 2}


def targets():
    primes = [q for q in range(2**25+1, 2**38, 2**25) if fmpz(q).is_prime()]
    assert len(primes) == 628
    for k in range(3):
        found = []
        for x, y, weight, both in host.LABELS:
            if not both or k != weight:
                continue
            for index, sign in enumerate((1, -1)):
                if k == 1 and sign == 1:
                    continue
                if all(direct_norm(x, y, q)[index] for q in primes):
                    found.append((x, y, k, sign))
        yield found[0]


def matched(height, left, right, qs):
    choices = []
    ordered = sorted(right)
    for x in left:
        pos = bisect_right(ordered, isqrt(height*height//(2*x*x)))
        for y in ordered[max(0, pos-1):pos+1]:
            z = x*y
            if even.twist.MINIMUM <= z <= even.twist.MAXIMUM:
                choices.append((abs(2*z*z-height*height), z, x, y))
    for error, z, x, y in sorted(choices):
        factors = Counter(p for p in (*left[x], *right[y]) if p % 2)
        if gcd(*factors.values()) != 1:
            continue
        c = 4*z**4
        if all(pow(c, 2**21, q) != q-1 for q in qs):
            print("Old axes, product, digits, relative height error", x, y, z,
                  even.twist.digits(z), f"{error/height**2:.9g}")
            return z
    raise AssertionError("No scalar control")


def inputs(reverse):
    fields = host.inputs().splitlines()[0]
    new = list(targets())
    assert [(x, sign) for x, _, _, sign in reversed(new[1:])] == list(resident.TARGETS)
    left, right = even.axes()
    qs = [q for q in range(2**24+1, 2**38, 2**24) if fmpz(q).is_prime()]
    print("Scalar progression primes", len(qs))
    rows = []
    for x, y, k, sign in new:
        print("Signed case", x, y, k, sign)
        z = matched(abs(x*x-2*y*y), left, right, qs)
        rows.append(f"{x} {y} {k} {sign} {z}\n")
    return f"{fields}\n{int(reverse)}\n"+"".join(rows)


def report(samples, ticks):
    required = {(n, k, trial, arm) for n, count in SIZES.items()
                for k, trial, arm in product(range(3), range(count), range(2))}
    assert set(samples) == required
    quota = sum(QUOTAS)
    assert quota == 1_522_712
    for n, count in SIZES.items():
        ratio = []
        for k in range(3):
            results = []
            for clk, unit in enumerate((ticks, 10**9)):
                times = [sum(samples[n, k, t, path][clk] for t in range(count))/unit for path in (0, 1)]
                results.extend([*times, times[1]/times[0]])
            print(n, "k", k, "scalar, sign, ratio CPU then wall", *(f"{v:.7f}" for v in results))
            ratio.append(results[2::3])
        for clk, name in enumerate(("CPU", "wall")):
            price = sum(quantity*r[clk] for quantity, r in zip(QUOTAS, ratio, strict=True))/quota
            print(n, name, "weighted price, premium %, proxy work ratio, additional yield multiplier",
                  f"{price:.7f}", f"{100*(price-1):.5f}", f"{price*quota/1_540_626:.7f}",
                  f"{price*85/86:.7f}")


def run(binary, data, check):
    head, *rows = host.invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    kind, count, ticks = head.split()
    assert kind == "checks" and int(count) == 9
    print("UBSan" if check else "Optimized", "matched short cases", count)
    if check:
        assert not rows
        return
    samples = {}
    for row in rows:
        kind, *cells = row.split()
        n, k, trial, arm, cpu, wall = map(int, cells)
        key = n, k, trial, arm
        assert kind == "time" and key not in samples and min(cpu, wall) > 0
        samples[key] = cpu, wall
    report(samples, int(ticks))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--reverse", action="store_true")
    args = parser.parse_args()
    ctx.prec = 160
    resident.bounds()
    data = inputs(args.reverse)
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"match"
        run(binary, data, True)
        if not args.check_only:
            run(binary, data, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
