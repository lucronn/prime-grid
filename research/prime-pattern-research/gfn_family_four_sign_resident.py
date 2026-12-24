"""Matched CPU replay of the sign square with persistent field images."""

import argparse
from fractions import Fraction
from itertools import product
from math import ceil, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_four_sign_chain as chain
import gfn_family_four_sign_host as host
import gfn_family_four_sign_units as units


SIZES = (4096, 32768)
PHYSICAL = 1 << 21
CASES = [(x, sign) for x, _, k, paired in host.LABELS if k and paired for sign in (1, -1)]
TARGETS = ((922270, 1), (916592, -1))


def bounds():
    m = 2**18
    prime_bound = 1_104_000_000
    assert all(10**9 < q < prime_bound and (q-1) % (2*m) == 0 for q in host.FIELDS)
    v = prod(host.FIELDS[5:])
    radius = 2*units.HIGH**8
    reciprocal = Fraction(radius, host.grid.H_MIN**8)
    size = Fraction(995, 1000)+Fraction(5*(radius+1), v)
    assert size*m+3 < m
    correction = 3*v*reciprocal
    residual = correction*reciprocal/(1-reciprocal)
    error = 3*Fraction(2*m+sum(host.FIELDS[5:]), 2**54)
    assert error+residual < Fraction(1, 2**19)
    assert correction+2 < 2**27
    head = ceil(correction*2**52/m)
    column = ceil(correction*2**52/(m*min(host.FIELDS[5:])))
    assert head < 2**63 and column < 2**31
    half = prime_bound//2
    assert 6*half*column < 2**63
    assert 3*(m*head+6*half*column)+2**52 < 2**127
    assert 8*prime_bound**2 < 2**64 and 3*half < 2**31
    # Signed dot products use the same nonnegative 62-bit bias per field.
    emission = 6*half**2+half*(m+3*2**27)+2**27
    assert max(5*half**2, 3*half**2+3*half, emission) < 2**62-prime_bound
    print("Bounds for |d|/V, level, error, tail, |h|", float(size), float(size*m+3),
          float(error), float(residual), float(correction+2))
    print("Head, residue coefficient, emission bounds", head, column, emission)


def report(samples, ticks):
    keys = set(product(SIZES, CASES, range(6), range(2)))
    keys.update(product((PHYSICAL,), TARGETS, (0,), range(2)))
    assert keys == set(samples)
    print("Timing rows", len(samples))
    for n in SIZES:
        print("Rotated / packed, core CPU, total CPU, core wall, total wall")
        for cases in [[case] for case in CASES]+[CASES]:
            pairs = [[samples[n, case, trial, arm] for arm in (0, 1)]
                     for case in cases for trial in range(6)]
            totals = [[sum(pair[arm][i] for pair in pairs) for i in range(4)] for arm in (0, 1)]
            ratios = [b/a for a, b in zip(*totals, strict=True)]
            print(n, cases[0] if len(cases) == 1 else "pooled", *(f"{r:.7f}" for r in ratios))
            if len(cases) > 1:
                print("Wins", *(sum(b[i] < a[i] for a, b in pairs) for i in range(4)))
                print("CPU seconds packed, rotated", *(row[0]/ticks for row in totals))
    for case in TARGETS:
        a, b = (samples[PHYSICAL, case, 0, arm] for arm in (0, 1))
        for pos, name, divisor in ((0, "CPU", ticks), (2, "wall", 10**9)):
            delta = a[pos]-b[pos]
            boundary = b[pos+1]-b[pos]
            count = 2*boundary//delta+1 if delta > 0 else "never"
            print("Target", case, name, "packed, rotated, with boundaries, core and total ratio, steps",
                  *(f"{x/divisor:.7f}" for x in (a[pos], b[pos], b[pos+1])),
                  f"{b[pos]/a[pos]:.7f}", f"{b[pos+1]/a[pos]:.7f}", count)


def run(binary, data, check, reverse):
    header, *rows = host.invoke(Path(__file__).with_suffix(".cpp"), binary, data, check)
    name, short, tick_text = header.split()
    assert name == "short" and short == "96"
    ticks = int(tick_text)
    print("UBSan" if check else "Optimized", "verified short steps", short)
    if check:
        assert not rows
        return
    samples = {}
    order = []
    for row in rows:
        kind, *values = row.split()
        n, x, sign, trial, arm, sc, sw, ec, ew, cc, cw, xc, xw = map(int, values)
        key = n, (x, sign), trial, arm
        assert kind == "sample" and key not in samples and min(cc, cw) > 0
        if arm == 0:
            assert ec == ew == xc == xw == 0
        samples[key] = cc, cc+ec+xc, cw, cw+ew+xw
        if n == PHYSICAL:
            order.append((x, arm))
            print("Visit", x, sign, arm, "setup, entry, core, exit CPU then wall seconds",
                  *(f"{v/ticks:.7f}" for v in (sc, ec, cc, xc)),
                  *(f"{v/1e9:.7f}" for v in (sw, ew, cw, xw)))
    assert order == [(x, arm ^ index ^ reverse) for index, (x, _) in enumerate(TARGETS)
                     for arm in (0, 1)]
    report(samples, ticks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--reverse", action="store_true", help="Reverse both physical comparisons")
    args = parser.parse_args()
    bounds()
    fields, labels = host.inputs().split("\n", 1)
    assert tuple(chain.choose(second) for second in (False, True)) == TARGETS
    data = f"{fields}\n{int(args.reverse)}\n{labels}"
    with TemporaryDirectory() as directory:
        binary = Path(directory)/"resident"
        run(binary, data, True, args.reverse)
        if not args.check_only:
            run(binary, data, False, args.reverse)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks must be enabled")
    main()
