"""Can a different set of thirteen primes share four sums and three entries?"""

from fractions import Fraction
from itertools import chain
from math import isqrt
from pathlib import Path
from subprocess import PIPE, run
from sys import argv

from prime_thirteen_powers import CENTER, STEP, LINE, PRIMES, lifts, patterns, prime, sums

UNIT = 210
PERIOD = STEP // UNIT
LIMIT = 1011
ORIGINAL = tuple(PERIOD*i for i in range(-6, 7))


def leverage(y):
    t = Fraction(y, PERIOD)
    return Fraction(1, 13) + t*t/182 + (t*t-14)**2/2002


def marginals():
    """Convert the earlier normalized residue test back to offsets in units of 210."""
    assert CENTER-isqrt(182*STEP**2) > max(PRIMES)
    assert leverage(LIMIT) < 1 < leverage(LIMIT+1)
    assert LIMIT**2 > 14*PERIOD**2  # Increasing beyond this point.
    result = []
    for p in PRIMES:
        valid = [r for r in patterns(p, 4) if lifts(r, p)]
        if UNIT % p == 0:
            assert valid == [(0,)*13]
            continue
        multiplier = CENTER*pow(UNIT, -1, p)
        residues = sorted(tuple(sorted(z*multiplier % p for z in r)) for r in valid)
        assert len(residues) == {11: 38, 13: 109}[p]
        result.append(residues)
    return result


def enumerate_sets(executable, minimum, choices, rows, columns, modular_fourth=False):
    header = [minimum, len(choices), len(rows), len(columns)]
    data = " ".join(map(str, chain(header, choices, *rows, *columns)))
    command = [executable]
    if modular_fourth:
        command.append("--remainder")
    output = run(command, input=data, text=True, check=True, stdout=PIPE)
    solutions = []
    for line in output.stdout.splitlines():
        y = tuple(map(int, line.split()))
        assert len(y) == len(set(y)) == 13 and tuple(sorted(y)) == y
        assert set(y) <= set(choices)
        assert len(set(y).intersection(ORIGINAL)) >= minimum
        actual = sums(tuple(CENTER+UNIT*x for x in y), 4)
        target = sums(LINE, 4)
        assert actual[:3] == target[:3]
        if modular_fourth:
            assert (actual[3]-target[3]) % (UNIT**4 * PERIOD**2) == 0
        else:
            assert actual[3] == target[3]
        solutions.append(y)
    assert len(solutions) == len(set(solutions))
    return sorted(solutions)


def main():
    executable = Path(argv[1]).resolve()
    minimum = int(argv[2]) if len(argv) > 2 else 3
    assert 0 <= minimum <= 13
    rows, columns = marginals()
    allowed = [i for i in range(-LIMIT, LIMIT+1) if prime(CENTER+UNIT*i)]
    assert tuple(i for i in allowed if i % PERIOD == 0) == ORIGINAL
    print("Prime positions and occupied residue classes", len(allowed),
          len({x % PERIOD for x in allowed}), flush=True)

    # Restore the two composites from the known six-entry, five-power exchange.
    inserted = {3*PERIOD+11*i for i in (-37, -31, -6, 6, 31, 37)}
    planted = tuple(sorted(inserted | (set(ORIGINAL)-{i*PERIOD for i in (0, 1, 2, 4, 5, 6)})))
    assert inserted-set(allowed) == {22, 770}
    assert sums(planted) == sums(ORIGINAL)
    print("Control admitting two composites", flush=True)
    controls = enumerate_sets(executable, 7, sorted(set(allowed) | inserted), rows, columns)
    assert ORIGINAL in controls and planted in controls
    print("Control results", controls, flush=True)

    print("Prime-only search", flush=True)
    if len(argv) == 4:
        # Compare the full relaxed census with the independent split by residue.
        solutions = enumerate_sets(executable, minimum, allowed, rows, columns, modular_fourth=True)
        assert ORIGINAL in solutions
        expected = []
        for y in solutions:
            if y != ORIGINAL:
                delta = sums(y, 4)[3]-sums(ORIGINAL, 4)[3]
                assert delta and delta % PERIOD**2 == 0
                expected.append((delta//PERIOD**2, *y))
        records = [tuple(map(int, line.split())) for line in Path(argv[3]).read_text().splitlines()]
        assert sorted(expected) == sorted(records)
        print("Matching nonoriginal records", len(expected))
        return
    solutions = enumerate_sets(executable, minimum, allowed, rows, columns)
    assert ORIGINAL in solutions
    for y in solutions:
        print("Kept", len(set(y).intersection(ORIGINAL)), "offsets", y)
        assert all(prime(CENTER+UNIT*i) for i in y)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
