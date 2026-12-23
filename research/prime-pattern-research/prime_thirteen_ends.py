"""Find actual side primes that force both ends of a thirteen-prime line."""

from collections import Counter
from itertools import product
from math import isqrt

from flint import fmpz

from prime_thirteen_directions import FIRST, ROWS, STEP, windows
from prime_thirteen_five import ENDS, forced
from prime_thirteen_holdout_check import prime
from structure import primes_through


def side_marks(a, d, offsets):
    return [(r, x) for r, x in product(ROWS, offsets) if x and prime(a+r*d+x)]


def choices(d, side, p, end):
    """Separate the residue classes still needed to leave only the desired hole."""
    groups = {j: [] for j in sorted(set(range(13, p)) - {end % p})}
    inv = pow(d, -1, p)
    for r, x in side:
        row = (r + x*inv) % p
        assert row != end % p
        if row in groups:
            groups[row].append((r, x))
    return groups


def certificates(d, side, end19):
    by19 = choices(d, side, 19, end19)
    by17 = choices(d, side, 17, 12-end19)
    if not all(by17.values()) or not all(by19.values()):
        return
    for shape in product(*by19.values()):
        if all(set(shape).intersection(group) for group in by17.values()):
            yield tuple(sorted(shape))


def check_marked(a, d, shape):
    """Check the translation argument including small values of the first center."""
    occupied = {r*d for r in ROWS} | {r*d+x for r, x in shape}
    before, after = forced(occupied, d)
    assert before and after
    for v in occupied:
        n = a+v
        assert fmpz(n).is_prime() and all(n % p for p in primes_through(isqrt(n)))
    # If an original mark could itself equal a forcing prime, or if the
    # preceding term could equal its divisor, test the translation directly.
    cutoff = max(before+after)
    exceptional = set(range(1, cutoff-min(occupied)+1))
    exceptional.update(d+p for p in before)
    for first in exceptional:
        if all(fmpz(first+v).is_prime() for v in occupied):
            assert all(not fmpz(first+r*d).is_prime() for r in ENDS)
    print("First, step, end divisors, one-based rows and offsets", a, d, before, after,
          [(r+1, x) for r, x in shape])
    print("Side primes", [a+r*d+x for r, x in shape])


def five_real():
    candidates = []
    for a, d in windows():
        for end19, end17 in (ENDS, ENDS[::-1]):
            if (a+end19*d) % 19 == 0 and (a+end17*d) % 17 == 0:
                candidates.append((a, d, end19))
    assert len(candidates) == 38
    print("Windows permitting five", len(candidates))
    found = {}
    for mode, bound in (("radius", 120), ("stride", 60)):
        for scale in range(1, bound+1):
            offsets = range(-scale, scale+1) if mode == "radius" else range(-6*scale, 6*scale+1, scale)
            ties = []
            for a, d, end19 in candidates:
                side = side_marks(a, d, offsets)
                for shape in certificates(d, side, end19):
                    ties.append((a, d, shape))
            if ties:
                print(mode, scale, "ties", len(ties), "windows", len({(a,d) for a,d,s in ties}))
                assert len(set(ties)) == len(ties)
                for case in ties:
                    check_marked(*case)
                found[mode] = (scale, ties)
                break
        else:
            print("No match", mode, bound)
    assert found == {
        "radius": (16, [(273_058_243, 17_777_760,
                         ((1,-6), (1,16), (2,-6), (3,-12), (4,-12)))]),
        "stride": (6, [(85_396_879, 28_258_230,
                        ((3,-30), (4,-30), (4,12), (5,-30), (6,-12)))])
    }
    return found


EXTRAS = ((0, -20), (1, -20), (7, 24), (12, -14))


def residue_set(side, p):
    assert (2*STEP - 1) % p == 0
    return set(ROWS) | {(r + 2*x) % p for r, x in side}


def saved():
    before, after = FIRST-STEP, FIRST+13*STEP
    assert before == 29*513_917 and after == 19*31*26_017
    assert all(prime(p) for p in (513_917, 31, 26_017))
    assert 2*STEP - 1 == 19*29*109
    center = {r*STEP for r in ROWS}

    def ends(side):
        return forced(center | {r*STEP+x for r, x in side}, STEP)

    side = set(side_marks(FIRST, STEP, range(-24, 25)))
    original = {cell for cell in side if abs(cell[1]) <= 6}
    assert len(side) == 45 and len(original) == 22
    assert set(range(29))-residue_set(original, 29) == {13, 18, 26, 28}
    assert set(range(19))-residue_set(original, 19) == {13, 18}
    assert set(EXTRAS) <= side and ends(original | set(EXTRAS)) == ((29,), (19,))
    for radius in range(6, 25):
        subset = {cell for cell in side if abs(cell[1]) <= radius}
        expected = ((29,) if radius >= 24 else (), (19,) if radius >= 18 else ())
        assert ends(subset) == expected
    necessary = {cell for cell in side if not all(ends(side-{cell}))}
    print("Indispensable in the whole frame", sorted(necessary))
    assert necessary == {(12,-14), (6,4), (0,-20), (11,6), (7,24)}

    # Keep one mark projecting to each still required row at 29.
    groups = choices(STEP, side, 29, -1)
    covers = []
    total = 0
    for shape in product(*groups.values()):
        total += 1
        if len(residue_set(shape, 19)) == 18:
            covers.append(set(shape))
    assert total == 7776 and len(covers) == 2160
    assert set.intersection(*covers) == necessary | {(1,-20)}
    histogram = Counter(len(g - original) for g in covers)
    print("Cover 29, both, by extra marks", total, len(covers), sorted(histogram.items()))
    assert min(histogram) == 4 and histogram[4] == 4
    lean = [g for g in covers if len(g - original) == 4]
    assert all(g - original == set(EXTRAS) for g in lean)
    assert all({(6,4), (7,4), (8,4), (8,6)} <= g for g in lean)
    check_marked(FIRST, STEP, min(sorted(g) for g in lean))

    # With all original marks retained, three new sites must fill three
    # distinct gaps at 29. One must simultaneously fill row 18 at 19.
    helpful = {(r,x) for r,x in side_marks(FIRST, STEP, range(-126,127))
               if (r+2*x) % 29 in (13,18,26) and (r+2*x) % 19 == 18}
    assert helpful == {(4,-126)}
    triple = {(4,-126), (0,-20), (7,24)}
    assert ends(original | triple) == ((29,), (19,))
    check_marked(FIRST, STEP, sorted(original | triple))
    # The complete center line alone excludes every exceptional small
    # start for these frames, including a preceding prime equal to 29.
    for a in [*primes_through(126+29), STEP+29]:
        assert any(not fmpz(a+r*STEP).is_prime() for r in ROWS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    five_real()
    saved()
