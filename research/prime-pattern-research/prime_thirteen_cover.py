"""Which observed prime pixels force the original junction's eight residues?"""
from collections import Counter
from math import prod
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_hidden import (
    A, B, AXES, GAP, GRID, HIGH, LOW, PIVOT, QS, build, marked, residues, witness,
)

LINE = {i*GAP for i in range(-7, 6)}
THREE = AXES - {13*A}
MODULI = (2, 3, 5, 17, 19, 23, 29, 31)
PERIOD = prod(MODULI)
HUB = GAP + 6
SMALL = tuple(q for q in QS if q <= 31)


def search(clauses, remaining, chosen=0):
    """Partition by the first selected bit in a shortest uncovered clause."""
    if not clauses:
        yield chosen
        return
    if not remaining or 0 in clauses:
        return
    clauses.sort(key=int.bit_count)
    packed = 0
    count = 0
    for clause in clauses:
        if not clause & packed:
            packed |= clause
            count += 1
    if count > remaining:
        return
    options = clauses[0]
    earlier = 0
    while options:
        bit = options & -options
        rest = [c & ~earlier for c in clauses if not c & bit]
        yield from search(rest, remaining-1, chosen | bit)
        earlier |= bit
        options ^= bit


def minimum(base, pool, moduli, size):
    """Return all sets of size at most the proposed optimum and verify their sizes."""
    positions = sorted(pool)
    needs = [(q, r) for q in moduli for r in residues(base, q) - {PIVOT % q}]
    clauses = {sum(1 << i for i, z in enumerate(positions) if (r+z) % q == 0)
               for q, r in needs}
    solutions = list(search(sorted(clauses), size))
    assert solutions and all(mask.bit_count() == size for mask in solutions)
    assert len(set(solutions)) == len(solutions)
    return [frozenset(z for i, z in enumerate(positions) if mask >> i & 1) for mask in solutions]


def side_counts(side):
    missing = {q: residues(THREE, q) - {PIVOT % q} for q in MODULI}
    print("Alternatives after three 13s", {q: sorted(v) for q, v in missing.items()})
    duties = {q: {z for z in side if -z % q in missing[q]} for q in MODULI}
    assert duties[29] & duties[31] == {HUB}
    assert (PIVOT+HUB, GRID[HUB+GAP]) == (15_173_869, (9, 6))
    assert len(missing[29]) + len(missing[31]) - 1 == 13
    assert duties[23] - (duties[29] | duties[31]) and HUB in duties[23]
    assert {z for z in side if -z % 23 == 2} & (duties[29] | duties[31]) == {HUB}
    for lines, expected in ((THREE, (1008, 6912, 80)), (AXES, (1728, 11232, 120))):
        full = minimum(lines, side, MODULI, 13)
        alternate = minimum(lines, side-{HUB}, MODULI, 15)
        breaks = minimum(lines, side, (19, 31), 4)
        assert (len(full), len(alternate), len(breaks)) == expected
        mandatory = frozenset.intersection(*full)
        assert len(mandatory) == 6 and HUB in mandatory
        assert not frozenset.intersection(*breaks)
        assert all(residues(lines | x, q) == {PIVOT % q} for x in full for q in MODULI)
        print(len(lines), "line marks, counts with/without hub and for 589", expected)
        print("Common side primes", sorted(PIVOT+z for z in mandatory))
    assert 36 * 2 * 5 * 4 - 18 * 2 * 4 * 3 == 1008
    assert all((PIVOT+z) % 589 == 0 for z in (6*GAP, 14*A))


# Each digit gives the weight of one nonzero original-value residue,
# indexed 1 through q-1. Omitted primes 2 and 3 have weight zero.
WEIGHTS = (
    (7, "1000", "0000200000000000", "000000000007000000", "0110100000031110003003",
     "2020267177334000003117770334", "044007766464044740476044306775"),
    (5, "1000", "0004000000100000", "000000010015000000", "0020110000010100000102",
     "2100035225223000010105450435", "214004544333352510553033003454"),
    (2, "0000", "0002200000000000", "000002000002000000", "0020000000120000000002",
     "2000202122220000000002220222", "200002222000020200022000001222"),
)


def lower_bound(numbers):
    """Three integer inequalities rule out all sets of at most 33 sites."""
    x, y = 15_113_803, 445_167_422_888_893
    assert {x, y} <= numbers
    for (limit, *strings), forbidden, required in zip(
            WEIGHTS, (set(), {x}, {x, y}), ({x}, {y}, set()), strict=True):
        weights = {}
        for q, digits in zip(MODULI[2:], strings, strict=True):
            assert len(digits) == q-1
            weights[q] = (0, *map(int, digits))
        total = sum(map(sum, weights.values()))
        loads = {n: sum(w[n % q] for q, w in weights.items()) for n in numbers-forbidden}
        assert max(loads.values()) == limit and all(loads[n] == 0 for n in required)
        assert total > (33-len(required))*limit
        print("Exclude, require, weight, capacity at 33", forbidden, required,
              total, (33-len(required))*limit)


def enumerate_sets(marks):
    positions = sorted(marks)
    with TemporaryDirectory() as directory:
        binary = build(directory, "prime_thirteen_cover")

        def census(order):
            inputs = " ".join(str(PIVOT+z) for z in order)
            output = run([binary], input=inputs, stdout=PIPE, text=True, check=True, timeout=20)
            rows = [frozenset(order[int(i)] for i in line.split())
                    for line in output.stdout.splitlines()]
            assert len(rows) == len(set(rows)) == 5415
            return set(rows)

        hits = census(positions)
        assert hits == census(positions[::-1])
    for sites in hits:
        assert len(sites) == 34 and all(residues(sites, q) == {PIVOT % q} for q in MODULI)
    hidden = {s for s in hits if not (s & LINE)}
    assert len(hidden) == 3 and len(frozenset.intersection(*hidden)) == 30
    assert hidden == set(minimum(set(), marks-LINE, MODULI, 34))
    print("Minimum sets, intersection, union", len(hits), len(frozenset.intersection(*hits)),
          len(frozenset.union(*hits)))
    print("Original line counts", sorted(Counter(len(s & LINE) for s in hits).items()))
    print("All line counts", sorted(Counter(len(s & AXES) for s in hits).items()))
    print("Without original", sorted(len(s & AXES) for s in hidden))
    special, = (s for s in hits if len(s & AXES) == 10)
    assert special in hidden and all(len(s & AXES) >= 10 for s in hits)
    assert sum(13*A in s for s in hits) == 4
    return special, hits


def check_starts(marks, hits):
    # Test the entire exceptional interval even if some marked prime equals q.
    assert min(marks) + LOW == 1
    for pivot in range(LOW, LOW+31):
        possible = {z for z in marks if all((pivot+z) % q or pivot+z == q for q in MODULI)}
        assert any(len(residues(possible, q)) > 1 for q in MODULI)
    for pivot in (PIVOT+PERIOD, PIVOT+2*PERIOD):
        assert all(any((pivot+z) % 7 == 0 for z in s) for s in hits)
    assert PIVOT-PERIOD < LOW <= PIVOT < PIVOT+2*PERIOD <= HIGH < PIVOT+3*PERIOD


def locate(sites):
    # Reconstruct from offsets alone, without inserting the known pivot.
    allowed = {q: residues(sites, q) for q in SMALL}
    pivot, period = witness({q: a for q, a in allowed.items() if len(a) == 1})
    assert (pivot, period) == (PIVOT, 200_360_130)
    candidates = list(range(pivot, HIGH+1, period))
    assert [x for x in candidates if x % 7 in allowed[7]] == [pivot]
    print("Before 7", candidates, "allowed at 7", sorted(allowed[7]))
    print("Hidden-line witness", sorted(pivot+z for z in sites))
    later = pivot + 3*period
    assert all(later % q in allowed[q] for q in SMALL)
    for center in (pivot, later):
        offsets = sites | AXES
        primes = {z for z in offsets if fmpz(center+z).is_prime()}
        assert primes == {z for z in offsets if is_prime(center+z)}
        counts = (len(primes & sites), len(primes & LINE),
                  sum(i*A in primes for i in range(14)), sum(i*B in primes for i in range(13)))
        assert counts == ((34, 13, 14, 13) if center == pivot else (8, 7, 4, 3))
        print("Position, prime clues and lines", center, counts)


def main():
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    distant, nearby = marked()
    side = distant | nearby
    marks = side | AXES
    numbers = {PIVOT+z for z in marks}
    assert len(numbers) == 105 and all(fmpz(n).is_prime() and is_prime(n) for n in numbers)
    side_counts(side)
    lower_bound(numbers)
    special, hits = enumerate_sets(marks)
    check_starts(marks, hits)
    locate(special)


if __name__ == "__main__":
    main()
