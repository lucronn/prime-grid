"""Exhaust small-prime obstructions at all 13 rows, then at all 35 marks."""
from itertools import combinations, product
from math import gcd

from structure import primes_through


STEP = 30_030
ROWS = range(1, 14)
PERIOD = 27_720
PRIMES = primes_through(43)[1:]
MARKS = {
    -6: (1, 5, 8, 11, 13),
    -2: (1, 3, 7, 8, 10),
    0: ROWS,
    4: (2, 3, 4, 7, 8, 9, 12),
    6: (1, 9, 11, 12, 13),
}


def allowed_rows(q, n):
    """If N sits at row i, a multiple of q lies in row i - N/D modulo q."""
    if STEP % q == 0:
        return set(ROWS) if n else set()
    shift = (-n * pow(STEP, -1, q)) % q
    return {i for i in ROWS if (i + shift - 1) % q >= 13}


def column():
    for u in (1, 3, 5, 7):
        print("p mod 8, rows clearing 17", u, sorted(allowed_rows(17, pow(2, u, 17) - 1)))
    powers = {q: 1 for q in PRIMES}
    survivors = {i: [] for i in ROWS}
    blockers = set()
    for u in range(1, PERIOD + 1):
        for q in PRIMES:
            powers[q] = 2 * powers[q] % q
        if gcd(u, PERIOD) != 1:
            continue
        available = {}
        hits = set()
        for q in PRIMES:
            n = pow(2, u, q) - 1
            assert n == powers[q] - 1
            available[q] = allowed_rows(q, n)
            hits.update(k for k in range(-12, 13) if (powers[q] - 1 + k * STEP) % q == 0)
        clear = set.intersection(*available.values())
        assert clear == {i for i in ROWS if all(j - i not in hits for j in ROWS)}
        for i in clear:
            survivors[i].append(u)
        for i in range(6, 14):
            blockers.add(frozenset(q for q in PRIMES if i not in available[q]))
    assert all(v == 1 for v in powers.values())
    for i, classes in survivors.items():
        print("Row, classes, first", i, len(classes), min(classes, default=None))
    assert [len(survivors[i]) for i in ROWS] == [48, 24, 36, 18, 24] + [0] * 8
    for count in range(1, len(PRIMES) + 1):
        covers = [qs for qs in combinations(PRIMES, count)
                  if all(not group.isdisjoint(qs) for group in blockers)]
        if covers:
            print("Smallest covers of rows 6 to 13", covers)
            break
    assert covers == [(17, 19, 37)]
    return survivors


def extend(survivors):
    extra = [q for q in primes_through(100_000) if q > 43 and pow(2, PERIOD, q) == 1]
    assert len(extra) == 62
    print("Extra primes", len(extra))
    kept = {}
    for i, classes in survivors.items():
        if not classes:
            continue
        keep = [u for u in classes if all(i in allowed_rows(q, pow(2, u, q) - 1) for q in extra)]
        print("Extended row, classes", i, keep)
        if keep:
            kept[i] = keep
    assert kept == {1: [7087, 22207], 2: [26827], 3: [2363, 13163, 14549, 18203, 19589, 25043],
                    4: [14549, 19589, 22109]}
    print("Distinct classes", len(set().union(*kept.values())))


def row_five():
    # At row 5, 17 forces u = 5 mod 8. With 19 and 37 this becomes 5 mod 72.
    base = [17, 19, 37]
    assert [u for u in range(72) if gcd(u, 72) == 1
            and all(5 in allowed_rows(q, pow(2, u, q) - 1) for q in base)] == [5]
    blocks = {17: (61, 1), 29: (151, -4), 41: (61, 2), 53: (61, 4)}
    assert set(blocks) == {u for u in range(5, 60, 12) if gcd(u, 60) == 1}
    for u, (q, k) in blocks.items():
        assert 5 + k in ROWS and pow(2, 60, q) == 1
        assert (pow(2, u, q) - 1 + k * STEP) % q == 0


def square():
    for vertical, horizontal in product((1, -1), repeat=2):
        offsets = {(i, x): vertical * (i - 7) * STEP + horizontal * x
                   for x, rows in MARKS.items() for i in rows}
        assert len(set(offsets.values())) == 35
        moduli = (2, 3, 5, 17)
        allowed = {q: set(range(q)) - {-z % q for z in offsets.values()} for q in moduli}
        print("Row sign, column sign, center residues", vertical, horizontal, allowed)
        for u in (1, 3, 5, 7):
            n = 2 ** u - 1
            for z in offsets.values():
                compatible = all((n - z) % q in allowed[q] for q in moduli)
                assert compatible == all(gcd(n - z + t, 510) == 1 for t in offsets.values())
                assert not compatible


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    extend(column())
    row_five()
    square()
