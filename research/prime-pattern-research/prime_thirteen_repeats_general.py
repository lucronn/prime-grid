"""Try the separation property outside the original 35-prime square."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product

from flint import fmpz

from prime_thirteen_compatibility import STEP, residues
from prime_thirteen_directions import FIRST, windows
from prime_thirteen_repeats import LINE
from prime_thirteen_repeats_sides import AXES, center_collisions
from structure import primes_through


WIDTH = range(-6, 7)
SIDES = [-6, -4, -2, 2, 4, 6]
FIVE = ((-6, -2), (0, 4), (1, 4), (2, 4), (2, 6))


def classify(step, sides, details=False):
    """Find a collision or certify disjointness at all integer frame differences."""
    primes = primes_through(2 * (13 + len(sides)))
    line = {r * step for r in WIDTH}
    shapes = [line | {u * r * step + v * x for r, x in sides} for u, v in AXES]
    feasible = [{p: residues(shape, p) for p in primes} for shape in shapes]
    assert all(feasible[0].values())
    gaps = [r * step + x for r in range(-12, 13) for x in range(-12, 13)]
    # Both signs are included so unordered orientation pairs suffice.
    for i, j in combinations_with_replacement(range(4), 2):
        if not all(feasible[i].values()) or not all(feasible[j].values()):
            continue
        candidates = gaps if i != j else gaps[len(gaps)//2 + 1:]
        for p in primes:
            a, b = feasible[i][p], feasible[j][p]
            if len(a) + len(b) > p:
                continue
            differences = {(y - x) % p for x in a for y in b}
            candidates = [d for d in candidates if d % p in differences]
            if not candidates:
                break
        if candidates:
            d = min(candidates, key=abs)
            union = shapes[i] | {d + z for z in shapes[j]}
            assert all(len({z % p for z in union}) < p for p in primes)
            if details:
                print("Collision", AXES[i], AXES[j], d)
            return "fixed clash" if (i, j) == (0, 0) else "axes clash"
    return "disjoint"


def census():
    classes = Counter()
    for first, step in windows():
        middle = first + 6 * step
        sides = [(r, x) for r in WIDTH for x in SIDES if fmpz(middle + r * step + x).is_prime()]
        assert first > 2 * (len(sides) + 13) + 6
        assert all(fmpz(middle + r * step).is_prime() for r in WIDTH)
        result = classify(step, sides)
        classes[result] += 1
        if result != "fixed clash":
            print("Census", first, step, len(sides), result)
        if result == "disjoint":
            for start in range(2, 77):
                assert not all(fmpz(start + i * step).is_prime() for i in range(13))
            if first != FIRST:
                for k in range(len(sides), -1, -1):
                    wins = [s for s in combinations(sides, k) if classify(step, s) == "disjoint"]
                    if not wins:
                        break
                    print("Sufficient", first, k, len(wins), wins[0])
    assert sum(classes.values()) == 596
    print("Census totals", classes)


def arbitrary():
    # Only the gaps passing the line itself can survive. Discard zero
    # when comparing two translations in a fixed orientation.
    gaps = [d for d, _ in center_collisions() if d]
    primes = primes_through(36)  # 2 × (13 centers + at most 5 side marks).
    choices = {p: residues(LINE, p) for p in primes}

    @cache
    def fixed_gaps(p, excluded):
        allowed = [x for x in choices[p] if not (excluded >> x) & 1]
        if not allowed:
            return None
        differences = {(b - a) % p for a in allowed for b in allowed}
        return sum(1 << i for i, d in enumerate(gaps) if d % p in differences)

    def valid_columns(columns):
        possible = (1 << len(gaps)) - 1
        for p in primes:
            if p > 13:
                break
            mask = sum(1 << r for r in {-x % p for x in columns})
            surviving = fixed_gaps(p, mask)
            if surviving is None:
                return None
            possible &= surviving
        return possible

    def test(rows, possible):
        # At primes above 13, each side mark can exclude one previously
        # available initial residue. Equal exclusions give the same test.
        for p in (17, 19, 23, 29, 31):
            mask = 0
            for r, x in rows:
                mask |= 1 << (-(r * STEP + x) % p)
            if not possible and p > len(rows) + 13:
                break
            surviving = fixed_gaps(p, mask & open_bits[p])
            if surviving is None:
                return False
            possible &= surviving
        return not possible

    open_bits = {p: sum(1 << r for r in choices[p]) for p in primes}
    for k in range(6):
        fixed, reversible = [], []
        for columns in combinations_with_replacement(SIDES, k):
            possible = valid_columns(columns)
            if possible is None:
                continue
            counts = Counter(columns)
            runs = [combinations(WIDTH, n) for n in counts.values()]
            for columns_rows in product(*runs):
                rows = tuple(zip((r for part in columns_rows for r in part), columns, strict=True))
                if test(rows, possible):
                    fixed.append(rows)
                    if classify(STEP, rows) == "disjoint":
                        reversible.append(rows)
        print("Size", k, "fixed", len(fixed), fixed[:1], "reversible", len(reversible), reversible[:1])
        if reversible:
            for marks in reversible:
                flipped = LINE | {r * STEP - x for r, x in marks}
                print("Quartet", sorted((r + 7, x) for r, x in marks), "flip blocked by",
                      [p for p in primes if not residues(flipped, p)])
            return
    raise AssertionError("The original five must work")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    assert classify(STEP, FIVE) == "disjoint"
    for point in FIVE:
        print("Remove", point)
        assert classify(STEP, [z for z in FIVE if z != point], details=True) != "disjoint"
    census()
    arbitrary()
