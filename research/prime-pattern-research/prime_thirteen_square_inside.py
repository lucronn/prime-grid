"""Minimum starting sets using only the prime cells in each 13 by 13 square."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import isqrt

from prime_thirteen_directions import COLUMNS, FIRST, ROWS, STEP, windows
from prime_thirteen_holdout_check import prime
from structure import primes_through


def internal(rows):
    return {(i+j)//2 for i, j in combinations(rows, 2) if (i+j) % 2 == 0}


def across(columns):
    # Equal row indices are allowed here since the two columns differ.
    return {(i+j)//2 for i in columns.get(-6, ()) for j in columns.get(6, ())
            if (i+j) % 2 == 0}


@cache
def minimum(rows, free):
    """All minimum seed sets for one column, given eventual outside arrivals."""
    required = rows - free - internal(rows)
    options = sorted(rows - free - required)
    for n in range(len(options)+1):
        winners = []
        for extra in combinations(options, n):
            seeds = required.union(extra)
            known = seeds | free
            while known != rows:
                new = (internal(known) & rows) - known
                if not new:
                    break
                known = known | new
            if known == rows:
                winners.append(seeds)
        if winners:
            return winners
    raise AssertionError("Seeding every missing row must suffice")


def by_column(a, d, columns):
    """Separate the minima, then put back the actual cross-column delays.

    Since d > 24, both coordinates must average exactly. All prime cells
    are odd and above 3. Different residues mod 3 would give a multiple
    of 3. Thus different even offsets must differ by 6 or 12. A gap of
    6 gives an odd offset; only -6 and +6 can feed another column, zero.
    The side columns therefore have independent minima. All side inputs
    to the center eventually arrive for every successful choice of sides.
    Giving them to the center for free preserves the minimum and all ties.
    """
    free = frozenset(across(columns))
    choices = {x: minimum(rows, free if x == 0 else frozenset())
               for x, rows in columns.items()}
    if (a, d) == (FIRST, STEP):
        print("Eventual center rows from opposite edges", sorted(free))
        for x, sets in choices.items():
            print("Offset, prime rows, minimum seed rows", x, sorted(columns[x]),
                  [sorted(s) for s in sets])
    winners = {}
    for selection in product(*choices.values()):
        known = dict(zip(choices, selection, strict=True))
        seeds = tuple(sorted(a+r*d+x for x, rows in known.items() for r in rows))
        rounds = 0
        while known != columns:
            updated = {x: rows | (internal(rows) & columns[x]) for x, rows in known.items()}
            updated[0] = updated[0] | across(known)
            assert updated != known
            known = updated
            rounds += 1
        winners[seeds] = rounds
    return winners


def integer_check(values):
    """Independent global enumeration from actual prime values, ignoring the grid."""
    pairs = {m: [(p, 2*m-p) for p in values if p < m and 2*m-p in values]
             for m in values}

    def propagate(seeds):
        known = set(seeds)
        layers = []
        while known != values:
            new = {m for m in values-known
                   if any(p in known and q in known for p, q in pairs[m])}
            if not new:
                break
            layers.append(sorted(new))
            known.update(new)
        return known, layers

    forced = {m for m in values if not pairs[m]}
    reached, _ = propagate(forced)
    # Any other seed already reached from the forced ones is redundant.
    options = sorted(values - reached)
    for n in range(len(options)+1):
        winners = {}
        for extra in combinations(options, n):
            seeds = tuple(sorted(forced.union(extra)))
            found, layers = propagate(seeds)
            if found == values:
                winners[seeds] = layers
        if winners:
            return forced, winners
    raise AssertionError("The full square was unreachable")


def trial(value, divisors):
    for p in divisors:
        if p*p > value:
            break
        if value % p == 0:
            return False
    return True


def main():
    divisors = primes_through(isqrt(536_838_145+6))
    panel = {}
    for a, d in windows():
        assert a-6 > 17 and d > 24 and d % 6 == 0
        columns = {}
        values = set()
        for x in COLUMNS:
            rows = set()
            for r in ROWS:
                value = a+r*d+x
                if prime(value):
                    rows.add(r)
                if trial(value, divisors):
                    values.add(value)
            if rows:
                columns[x] = frozenset(rows)
        assert columns[0] == frozenset(ROWS)
        assert values == {a+r*d+x for x, rows in columns.items() for r in rows}
        winners = by_column(a, d, columns)
        forced, replay = integer_check(values)
        assert winners == {seeds: len(layers) for seeds, layers in replay.items()}
        size, = {len(seeds) for seeds in winners}
        times = Counter(winners.values())
        fastest = min(times)
        panel[a, d] = len(values), size, fastest
        if (a, d) == (FIRST, STEP):
            assert len(values) == 35
            print("Forced primes", sorted(forced))
            print("Minimum seeds, ties, rounds histogram", size, len(winners), sorted(times.items()))
            print("Fastest at minimum, ties", fastest, times[fastest])
            best = min(seeds for seeds, t in winners.items() if t == fastest)
            print("Fastest example, initial primes", best)
            for i, layer in enumerate(replay[best], 1):
                print("Round, new primes", i, layer)
    assert len(panel) == 596
    print("Windows by minimum seeds", sorted(Counter(s for n, s, t in panel.values()).items()))
    print("Windows by fastest rounds at minimum", sorted(Counter(t for n, s, t in panel.values()).items()))
    for label, score in (("Primes generated", lambda n, s: n-s),
                         ("Fraction generated", lambda n, s: Fraction(n-s, n))):
        counts = Counter(score(n, s) for n, s, t in panel.values())
        saved = score(*panel[FIRST, STEP][:2])
        better = sum(c for value, c in counts.items() if value > saved)
        print(label, "saved, equal windows, better windows, maximum, ties at maximum",
              saved, counts[saved], better, max(counts), counts[max(counts)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
