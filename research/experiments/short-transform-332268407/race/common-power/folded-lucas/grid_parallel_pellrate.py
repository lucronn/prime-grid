"""Compare the ternary prime-density model with exact results on 224 reduced rows."""

from dataclasses import dataclass
from math import gcd, log, prod, sqrt
from time import process_time

import gmpy2 as gmp

from grid_strip_holdout import small_primes

PRIMES = tuple(small_primes(65_536))
EARLY = gmp.primorial(4096)
DEEP = gmp.primorial(65_536)
BOOST = prod(p / (p - 1) for p in PRIMES)
SHIFTS = range(64, 960, 4)


@dataclass(frozen=True)
class Cell:
    j: int
    prime: bool
    rate: float


def first_screen(s):
    odd = s // (s & -s)
    power = gmp.mpz(1) << s
    kept = []
    for j in range(1, s // 5 + 1):
        power *= 3
        if gcd(j, odd) == 1 and gmp.gcd(power + 1, EARLY) == 1:
            kept.append((j, power + 1))
    return kept


def classify(s, kept):
    cells = []
    for j, n in kept:
        if gmp.gcd(n, DEEP) != 1:
            continue
        assert n - 1 == (3**j << s) and 3**j < 1 << s
        base = next(p for p in PRIMES if gmp.jacobi(p, n) == -1)
        prime = gmp.powmod(base, (n - 1) // 2, n) == n - 1
        rate = BOOST / (s * log(2) + j * log(3))
        cells.append(Cell(j, prime, rate))
    return cells


def row_probabilities(cells):
    # Independent Bernoulli probabilities for zero, one and two primes.
    zero, one, two = 1.0, 0.0, 0.0
    for cell in cells:
        p = cell.rate
        two = two * (1 - p) + one * p
        one = one * (1 - p) + zero * p
        zero *= 1 - p
    return 1 - zero, one + two


def report(name, shifts, early, rows):
    before = sum(len(early[s]) for s in shifts)
    cells = [cell for s in shifts for cell in rows[s]]
    counts = [sum(cell.prime for cell in rows[s]) for s in shifts]
    positive = sum(k > 0 for k in counts)
    one_two = sum(1 <= k <= 2 for k in counts)
    any_rates, pair_rates = zip(*(row_probabilities(rows[s]) for s in shifts))
    sd = sqrt(sum(p * (1 - p) for p in pair_rates))
    print(
        f"{name} rows={len(shifts)}, survivors={before}/{len(cells)}, "
        f"primes={sum(counts)}/{sum(c.rate for c in cells):.2f}, "
        f"positive={positive}/{sum(any_rates):.2f}, "
        f"one or two={one_two}/{sum(pair_rates):.2f}, SD={sd:.2f}"
    )
    return before, len(cells), sum(counts), positive, one_two


def shapes(rows, shifts):
    cells = [cell for s in shifts for cell in rows[s]]
    quartic = [c for c in cells if c.j % 4 == 0]
    odd = [c for c in cells if c.j % 2]
    prime_j = [c for c in cells if c.j in PRIMES]
    assert len(quartic) + len(odd) == len(cells)
    for name, group in (("quartic", quartic), ("odd", odd), ("prime j", prime_j)):
        print(
            f"s={min(shifts)}..{max(shifts)}, {name}, survivors={len(group)}, "
            f"primes={sum(c.prime for c in group)}/{sum(c.rate for c in group):.2f}"
        )
    return tuple(sum(c.prime for c in group) for group in (quartic, odd, prime_j))


def main():
    start = process_time()
    early = {s: first_screen(s) for s in SHIFTS}
    # max takes the first shift on ties. Choose before the second screen or any prime tests.
    chosen = [max(SHIFTS[i : i + 8], key=lambda s: len(early[s])) for i in range(0, len(SHIFTS), 8)]
    other = [s for s in SHIFTS if s not in chosen]
    prime_u = [s for s in SHIFTS if s // 4 in PRIMES]
    rows = {s: classify(s, early[s]) for s in SHIFTS}
    print("Survivors at 4096/65536, then observed/model counts")
    assert report("All", SHIFTS, early, rows) == (4744, 3650, 165, 120, 112)
    assert report("Chosen", chosen, early, rows) == (755, 568, 28, 16, 13)
    assert report("Other", other, early, rows) == (3989, 3082, 137, 104, 99)
    assert report("Prime u", prime_u, early, rows) == (1004, 775, 41, 28, 24)
    assert shapes(rows, SHIFTS[:112]) == (24, 58, 35)
    assert shapes(rows, SHIFTS[112:]) == (32, 51, 20)
    print("CPU seconds", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
