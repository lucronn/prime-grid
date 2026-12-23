"""Independent checks of reflected substitutions on the saved 13-prime line."""

from bisect import bisect_left
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod


CENTER = 15_113_803
STEP = 30_030
ROWS = range(1, 7)
ORIGINAL = tuple(i * STEP for i in ROWS)
LIMIT = STEP // 2 - 1
UNIT = 2_310


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def full_sums(distances):
    values = [CENTER]
    for d in distances:
        values.extend((CENTER - d, CENTER + d))
    return tuple(sum(n**k for n in values) for k in range(1, 6))


def sieve_pairs():
    """Cross out all nontrivial multiples in the entire interval of interest."""
    radius = ORIGINAL[-1] + LIMIT
    start = CENTER - radius
    live = bytearray([1]) * (2 * radius + 1)
    assert start > isqrt(CENTER + radius)
    for divisor in range(2, isqrt(CENTER + radius) + 1):
        first = -start % divisor
        live[first::divisor] = bytes(len(range(first, len(live), divisor)))
    assert live[radius]
    result = {}
    for row in ROWS:
        mid = row * STEP
        result[row] = [d for d in range(mid - LIMIT, mid + LIMIT + 1)
                       if live[radius - d] and live[radius + d]]
        assert mid in result[row]
    return result


def squares(d):
    return (CENTER - d)**2 + (CENTER + d)**2


def partial_sums(rows, choices):
    for values in product(*(choices[row] for row in rows)):
        yield sum(map(squares, values)), values


def replacements(changed, choices):
    """Remove the fixed pairs, alternate rows, then look up all tied sums."""
    target = sum(squares(row * STEP) for row in changed)
    left = changed[::2]
    right = changed[1::2]
    table = sorted(partial_sums(right, choices))
    for subtotal, first in partial_sums(left, choices):
        wanted = target - subtotal
        index = bisect_left(table, (wanted,))
        while index < len(table) and table[index][0] == wanted:
            result = [0] * 6
            for row, d in zip(left + right, first + table[index][1], strict=True):
                result[row - 1] = d - row * STEP
            yield tuple(result)
            index += 1


def check_replacements():
    pairs = sieve_pairs()
    print("Pair counts in full strip", [len(pairs[i]) for i in ROWS])
    original_sums = full_sums(ORIGINAL)
    for k in ROWS:
        # For five and six changes it suffices to cover a known witness.
        # Every smaller radius is included, and ties are kept.
        radius = LIMIT if k <= 4 else 3_000
        choices = {i: [d for d in pairs[i] if 0 < abs(d - i * STEP) <= radius]
                   for i in ROWS}
        matches = [h for changed in combinations(ROWS, k)
                   for h in replacements(changed, choices)]
        print("Changed pairs, radius, matches", k, radius, len(matches))
        if not matches:
            assert radius == LIMIT
            continue
        assert len(matches) == len(set(matches))
        minimum = min(max(map(abs, h)) for h in matches)
        best = sorted(h for h in matches if max(map(abs, h)) == minimum)
        print("Minimum and all minimizers", minimum, best)
        for h in matches:
            assert sum(x != 0 for x in h) == k
            distances = [i * STEP + x for i, x in zip(ROWS, h, strict=True)]
            assert all(prime(CENTER - d) and prime(CENTER + d) for d in distances)
            sums = full_sums(distances)
            assert sums[:3] == original_sums[:3] and sums[3] != original_sums[3]


def check_residues():
    """Check every possible multiset of six squared distance residues."""
    for m in (2, 3, 5, 25, 7, 11, 13):
        residues = sorted({d*d % m for d in range(m)
                           if gcd(CENTER**2 - d*d, m) == 1})
        assert all(d*d % m == 0 for d in ORIGINAL)
        possible = [v for v in combinations_with_replacement(residues, 6)
                    if sum(v) % m == 0 and sum(x*x for x in v) % m == 0]
        print("Modulus and compatible squared residues", m, possible)
        if m in (2, 3, 25, 7, 11):
            assert possible == [(0,) * 6]


def distances(count, second, fourth, cap):
    """Enumerate nondecreasing distances in units of 2,310, allowing repeats."""
    if second == 0:
        assert fourth == 0
        yield (0,) * count
        return
    if count == 2:
        # For a <= b, 2(a^4+b^4) - (a^2+b^2)^2 = (b^2-a^2)^2.
        diff_sq = 2 * fourth - second**2
        diff = isqrt(diff_sq)
        if diff**2 != diff_sq:
            return
        a = isqrt((second - diff) // 2)
        b = isqrt((second + diff) // 2)
        if a*a + b*b == second and a**4 + b**4 == fourth and b <= cap:
            yield a, b
        return
    # The largest remaining square is at least the weighted mean fourth/second.
    low = isqrt((fourth - 1) // second) + 1
    high = min(cap, isqrt(second), isqrt(isqrt(fourth)))
    for largest in range(high, low - 1, -1):
        remaining = second - largest**2
        residual = fourth - largest**4
        # Cauchy gives the left bound, nonnegative cross terms give the right.
        if remaining**2 > (count - 1) * residual or remaining**2 < residual:
            continue
        for smaller in distances(count - 1, remaining, residual, largest):
            yield smaller + (largest,)


def check_fourth():
    original = tuple(d // UNIT for d in ORIGINAL)
    assert tuple(y * UNIT for y in original) == ORIGINAL
    second = sum(y**2 for y in original)
    fourth = sum(y**4 for y in original)
    all_solutions = list(distances(6, second, fourth, isqrt(second)))
    print("Targets and number of solutions", second, fourth, len(all_solutions))
    assert len(set(all_solutions)) == len(all_solutions) == 18
    for v in all_solutions:
        assert min(v) > 0 and len(set(v)) == 6
        assert full_sums(UNIT * y for y in v) == full_sums(ORIGINAL)
    on_rows = [v for v in all_solutions
               if all(abs(UNIT*y - d) <= LIMIT for y, d in zip(v, ORIGINAL, strict=True))]
    print("Solutions fitting the six rows", on_rows)
    assert len(on_rows) == 3
    assert all(prime(CENTER + sign*d) for d in (0, *ORIGINAL) for sign in (-1, 1))

    # Omit primes already on the line. Any prime proper divisor that
    # exposes a false solution must divide the product of its new entries.
    products = {v: prod(CENTER**2 - (UNIT*y)**2 for y in v if y not in original)
                for v in all_solutions if v != original}
    primes = [p for p in range(13, 84) if prime(p)]
    hits = {p: {v for v, value in products.items() if value % p == 0} for p in primes}
    assert set(on_rows) - hits[13] == {original}
    live = set(all_solutions)
    for p in primes:
        before = len(live)
        live -= hits[p]
        if len(live) != before:
            print("Through prime, remaining solutions", p, len(live))
        if p == 79:
            assert live == {original, (6, 31, 37, 52, 65, 78)}
    assert live == {original}
    assert CENTER + 6*UNIT == 83 * 182_261

    # Each prime can reject at most one of these five examples, even
    # when allowed to use a prime larger than 83.
    witness = next(group for group in combinations(products, 5)
                   if all(gcd(products[u], products[v]) == 1
                          for u, v in combinations(group, 2)))
    print("Pairwise coprime products from", witness)
    covers = [group for group in combinations(primes, 5)
              if set().union(*(hits[p] for p in group)) == products.keys()]
    print("All minimum tests through 83", covers)
    assert len(covers) == 4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    check_replacements()
    check_residues()
    check_fourth()
