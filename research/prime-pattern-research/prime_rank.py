"""Check finite prime, divisor and sieve minors across binary cuts."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt

from cf_sieve import prime_quotients, primorial_bits
from eta import divisor_series
from overlap_check import factor
from smooth import row_rank
from structure import primes_through


def natural_bounds():
    counts, sums = prime_quotients(26)
    primorial_bits(counts, sums)
    simple = counts[2**26] - 2
    squared = counts[2**25] - 2
    assert (simple, squared) == (3_957_807, 2_063_687)
    assert 2 * 25 * squared < 104_000_000
    assert 330_000_000 * 694 + 4_000 < 2**28 * 1000
    print("natural minor exponents", simple - 30, squared - 31)
    assert 1022**300 < 2**10 * 1000**300
    assert 3 * 1001**150 < 4 * 1000**150
    assert 150 - 2*27 - 10 - 1 - 1 == 84


def progression(size):
    """Strike multiples of p at or above p² in 24i+7."""
    flags = bytearray([1]) * size
    for p in primes_through(isqrt(24 * size))[2:]:
        start = (p*p - 7 + 23) // 24
        first = start + (-7 * pow(24, -1, p) - start) % p
        if first < size:
            flags[first::p] = bytes(1 + (size - 1 - first) // p)
    return flags


def cuts(m):
    count = (m - 1) // 2
    if m <= 12:
        yield from combinations(range(m - 1), count)
    else:
        yield tuple(range(count))
        if m == 14:
            yield tuple(range(1, m - 1, 2))


def offsets(bits):
    values = [0]
    for j in bits:
        values += [value + (1 << j) for value in values]
    return values


def signature(r, c, square):
    """Pack each unordered pair and keep its orientation separately."""
    group = orientation = 0
    for p in (5, 7):
        modulus = p*p if square else p
        a = (24*r + 7) % modulus
        b = (-24*c + (p if square else 0)) % modulus
        assert (a - b) % p
        group = (group * modulus + min(a, b)) * modulus + max(a, b)
        orientation = 2 * orientation + (a > b)
    if square:
        group = 2 * group + (orientation.bit_count() % 2)
    return group, orientation


def check_crosses(groups, square, flags):
    counts = Counter()
    for cells in groups.values():
        counts[len(cells)] += 1
        for (left, (r, c)), (right, (u, v)) in combinations(cells.items(), 2):
            assert r != u and c != v
            differing = left ^ right
            if square:
                assert differing == 3
            for i in (r + v, u + c):
                assert not flags[i]
                for bit, p in enumerate((7, 5)):
                    if differing >> bit & 1:
                        n = 24*i + 7
                        assert n % (p*p if square else p) == (p if square else 0)
    return counts


def forbidden_crosses(size, prime, ordinary):
    """Mark p times a square via separate integer factorizations."""
    primes = primes_through(isqrt(24 * size))
    forbidden = {}
    for i in range(size // 2, size):
        n = 24*i + 7
        factors = factor(n, primes)
        assert prime[i] == (factors == [(n, 1)])
        odd = [p for p, exponent in factors if exponent % 2]
        if len(odd) == 1:
            forbidden[i] = odd[0]
        assert not ordinary[i] or i in forbidden
    return forbidden


def global_check(groups, rows, cols, forbidden, ranks):
    """Count ordered obstructions on the whole rectangle, including loops."""
    counts = Counter()
    partners = defaultdict(set)
    for cells in groups.values():
        for (left, r, c), (right, u, v) in product(cells, repeat=2):
            x = r + v
            if x not in forbidden:
                continue
            d = (1, 7, 5, 35)[left ^ right]
            assert (24*x + 7) % d == (24*(u + c) + 7) % d == 0
            exceptional = forbidden[x] in (5, 7)
            assert exceptional or (24*x + 7) % (d*d) == 0
            counts[d, exceptional] += 1
            partners[x, d].add((u % 35, c % 35))
    assert all(len(sigs) <= d for (x, d), sigs in partners.items())
    row_cap = max(Counter(i % 35 for i in rows).values())
    col_cap = max(Counter(i % 35 for i in cols).values())
    exceptions = sum(p in (5, 7) for p in forbidden.values())
    for d in (1, 5, 7, 35):
        cap = len(rows)*len(cols) // (d*d) + 1 + exceptions
        assert counts[d, True] + counts[d, False] <= cap * d * row_cap * col_cap
    vertices = sum(map(len, groups.values()))
    assert vertices**2 <= min(ranks) * 2 * counts.total() * len(groups)
    return counts


def check_cut(m, bits, prime, ordinary, mask, forbidden):
    rows = offsets(bits)
    cols = offsets(j for j in range(m - 1) if j not in bits)
    top = 1 << (m - 1)
    matrices = ([], [], [])
    groups = ({}, {})
    all_cells = defaultdict(list)
    for r in rows:
        words = [0, 0, 0]
        for j, col in enumerate(cols):
            c = col + top
            i = r + c
            words[0] |= prime[i] << j
            words[1] |= ordinary[i] << j
            words[2] |= (ordinary[i] & mask[i]) << j
            if prime[i] and mask[i]:
                assert ordinary[i]
                for square, table in enumerate(groups):
                    key, orientation = signature(r, c, square)
                    table.setdefault(key, {}).setdefault(orientation, (r, c))
                    if not square and forbidden:
                        all_cells[key].append((orientation, r, c))
        for matrix, word in zip(matrices, words):
            matrix.append(word)
    ranks = tuple(row_rank(matrix) for matrix in matrices)
    simple = check_crosses(groups[0], False, mask)
    squared = check_crosses(groups[1], True, ordinary)
    assert max(simple) <= min(ranks[0], ranks[2])
    assert max(squared) <= min(ranks)
    counts = global_check(all_cells, rows, cols, forbidden, ranks) if forbidden else Counter()
    return ranks, simple, squared, counts


def control(m):
    size = 1 << m
    prime = progression(size)
    ordinary = divisor_series(size)
    forbidden = forbidden_crosses(size, prime, ordinary) if m <= 14 else {}
    mask = bytearray(size)
    for i in range(size // 2, size):
        n = 24*i + 7
        mask[i] = bool(n % 5 and n % 7 and (n + 1) & n)
    totals = (Counter(), Counter())
    obstacles = Counter()
    vacuous = [0, 0]
    ranks = []
    for bits in cuts(m):
        rank, simple, squared, counts = check_cut(m, bits, prime, ordinary, mask, forbidden)
        obstacles.update(counts)
        ranks.append(rank)
        for j, counts in enumerate((simple, squared)):
            totals[j].update(counts)
            vacuous[j] += max(counts) == 1
    print("m, primes, cuts, rank ranges", m, sum(prime[size // 2:]), len(ranks),
          [(min(values), max(values)) for values in zip(*ranks)])
    for name, tally, empty in zip(("simple", "squared"), totals, vacuous):
        crossed = sum(k * (k - 1) * v for k, v in tally.items())
        print(name, "group sizes, crossed entries, vacuous cuts", dict(tally), crossed, empty)
    if obstacles:
        print("ordered obstructions by d and exception", dict(obstacles))


if __name__ == "__main__":
    natural_bounds()
    for width in (10, 12, 14, 20):
        control(width)
