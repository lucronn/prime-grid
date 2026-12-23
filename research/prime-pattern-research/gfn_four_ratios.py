"""Independent signed ratio census via polynomial gcd, stratified by first gap."""

from collections import Counter, defaultdict
from itertools import combinations, product

from flint import fmpz_poly


def distinct(r, s, t):
    return r < t and len({r, s, t, r + s, s + t, r + s + t}) == 6


def reduced(terms):
    coefficients = [0] * (terms[-1][0] + 1)
    for i, value in terms:
        coefficients[i] = value
    f = fmpz_poly(coefficients)
    common = f.gcd(fmpz_poly(coefficients[::-1]))
    core = f // common
    assert core * common == f and abs(core[0]) == abs(core.leading_coefficient()) == 1
    # The denominator is the normalized reversal of the reduced numerator.
    if core[0] == -1:
        core = -core
    return tuple(map(int, core))


def reverse(core):
    return tuple(reversed(core)) if core[-1] == 1 else tuple(-a for a in reversed(core))


def templates(limit, binary):
    """Construct all predicted incidences without a polynomial gcd."""
    triple_rows = set()
    pairs = set()
    phases = (1,) if binary else (1, -1)
    for r in range(1, limit // 2 + 1):
        for s in range(1, limit - 3 * r + 1):
            for a, b in product(phases, repeat=2):
                family = (
                    (r, s, 2 * r, -a, b, -a**2),
                    (r, s, 2 * r + s, a, b, -a**2 * b),
                    (r, 2 * r + s, r + s, a, a**2 * b, -a * b),
                )
                kept = []
                for i, row in enumerate(family):
                    gaps = row[:3]
                    if sum(gaps) <= limit and distinct(*gaps):
                        member = gaps if binary else row
                        triple_rows.add(member)
                        kept.append((i, member))
                for (i, first), (_, second) in combinations(kept, 2):
                    pairs.add((i == 0, *sorted((first, second))))
    return triple_rows, pairs


def matches(groups, reversal):
    pairs = set()
    for core, members in groups.items():
        inv = reversal(core)
        assert core != inv
        for first, second in combinations(members, 2):
            pairs.add((False, *sorted((first, second))))
        if core < inv:
            for first, second in product(members, groups.get(inv, [])):
                pairs.add((True, *sorted((first, second))))
    return pairs


def binary_reverse(bits):
    return int(format(bits, "b")[::-1], 2)


def binary_reduce(bits):
    left, right = bits, binary_reverse(bits)
    while right:
        while left.bit_length() >= right.bit_length():
            left ^= right << (left.bit_length() - right.bit_length())
        left, right = right, left
    common = left
    quotient = 0
    while bits:
        shift = bits.bit_length() - common.bit_length()
        assert shift >= 0
        quotient |= 1 << shift
        bits ^= common << shift
    return quotient


def binary_census(limit):
    groups = defaultdict(list)
    triples = set()
    for degree in range(2, limit + 1):
        for r in range(1, degree):
            if 2 * r != degree:
                triples.add(binary_reduce(1 | (1 << r) | (1 << degree)))
            for s in range(1, degree - r):
                t = degree - r - s
                if distinct(r, s, t):
                    core = binary_reduce(1 | (1 << r) | (1 << (r + s)) | (1 << degree))
                    groups[core].append((r, s, t))
    rows = {row for core, members in groups.items() if core in triples for row in members}
    pairs = matches(groups, binary_reverse)
    expected, predicted = templates(limit, True)
    assert rows == expected and pairs == predicted
    print("Binary supports, triple rows, direct and inverse pairs", sum(map(len, groups.values())),
          len(rows), sum(not p[0] for p in pairs), sum(p[0] for p in pairs))


def census(limit):
    totals = Counter()
    sizes = Counter()
    triple_rows = set()
    pairs = set()
    for r in range(1, limit // 2 + 1):
        triples = set()
        for degree in range(2 * r + 1, limit + 1):
            for a, b in product((1, -1), repeat=2):
                core = reduced([(0, 1), (r, a), (degree, a * b)])
                triples.update((core, reverse(core)))
        groups = defaultdict(list)
        for t in range(r + 1, limit - r):
            for s in range(1, limit - r - t + 1):
                if not distinct(r, s, t):
                    continue
                totals["supports"] += 1
                for a, b, c in product((1, -1), repeat=3):
                    terms = [(0, 1), (r, a), (r + s, a * b), (r + s + t, a * b * c)]
                    core = reduced(terms)
                    groups[core].append((r, s, t, a, b, c))
        totals["direct classes"] += len(groups)
        pairs.update(matches(groups, reverse))
        for core, members in groups.items():
            inv = reverse(core)
            assert inv != core
            others = groups.get(inv, [])
            n = len(members)
            totals["forms"] += n
            totals["triple rows"] += n * (core in triples)
            if core in triples:
                triple_rows.update(members)
            totals["direct pairs"] += n * (n - 1) // 2
            if core < inv:
                totals["inverse pairs"] += n * len(others)
            if n + len(others) > 1:
                assert core in triples, (members, others)
                totals["repeated rows"] += n
                if not others or core < inv:
                    sizes[n + len(others)] += 1
    expected, predicted = templates(limit, False)
    assert triple_rows == expected and pairs == predicted
    print("Maximum degree", limit, dict(totals), "collision sizes", dict(sorted(sizes.items())))
    return totals


def add_sums(sequence, classes, counts):
    assert all(y > 2 * x for x, y in zip(sequence, sequence[1:]))
    for signs in product((0, -1, 1), repeat=len(sequence)):
        terms = [(0, 1)] + [(i, value) for i, value in zip(sequence, signs, strict=True) if value]
        if len(terms) < 3:
            continue
        core = reduced(terms)
        _, factors = fmpz_poly(list(core)).factor()
        assert len(factors) == 1 and factors[0][1] == 1
        inv = reverse(core)
        assert core != inv and min(core, inv) not in classes
        classes.add(min(core, inv))
        counts[len(terms)] += 1


def separated(sequence, ratio):
    assert all(y > ratio * x for x, y in zip(sequence, sequence[1:]))
    classes = set()
    counts = Counter()
    add_sums(sequence, classes, counts)
    assert len(classes) == 3**len(sequence) - 1 - 2 * len(sequence)
    print("Separated powers, classes, sizes", sequence, len(classes), dict(sorted(counts.items())))


def consecutive(sequence):
    assert all(y >= 2 * x for x, y in zip(sequence, sequence[1:]))
    classes = set()
    counts = Counter()
    for i, x in enumerate(sequence[:-2]):
        add_sums(tuple(y - x for y in sequence[i + 1:]), classes, counts)
    n = len(sequence)
    assert len(classes) == (3**n - 1 - 2 * n - 2 * n * (n - 1)) // 2
    print("Positive prefixes, classes, sizes", sequence, len(classes), dict(sorted(counts.items())))


def thresholds():
    # For a size cap 2^b, the bound is 129 + log2(r) + 8br < slack.
    for bits in (2, 22):
        for slack in (170290518, 89339563, 8388608, 4194316):
            r = (slack - 129) // (8 * bits)
            while 129 + (r.bit_length() - 1) + 8 * bits * r >= slack:
                r -= 1
            assert 129 + ((r + 1).bit_length() - 1) + 8 * bits * (r + 1) >= slack
            print("Log size, slack, maximum count", bits, slack, r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    first = census(41)
    assert first["forms"] == 36504 and first["direct classes"] == 36168
    assert first["direct pairs"] == 336 and first["inverse pairs"] == 772
    census(61)
    binary_census(41)
    binary_census(61)
    separated((1, 4, 13, 40, 121), 3)
    separated((2, 7, 22, 67), 3)
    assert reduced([(0, 1), (1, 1), (3, -1)]) == reverse(reduced([(0, 1), (1, -1), (5, -1)]))
    separated((1, 3, 7, 15, 31, 63), 2)
    separated((2, 5, 11, 23, 47), 2)
    separated((2, 6, 13, 27, 55), 2)
    assert reduced([(0, 1), (1, 1), (2, 1)]) == reduced([(0, 1), (2, 1), (4, 1)]) == (1,)
    consecutive((1, 2, 4, 8, 16, 32, 64))
    consecutive((1, 2, 5, 10, 21, 42, 85))
    thresholds()
