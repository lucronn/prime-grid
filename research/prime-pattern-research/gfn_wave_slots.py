"""Check the shift-four slot rule and price it from the published wave ledgers."""

from decimal import Decimal as D, localcontext
from itertools import pairwise, product
from math import prod


# Ascending original 40-bit boundaries, exact 46-bit counts and width credits.
PREFIXES = (500000, 1000000, 1500000, 2000000, 2500000, 3000000, 3500000, 3600000)
COUNTS = (434726, 869509, 1304368, 1738796, 2173927, 2608268, 3042741, 3129803)
WIDTHS = (742662, 633854, 549163, 476273, 397650, 302087, 163241, 118580)
OLD_SUFFIX = (1626634, 1364828, 1102908, 841154, 578833, 316727, 58062)
OLD_VAL = (1642053, 1062879, 587870, 236528, 83482, 23780)
YEAR = 31557600
MIXED = D("6.480088699")
PLAIN = D("6.519932732")


def intended_length(actual, targets):
    """Take this many of the first surviving jobs before the late screen."""
    missing = max(max(0, goal - count) for count, goal in zip(actual, targets, strict=True))
    return targets[-1] - missing


def credit(total, widths, suffix):
    layers = [max(0, total - limit) for limit in suffix]
    result = total * widths[-1]
    for count, (high, low) in zip(layers, pairwise(widths), strict=True):
        result += count * (high - low)
    disjoint = [b - a for a, b in pairwise([0, *layers, total])]
    assert min(disjoint) >= 0
    assert result == sum(c * w for c, w in zip(disjoint, widths, strict=True))
    return result


def subsets(keys):
    for flags in product((0, 1), repeat=len(keys)):
        yield tuple(key for key, keep in zip(keys, flags) if keep)


def slot_checks():
    targets = (1, 2, 3, 4)
    limits = (3, 2, 1)
    widths = (13, 9, 7, 1)
    checked = alternatives = errors = 0

    def fits(keys):
        return len(keys) <= 4 and all(sum(x >= 2 * i for x in keys) <= bound
                                       for i, bound in enumerate(limits, 1))

    for keys in subsets(range(8)):
        counts = tuple(sum(x < 2 * i for x in keys) for i in targets)
        length = intended_length(counts, targets)
        chosen = keys[:length]
        assert len(chosen) == length and fits(chosen)
        errors += not fits(keys[:4])
        for other in subsets(keys):
            if fits(other):
                assert len(other) <= length
            alternatives += 1
        for paid in subsets(chosen):
            assert sum(widths[x // 2] for x in paid) >= credit(len(paid), widths, limits)
            checked += 1
    assert errors
    print("Subsets, paid, unreserved errors", alternatives, checked, errors)


def diagonal_checks():
    # Each row's hit mask has two alternatives per column. Compute its integer
    # variance numerator over all eight draws, then add these for every joint law.
    diagonal = []
    for pairs in product(((0, 0), (0, 1), (1, 0), (1, 1)), repeat=3):
        finals = [prod(pairs[j][z] for j, z in enumerate(draw))
                  for draw in product((0, 1), repeat=3)]
        count = sum(finals)
        variance = count * (8 - count)
        # With p_i=a_i/2 the exact Doob diagonal is
        # prod(p_before) * p_i(1-p_i) * prod(p_after)^2 at column i.
        counts = list(map(sum, pairs))
        terms = [2**j * prod(counts[:j]) * a * (2 - a) * prod(counts[j + 1:])**2
                 for j, a in enumerate(counts)]
        diagonal.append((variance, sum(terms)))
    assert all(a + c + e == b + d + f
               for (a, b), (c, d), (e, f) in product(diagonal, repeat=3))
    print("Three-row diagonal laws", len(diagonal)**3)


def loss_bound(n, targets):
    survival = D(".565536617754")
    variance = D(".253")
    assert (1 + D(34912) / ((1 << 22) - 1)) / 4 < variance
    loss = D(0)
    for count, goal in zip(COUNTS, targets, strict=True):
        gap = survival * count - goal
        assert count >= 430000 and gap > 0
        loss += variance * count / (4 * gap)
    mean = D(".466") * PREFIXES[-1]
    old_floor = 1 + (((mean - n)**2 + mean).sqrt() - (mean - n)) / 2
    assert loss < old_floor
    print("Expected missing upper, old upper at least", round(loss, 9), round(old_floor, 9))


def late_cap(size):
    """Upper tail for survivors at 83 bits, conservative for the extra quarter."""
    start = 1 << 55
    mass = D(".09674630136322")
    deficit = 2 * PREFIXES[-1] * D(".002452")
    slope = D(".0472")
    assert 1 - (-mass / 2).exp() > slope
    mean = size - slope * max(0, size - deficit)
    assert (1 + D(34912) / (start - 1)) / 2 < D(".501")
    variance = D(".501") * size
    step = D(size) / start
    level = D(10**10).ln()
    z = step * level / 3
    bound = int(mean + z + (z**2 + 2 * level * variance).sqrt())
    for value, above in ((bound, False), (bound + 1, True)):
        delta = value - mean
        assert (delta**2 > 2 * level * (variance + step * delta / 3)) == above
    return min(size, bound)


def quote(n, paid, base, expected_width, expected_blocks):
    targets = tuple(min(n, 466 * c // 1000) for c in PREFIXES)
    assert targets[-1] == n
    loss_bound(n, targets)
    slots = tuple(n - t for t in targets[:-1])
    late = tuple(map(late_cap, slots))
    tails = tuple(late_cap(min(n, limit)) for limit in OLD_VAL)
    assert 15 * D("1e-9") + (6 + 7 + 6 + 4) * D("1e-10") < D("2e-8")
    prior = credit(paid, WIDTHS, OLD_SUFFIX)
    start = credit(paid, WIDTHS, slots)
    finish = credit(paid, WIDTHS, late)
    assert prior == expected_width and prior < start < finish
    original = 3 * paid + sum(min(paid, t) for t in OLD_VAL)
    blocks = 3 * paid + sum(min(paid, t) for t in tails)
    assert original == expected_blocks and blocks < original
    assert max(WIDTHS) + 9 * (1 << 23) < 324804230
    print("n, C, slots, capped widths, valuations", n, paid, slots, late, tails)
    print("Width old, slots, new, plain old and new", prior, start, finish, original, blocks)
    scale = 1000 * YEAR
    reserve = D(86400) / YEAR
    before = MIXED * (start - prior) / scale
    extra = MIXED * (finish - start) / scale
    moved = (PLAIN - MIXED) * (1 << 23) * (original - blocks) / scale
    saving = before + extra + moved - reserve
    assert before - reserve > 10 and saving > 10
    print("Years slots, further width, valuation, extra fee",
          *(round(z, 9) for z in (before, extra, moved, reserve)))
    print("Net saved, total, percent, speedup",
          *(round(z, 9) for z in (saving, base - saving, 100 * saving / base, base / (base - saving))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 60
        slot_checks()
        diagonal_checks()
        quote(1654046, 1570382, D("112812.853202"), 631394847015, 8276067)
        quote(1670831, 1586320, D("113940.192066"), 641497212067, 8339819)
