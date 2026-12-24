"""Exact small checks of histogram-only bounds for distinct strike counts."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod


def disjoint_probability(size, total, positive):
    if total > size:
        return F(0)
    orderings = prod(size-total+j for j in range(1, positive))
    return F(orderings, size**max(0, positive-1))


def intervals(size, length):
    """All translations, including repeated masks when length is zero or full."""
    return [sum(1 << ((start+j) % size) for j in range(length))
            for start in range(size)]


def short_margin(size, total, positive, margin):
    """Count starts losing at most margin rows, for margin below every length."""
    gaps = comb(size-total+positive-1, positive-1)
    for j in range(1, min(positive-1, margin)+1):
        for lost in range(j, margin+1):
            deficits = comb(lost-1, j-1)
            excess = comb(size-total+lost+positive-j-1, positive-j-1)
            gaps += comb(positive, j) * deficits * excess
    return F(factorial(positive-1)*gaps, size**(positive-1))


def check_circle():
    cases = margins = 0
    for size in range(2, 8):
        masks = [intervals(size, length) for length in range(size+1)]
        for gates in (1, 2, 3):
            for counts in product(range(size+1), repeat=gates):
                total = sum(counts)
                draws = product(*(masks[a] for a in counts))
                coverage = Counter(len_union(draw) for draw in draws)
                positive = gates-counts.count(0)
                expected = disjoint_probability(size, total, positive)
                assert coverage[total] == expected * size**gates
                for threshold in range(1, min(size, total)+1):
                    hits = sum(n for s, n in coverage.items() if s >= threshold)
                    lower = disjoint_probability(size, threshold, min(positive, threshold))
                    assert hits >= lower * size**gates
                    margin = total-threshold
                    if total <= size and margin < min(a for a in counts if a):
                        exact = short_margin(size, total, positive, margin)
                        assert hits == exact * size**gates
                        margins += 1
                cases += 1
    print("All count vectors", cases, "exact small-margin tails", margins)


def len_union(draw):
    covered = 0
    for bits in draw:
        covered |= bits
    return covered.bit_count()


def bank_polynomial(gates, bank):
    """Track count, selected positive classes, doubled length minus one, pair cost."""
    state = {0: (1, 0, 0, 0)}
    for gate in gates:
        result = {}
        for total, (w, j, k, loss) in state.items():
            for place, a in gate:
                f = int(place == bank and a > 0)
                y = f*(2*a-1)
                updated = w, j+w*f, k+w*y, loss+j*y+k*f
                prior = result.get(total+a, (0, 0, 0, 0))
                result[total+a] = tuple(x+y for x, y in zip(prior, updated))
        state = result
    return state


def check_banks(sizes, gates):
    """Each positive class has a fixed bank and a fixed offset before rotations."""
    masks = []
    for gate in gates:
        used = [0]*len(sizes)
        choices = []
        for bank, length in gate:
            size = sizes[bank]
            offset = sum(sizes[:bank])
            starts = intervals(size, length)
            choices.append((bank, length, [mask << offset for mask in starts]))
            used[bank] += length
        assert all(u <= c for u, c in zip(used, sizes))
        masks.append(choices)

    # The chosen interval's translated start is uniform regardless of its offset.
    totals = Counter()
    disjoint = Counter()
    direct_loss = [Counter() for _ in sizes]
    circle = Counter()
    for draw in product(*masks):
        total = sum(length for _, length, _ in draw)
        totals[total] += 1
        ways = prod(len(starts) for _, _, starts in draw)
        hits = sum(len_union(placement) == total
                   for placement in product(*(starts for _, _, starts in draw)))
        disjoint[total] += F(hits, ways)
        positive = sum(length > 0 for _, length, _ in draw)
        circle[total] += disjoint_probability(sum(sizes), total, positive)
        for bank, losses in enumerate(direct_loss):
            lengths = [a for b, a, _ in draw if b == bank and a]
            r = len(lengths)
            losses[total] += (r-1)*(2*sum(lengths)-r)

    lower = Counter(totals)
    for bank, size in enumerate(sizes):
        data = bank_polynomial(gates, bank)
        assert {s: v[0] for s, v in data.items()} == totals
        for s, (_, _, _, loss) in data.items():
            assert loss == direct_loss[bank][s]
            lower[s] -= F(loss, 2*size)
    for s in totals:
        assert max(0, lower[s]) <= disjoint[s] <= totals[s]
    top = max(totals)
    print("Banks", sizes, "draw tuples", sum(totals.values()), "largest sum", top,
          "single circle", circle[top], "bank bound", lower[top],
          "exact disjoint count averaged over rotations", disjoint[top])
    return lower[top] > circle[top]


if __name__ == "__main__":
    check_circle()
    check_banks([3, 4], [[(0, 2), (0, 1), (1, 3), (1, 0)],
                         [(0, 1), (1, 1), (1, 2), (0, 0)],
                         [(0, 2), (1, 2), (1, 1)]])
    assert check_banks([2, 2, 2, 2], [[(i, 2), (3, 1), (3, 0)] for i in range(3)])
