"""Exact balanced parity-search probability and small exhaustive comparisons."""

from fractions import Fraction
from itertools import combinations, product
from time import process_time

from flint import arb, ctx

N = 15_875_415
P = Fraction(7153, 4000*N)


def even(count, p):
    return (1+(1-2*p)**count)/2


def balanced(depth, k, p):
    failure = (1-p)**k
    for j in range(depth):
        failure *= even(k << j, p)
    return 1-failure


def query_masks(groups):
    """Columns with the same history can be permuted within every current block."""
    for sizes in product(*(range(length+1) for length in groups)):
        mask = offset = 0
        blocks = []
        for size, length in zip(sizes, groups):
            mask |= ((1 << size)-1) << offset
            offset += length
            if size:
                blocks.append(size)
            if size < length:
                blocks.append(length-size)
        yield mask, tuple(blocks)


def exhaustive(labels, depth, k, p):
    """Optimize all branches over hidden outcomes with exact integer masses."""
    r, q = p.numerator, p.denominator-p.numerator
    guesses = [sum(1 << i for i in indices) for indices in combinations(range(labels), k)]
    outcomes = range(1 << labels)
    masses = [r**w.bit_count()*q**(labels-w.bit_count()) for w in outcomes]
    leaves = branches = 0

    def search(states, groups, remaining):
        nonlocal leaves, branches
        if not remaining:
            leaves += 1
            return max(sum(masses[w] for w in states if w & guess) for guess in guesses)
        best = 0
        for mask, refined in query_masks(groups):
            zero, one = [], []
            for w in states:
                (zero, one)[(w & mask).bit_count() % 2].append(w)
            if not zero or not one:
                continue
            branches += 1
            value = search(zero, refined, remaining-1)+search(one, refined, remaining-1)
            best = max(best, value)
        # A singleton state needs no further information.
        if not best:
            return search(states, groups, 0)
        return best

    result = search(outcomes, (labels,), depth)
    return Fraction(result, p.denominator**labels), branches, leaves


def controls():
    # Include extra labels beyond the leaf capacity, as well as the sparse boundary.
    cases = [
        (3, 1, 1, Fraction(1, 2)),
        (5, 1, 2, Fraction(1, 4)),
        (6, 1, 3, Fraction(1, 6)),
        (4, 2, 1, Fraction(1, 4)),
        (6, 2, 1, Fraction(2, 13)),
        (8, 2, 2, Fraction(1, 8)),
        (8, 3, 1, Fraction(1, 8)),
    ]
    for labels, depth, k, p in cases:
        assert k << depth <= labels and (k << depth)*p <= 1
        result, branches, leaves = exhaustive(labels, depth, k, p)
        assert result == balanced(depth, k, p)
        print("Labels, depth, K, p, optimum, branches, leaves",
              labels, depth, k, p, result, branches, leaves)


def prize_model():
    p = arb(P.numerator)/P.denominator
    print("Central p", p.str(17))
    for depth, k in [(19, 12), (20, 6), (20, 7), (20, 8), (20, 12)]:
        n = k << depth
        assert n <= N
        exact = n*P <= 1
        assert exact == ((depth, k) != (20, 12))
        hit = balanced(depth, k, p)
        if depth == 19 or k <= 6:
            assert hit < arb("0.5")
        else:
            assert hit > arb("0.5")
        print("Depth, K, labels, n*p, hit, optimal", depth, k, n, (n*p).str(14),
              hit.str(17), exact)
    c = 12 << 19
    two_round = c*p*(1-p)**(c-1)*(1+even(c, p))
    assert two_round > arb("0.5")
    print("Two-round depth 20, K=12 lower", two_round.str(17))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    controls()
    split = process_time()
    prize_model()
    print("Controls CPU, model CPU", split-start, process_time()-split)
