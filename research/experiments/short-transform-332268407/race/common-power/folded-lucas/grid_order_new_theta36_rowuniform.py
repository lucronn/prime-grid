"""Uniform transfer costs for any ordering of one or more affine prime grids."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, prod

from flint import arb, ctx

from grid_order_new_theta36_chaincost import (
    HEIGHT, MIN_W, SHIFT, UNIQUE_BITS, Y, check_minor, smooth_tail,
)
from grid_order_new_theta36_rowjump import N, ROWS, TWO, WIDTH, YEAR_BITS


RAW = ROWS * WIDTH
ERROR = TWO**-40
MAX_GUESSES = 282_301
FULL_GUESSES = 281_316
ORDER_BITS = 81_900_000
FULL_BITS = 82_178_102
SMALL = 1024
PAIR_BITS = 221_000_000
PAIR_TOP = (2*(N+2) + 2)//3
MAX_LARGE = 100


def exceptions():
    """Bound exceptional labels before any choice of which survivors to test."""
    assert RAW == 160_071_680 and MIN_W == 221_243_946 and HEIGHT == N+44
    assert Y == 150_000_000 and N - UNIQUE_BITS == 20_000
    assert SMALL + N - UNIQUE_BITS < MIN_W and (N+2) % 2 == 0
    small_part = RAW * smooth_tail(SMALL, N - UNIQUE_BITS, "4")
    repeats = RAW * (TWO**-SMALL + TWO**((N+2)//2 - MIN_W))
    collisions = comb(RAW, 2) * HEIGHT * (TWO**-SMALL + TWO**(-MIN_W))
    assert small_part < TWO**-53 and repeats + collisions < TWO**-930

    # If a survivor has 101 large primes, its smallest 67 fit into 221M bits.
    taken = 67
    assert taken*(N+2) < PAIR_BITS*(MAX_LARGE+1)
    assert PAIR_BITS < MIN_W
    left = SMALL * TWO.log()
    theta = 1 + arb("0.05")/left**2
    reciprocal = theta * ((arb(PAIR_BITS)/SMALL).log() + 1/left)
    assert reciprocal < arb("12.3")
    many = 2*RAW * arb("12.3")**taken / factorial(taken)
    assert many < TWO**-43

    # Individual orders, then the excess paid for each shared order divisor.
    assert N//2 < MIN_W and SMALL % 2 == 0
    short = RAW * (N//2) * TWO**-127
    assert PAIR_TOP == 221_461_875 and PAIR_TOP > MIN_W
    assert 4*(2*PAIR_BITS - N - 2) > N+2
    ordinary = 2*RAW * (1 + PAIR_BITS*TWO.log())**2 * TWO**-128
    wide = RAW * (1 + PAIR_TOP*TWO.log())**2 * TWO**(1 + PAIR_TOP - MIN_W - 220_000)
    assert short < TWO**-72 and ordinary < TWO**-45 and wide < TWO**-1988
    total = small_part + repeats + collisions + many + short + ordinary + wide
    assert total < arb("1.149e-13") < TWO**-42 < ERROR
    print("Small part, repeated prime, shared prime, too many primes",
          *(v.str(10) for v in (small_part, repeats, collisions, many)))
    print("Short order, ordinary pair, wide pair, total",
          *(v.str(10) for v in (short, ordinary, wide, total)))


def bounds():
    """Check the two prefix limits independently of the calling precision."""
    with ctx.workprec(192):
        exceptions()
        twice_loss = N - UNIQUE_BITS + 130*MAX_LARGE + 256*comb(MAX_LARGE, 2) + 440_000
        assert N//2 - twice_loss == 2*FULL_BITS + 1
        assert ORDER_BITS < FULL_BITS < N-1 and YEAR_BITS < 2**68
        assert SHIFT == 2**20

        def capacity(labels, exponent_bits):
            ratio = (2*arb(labels)*HEIGHT).log() / TWO.log()
            cost = (UNIQUE_BITS - SHIFT - 1) * (exponent_bits - 75) / (2*ratio)
            return YEAR_BITS / cost

        for limit, bits in ((MAX_GUESSES, ORDER_BITS), (FULL_GUESSES, FULL_BITS)):
            at_limit = capacity(limit, bits)
            assert at_limit < limit and capacity(limit-1, bits) > limit-1
            print("Exponent threshold bits, capacity at prefix, paid labels, nominations",
                  bits, at_limit.str(14), limit-1, limit)


def profiles():
    """Check the sum, largest pair and exceptional pair count on small log profiles."""
    tested = wide_pairs = 0
    for total in (61, 62):
        for small, middle, second in combinations_with_replacement(range(total//2+1), 3):
            first = total - small - middle - second
            if first < second:
                continue
            chosen = [first] if first >= 30 else [second, middle, small]
            pairs = [a+b for a, b in combinations(chosen, 2)]
            assert sum(chosen) >= 30 and all(3*x <= 2*total for x in pairs)
            wide = sum(x > 40 for x in pairs)
            assert wide <= 1
            wide_pairs += wide
            tested += 1
    assert wide_pairs
    print("Four-part log profiles, profiles with a wide pair", tested, wide_pairs)


def shared_prefixes():
    """Exercise every completion order of four labels from two small starts."""
    occurrences = []
    for start, row, column in product((0, 8), range(4), range(4)):
        n = 1 + 7*(37 + start + row + column)
        if gcd(n, 6) == 1:
            occurrences.append(n)
    labels = set(occurrences)
    assert labels == {281, 295, 323, 337}
    assert all(gcd(x, y) == 1 for x, y in combinations(labels, 2))
    gates = []
    discrepancies = {n: [] for n in labels}

    def multiply(left, right, group):
        raw = left*right
        out = raw % prod(group)
        width = out.bit_length() + sum(a.bit_length() for a in {left, right})
        if out != raw:
            gates.append((group, width, raw-out))
            for n in group:
                discrepancies[n].append(Fraction(out, raw))
        return out

    # Shared squarings followed by individual products of selected powers.
    powers = [2]
    for _ in range(1, (max(labels)//2).bit_length()):
        powers.append(multiply(powers[-1], powers[-1], labels))
    cases = Counter()
    for n in sorted(labels):
        value = 1
        for j, term in enumerate(powers):
            if (n//2 >> j) & 1:
                value = multiply(value, term, {n})
        assert value == pow(2, n//2, n)
        cases[check_minor(discrepancies[n], Fraction(value), n//2, n)] += 1

    # Restrict the same shared gates to each prefix. The toy shift is zero.
    private = min(n.bit_length()-1 for n in labels)
    height = max(n.bit_length() for n in labels)
    checked = 0
    for order in permutations(sorted(labels)):
        for size in range(1, len(order)+1):
            prefix = set(order[:size])
            for group, width, difference in gates:
                served = group & prefix
                if not served:
                    continue
                assert difference % prod(served) == 0
                bound = 2*width+1
                assert bound >= len(served)*private
                assert (2*bound)**(len(served)*(private-1)) <= (2*size*height)**(2*width)
            checked += 1
    print("Survivor occurrences, distinct labels, ordered prefixes, minor cases",
          len(occurrences), len(labels), checked, dict(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    profiles()
    shared_prefixes()
