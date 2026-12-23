"""Recover center membership and all three totals from a subset's cube total.

    /usr/bin/time -l nice -n 19 python3 -B prime_thirteen_center_check.py

A signed word in {-1,0,1}^13 represents a pair of subsets after common
rows cancel. Positive signs select the first subset and negative signs the
second. Reversing the subsets negates all differences simultaneously.
"""

from itertools import count, product
from math import isqrt


LINE = tuple(14_933_623 + 30_030*i for i in range(13))
CENTER = LINE[6]
OTHER_CUBES = tuple(n**3 for n in LINE if n != CENTER)


def halves(values):
    """Precompute all signed differences on six rows, using actual primes."""
    powers = [[p**k for p in values] for k in range(1, 5)]
    for word in product((-1, 0, 1), repeat=6):
        yield (word, *(sum(sign*x for sign, x in zip(word, row)) for row in powers))


def replay(word):
    """Reconstruct two disjoint subsets and subtract their exact totals."""
    assert len(word) == 13 and set(word) <= {-1, 0, 1}
    left = tuple(i for i, sign in enumerate(word, 1) if sign == 1)
    right = tuple(i for i, sign in enumerate(word, 1) if sign == -1)
    delta = tuple(sum(LINE[i-1]**k for i in left) - sum(LINE[i-1]**k for i in right)
                  for k in range(1, 5))
    return (left, right), delta


def signed_differences():
    """Check exact recovery, fourth powers, and the largest failing digit widths."""
    left, right = list(halves(LINE[:6])), list(halves(LINE[7:]))
    assert len(left) == len(right) == 3**6
    # 'center' tests only differences with sign +1 on row 7.
    # 'totals' also tests differences with sign 0 there. Sign -1
    # is accounted for by negating every word with center sign +1.
    widths = {(task, base): (0, 1, None) for task in ("center", "totals") for base in (2, 10)}
    legal = []
    omitted = []
    first_two = []
    tested = 0
    for sign in (1, 0):
        center1, center2, center3, center4 = (sign*CENTER**k for k in range(1, 5))
        for a, a1, a2, a3, a4 in left:
            for b, b1, b2, b3, b4 in right:
                tested += 1+sign
                cube = a3+b3+center3
                if a4+b4+center4 == 0:
                    assert not sign and not any(a) and not any(b)
                    continue
                if sign and a1+b1+center1 == 0 and a2+b2+center2 == 0:
                    first_two.append(a+(1,)+b)
                if not cube:
                    assert not sign and a1+b1 == a2+b2 == 0
                    legal.append(a+(0,)+b)
                    continue
                if not sign and cube > 0:
                    omitted.append(cube)
                for key, (width, modulus, _) in widths.items():
                    task, base = key
                    if (sign or task == "totals") and cube % modulus == 0:
                        while cube % modulus == 0:
                            modulus *= base
                            width += 1
                        widths[key] = width, modulus, a+(sign,)+b

    assert tested == 3**13 and 2*len(omitted)+len(legal)+1 == 3**12
    assert len(legal) == 4
    for word in legal:
        subsets, delta = replay(word)
        assert delta[:3] == (0, 0, 0) and delta[3]
        if word > (0,)*13:
            print("Equal cube totals", subsets)
    example = min(first_two, key=lambda word: sum(map(abs, word)))
    subsets, delta = replay(example)
    assert delta[:2] == (0, 0) and delta[2] and 7 in subsets[0]
    print("First two totals miss center", len(first_two), "signed witnesses, example", subsets)
    print("Fourth total separates every pair. Signed differences checked", tested)
    for (task, base), (width, modulus, word) in widths.items():
        subsets, delta = replay(word)
        assert task == "totals" or 7 in subsets[0]
        assert modulus == base**width and delta[2] % modulus
        assert delta[2] % (modulus//base) == 0
        print(task, "base", base, "minimum width", width, "failure one below", subsets)
    return omitted


def center_collision(m):
    """Rotate a residue bitset by each non-center cube in both directions."""
    target = 1 << (CENTER**3 % m)
    mask = (1 << m)-1
    seen = 1  # zero from the empty signed sum
    for cube in OTHER_CUBES:
        k = cube % m
        shifted = seen | (seen << k) | (seen << (m-k))
        seen = (shifted | (shifted >> m)) & mask
        if seen & target:
            return True  # choose zero for every remaining coefficient
    return False


def minima(omitted):
    """Exclude each smaller modulus by a center collision or a no-center collision."""
    center = None
    survivors = 0
    for m in count(1):
        if center_collision(m):
            continue
        survivors += 1
        if center is None:
            center = m
        # The no-center list excludes exactly the legal equalities and
        # retains just the positive orientation of every nonzero difference.
        if all(d % m for d in omitted):
            print("Minimum moduli for center and three totals", center, m,
                  "center survivors through second minimum", survivors)
            return center, m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed checks")
    assert CENTER == 15_113_803 and len(OTHER_CUBES) == 12
    assert all(n % d for n in LINE for d in range(2, isqrt(n)+1))
    center, totals = minima(signed_differences())
    # Verify the two bitset successes directly with all 3^12 signed words.
    second = [b for _, _, _, b, _ in halves(LINE[7:])]
    for _, _, _, a, _ in halves(LINE[:6]):
        for b in second:
            difference = CENTER**3+a+b
            assert difference % center and difference % totals
