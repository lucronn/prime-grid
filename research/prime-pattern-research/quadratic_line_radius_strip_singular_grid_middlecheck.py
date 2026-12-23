"""Integer checks for exact two-sided collision sums and dyadic characters."""

from collections import Counter
from itertools import combinations, product


def output(signs):
    # Use the half-coordinate version throughout, without any separate row table.
    half, odd, last = 1, 3, 1
    for sign in signs[:-1]:
        step = sign*2*half
        half, odd, last = odd, 3*last+step, last-step
    return odd+2*signs[-1]*half


def words(length):
    return list(product((-1, 1), repeat=length))


def collision(length, gap, at_start):
    fixed = (1, -1, -1, 1, -1)
    variable = words(length)
    squares = 0
    modulus = 16 << gap
    for bridge in words(gap):
        if at_start:
            counts = Counter(output(x+bridge+fixed) % modulus for x in variable)
        else:
            counts = Counter(output(fixed+bridge+x) % modulus for x in variable)
        squares += sum(v*v for v in counts.values())
    expected = (1 << (length+gap))+(1 << (2*length-2))-(1 << (length-1))
    assert squares == expected
    return squares


def cosets(length, gap, at_start):
    fixed = (-1, 1, -1)
    modulus = 16 << gap
    position = -1 if at_start else 0
    pairs = 0
    for x, y in combinations(words(length), 2):
        if x[position] == y[position]:
            continue
        ratios = set()
        for bridge in words(gap):
            if at_start:
                u, v = output(x+bridge+fixed), output(y+bridge+fixed)
            else:
                u, v = output(fixed+bridge+x), output(fixed+bridge+y)
            ratios.add(u*pow(v, -1, 2*modulus) % (2*modulus))
        residue = min(ratios) % 16
        assert {r % modulus for r in ratios} == set(range(residue, modulus, 16))
        assert len(ratios) < 2*(1 << gap)
        pairs += 1
    return pairs


def orthogonal(h):
    modulus = 16 << h
    rows = [[output(x+y) % modulus for y in words(h)] for x in words(h)]
    checked = wrong = 0
    for x, y in combinations(rows, 2):
        ratios = Counter(u*pow(v, -1, modulus) % modulus for u, v in zip(x, y))
        assert all(ratios[r ^ (modulus >> 1)] == size for r, size in ratios.items())
        low = Counter()
        for r, size in ratios.items():
            low[r % (modulus >> 1)] += size
        wrong += any(low[r ^ (modulus >> 2)] != size for r, size in low.items())
        checked += 1
    assert wrong == 1 << (h-1)
    return checked, wrong


if __name__ == "__main__":
    cases = [(h, m) for h in range(1, 9) for m in range(8)]+[(9, 3), (3, 8)]
    for h, m in cases:
        assert collision(h, m, True) == collision(h, m, False)
    print("Collision formulas", 2*len(cases))
    print("Cosets and missing top lifts",
          sum(cosets(h, m, early) for h in range(1, 5)
              for m in (0, 2, 5, 8) for early in (False, True)))
    checks = [orthogonal(h) for h in range(1, 7)]
    print("Orthogonal row pairs and lower-conductor failures", checks)
