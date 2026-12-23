"""Capacity of projected powers from a shared binary computation tree."""

from collections import Counter
from itertools import combinations, product
from math import gcd, prod

from flint import arb, ctx

from gfn_wave_bisect_price import FAST, PLANS, PRODUCT, SQUARE, YEAR
from structure import primes_through


L = 1 << 23
LOW, HIGH = 237377*219468, 247389*228725
MIN_BITS, MAX_BITS = 332192806, 333192839
TOTALS = ("112524.879600", "113642.206628")


def integer(word):
    value = 0
    for digit in word:
        value = 2*value+digit
    return value


def trie(digits, depth):
    nodes = [word for size in range(depth+1) for word in product(digits, repeat=size)]
    span = max(digits)-min(digits)
    samples = Counter()
    for left, right in product(nodes, repeat=2):
        common = 0
        for a, b in zip(left, right):
            if a != b:
                break
            common += 1
        distance = len(left)+len(right)-2*common
        for w in range(max(len(left), len(right))+1):
            start = min(common, max(0, min(len(left), len(right))-w))
            def coefficients(path):
                seeds = [(0, 1)]
                for i in range(max(0, len(path)-w), len(path)+1):
                    seeds.append((1 << (i-start), integer(path[start:i])))
                return seeds
            for (a, b), (c, d) in product(coefficients(left), coefficients(right)):
                determinant = abs(a*d-b*c)
                assert determinant <= span << (w+distance)
                samples["checked"] += 1
                samples["no distance"] += determinant > span << w
                samples["no window"] += determinant > span << distance
                samples["unsigned"] += determinant > 1 << (w+distance)
    print("Digits, depth", digits, depth, dict(samples))
    assert samples["no distance"] and samples["no window"]


def products():
    # Exact formal circuits on three seed powers and the scalar.
    vectors = ((1, 0), (0, 1), (2, 1), (4, 2))
    counts = Counter()
    def extend(stored, steps):
        if steps == 3:
            return
        for (a, b), (c, d) in product(stored, repeat=2):
            for sign, change in product((-1, 1), (-1, 0, 1)):
                pair = a+sign*c, b+sign*d+change
                assert abs(pair[0]) <= 4 << (steps+1)
                assert abs(pair[1]) < 3 << (steps+1)
                counts[steps+1] += 1
                extend(stored+(pair,), steps+1)
    extend(vectors, 0)
    print("Private continuations by length", dict(counts))


def odd(value):
    return value//(value & -value)


def scaled():
    bases = [b for b in range(1600, 1729, 16) if b % 3]
    counts = Counter()
    for length, use_sides in product((4, 8, 16), (False, True)):
        sides = [prod(p for p in primes_through(b) if p != 2 and b % p == 0)
                 if use_sides else 1 for b in bases]
        exponents = [b**length//(2*w) for b, w in zip(bases, sides, strict=True)]
        for x, y in combinations(exponents, 2):
            g = gcd(x, y)
            assert g % (1 << (4*length-1)) == 0
            assert max(odd(x//g), odd(y//g))*max(sides) >= 13**length
            counts["pairs"] += 1
        q = (13**length//max(sides)).bit_length()-1
        for width in (0, 1, 4, 8):
            radius = min((4*length-3-width)//2, q-width)
            if radius <= 0:
                continue
            paths = {}
            for index, e in enumerate(exponents):
                for cost in range(radius):
                    end = e >> cost
                    charged = {end >> j for j in range(radius-cost)}
                    assert min(charged) > 1
                    for other, used in paths.items():
                        if other != index:
                            assert charged.isdisjoint(used)
                    paths.setdefault(index, set()).update(charged)
                    counts["path checks"] += 1
                    if index == 0:
                        continue
                    # Project one actual prefix of each output to their common ancestor.
                    other = exponents[index-1]
                    other_cost = cost//2
                    v = other >> other_cost
                    while v > end:
                        v >>= 1
                    while end >> max(0, end.bit_length()-v.bit_length()) != v:
                        v >>= 1
                    left = 1 << (e.bit_length()-v.bit_length())
                    right = 1 << (other.bit_length()-v.bit_length())
                    determinant = abs(left*other-right*e)
                    assert determinant % gcd(e, other) == 0
                    assert determinant < left*right
                    counts["determinants"] += 1
    print("Scaled", dict(counts))


def floor(value):
    return int(value.floor().unique_fmpz())


def price():
    ctx.prec = 160
    log2 = arb(2).log()
    assert 11*HIGH < 12*LOW and 23*228725 < 24*219468
    odd_gap = floor(L*arb(13).log()/log2)-369
    axis_gap = floor(L*arb(25).log()/log2)-369
    axis_gcd = floor(L*arb(16*237377).log()/log2)-739
    height_loss = MAX_BITS-MIN_BITS+370
    print("Odd gap, fixed-x gap, fixed-x gcd, height loss",
          odd_gap, axis_gap, axis_gcd, height_loss)
    for width in (0, 1584, 1 << 20, L, 2*L):
        exact = min((4*L-3-width)//2, odd_gap-width)
        capped = min(exact, (odd_gap-height_loss-width-1)//2)
        axis = min((axis_gcd-2-width)//2, axis_gap-width)
        print("Window, exact, capped-multiple and axis radii", width, exact, capped, axis)
        for plan in PLANS[2:]:
            steps = exact*plan.jobs
            print(plan.case, steps, "T4 years, dense-write years, one-year us",
                  round(steps*FAST/YEAR, 6), round(steps*MIN_BITS/(8*320e9*YEAR), 6),
                  round(1e6*YEAR/steps, 9))


if __name__ == "__main__":
    trie((0, 1), 5)
    trie((-1, 0, 1), 3)
    products()
    scaled()
    price()
