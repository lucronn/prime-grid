"""Short sign seeds for adaptive scalar trees and simultaneous vector reads."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard import tag


def remainder(value, divisor):
    while value.bit_length() >= divisor.bit_length():
        value ^= divisor << (value.bit_length()-divisor.bit_length())
    return value


def multiply(a, b, modulus):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return remainder(result, modulus)


def hash_controls():
    modulus = (1 << 64) | 27
    power = 2
    for i in range(1, 65):
        power = multiply(power, power, modulus)
        if i == 32:
            a, b = modulus, power ^ 2
            while b:
                a, b = b, remainder(a, b)
            assert a == 1
    assert power == 2
    # Distinct pairs with identical radius and projection must differ by overall sign.
    pairs = {}
    for c, w in product(range(-39, 40, 4), range(-40, 41, 2)):
        key = c*c+w*w, w*w+2*c*w-c*c
        assert key not in pairs
        pairs[key] = c, w
    count, collisions = 0, 0
    for difference in product(range(8), repeat=3):
        if not any(difference):
            continue
        total, zeros = 0, 0
        for x in range(8):
            value = 0
            for coefficient in difference:
                value = multiply(value, x, 11) ^ coefficient
            zeros += value == 0
            for mask in range(8):
                total += 1-2*((mask & value).bit_count() % 2)
        assert total == 8*zeros and zeros <= 2
        count += 1
        collisions += zeros > 0
    print("Field degree, pairs, differences, with roots", 64, len(pairs), count, collisions)


def tree_max(values):
    largest = 0
    while len(values) > 1:
        largest = max(largest, *map(abs, values))
        n = len(values)//2
        values = [values[i]+values[i+n] for i in range(n)]
    return max(largest, abs(values[0]))


def trees():
    stats = Counter()
    for values in product(range(4), repeat=4):
        variance = sum(a*a for a in values)
        for seeds in (product((-1, 1), repeat=4), [
                tuple(1-2*((i & seed).bit_count() % 2) for i in range(4))
                for seed in range(4)]):
            maxima = []
            for signs in seeds:
                signed = [a*s for a, s in zip(values, signs, strict=True)]
                maxima.append(tree_max(signed))
            for h in range(1, 14):
                assert h*h*sum(m >= h for m in maxima) <= variance*len(maxima)
                stats["tree inequalities"] += 1
        stats["constant sign failures"] += sum(values)**2 > variance
    for width in range(2, 7):
        mod = (1 << width)-1
        half = 1 << (width-1)
        for total in range(1-half, half):
            for part in range(-mod, mod+1):
                delta = 2*part-total
                if abs(delta) == mod:
                    stats["ties"] += 1
                if abs(delta) >= mod:
                    continue
                residue = part % mod
                nearest = residue+mod*((total-2*residue+mod)//(2*mod))
                assert nearest == part
                stats["centered"] += 1
                stats["origin failures"] += (residue+mod//2) % mod-mod//2 != part
    print("Adaptive controls", dict(stats))


def vectors():
    words = [tag(i) % (1 << 73) for i in range(14)]
    subsets = 0
    for size in range(1, 9):
        for subset in combinations(words, size):
            xor = 0
            for word in subset:
                xor ^= word
            assert xor
            subsets += 1
    moments = 0
    for values in product(range(1, 4), repeat=5):
        moment = 0
        for signs in product((-1, 1), repeat=5):
            total = sum(a*b for a, b in zip(values, signs, strict=True))
            moment += total**8
        assert moment <= 32*105*sum(a*a for a in values)**4
        moments += 1
    print("Nonempty subset XORs, eighth moments", subsets, moments)


def budgets():
    mean = 72322
    expected = 386*mean
    chunks = (166490650+63)//64
    bias = Fraction(chunks-1, 1 << 64)
    deterministic = Fraction(88*37, 10000*15*14)
    hybrid = deterministic+Fraction(134, 1000000)
    projected = deterministic+Fraction(88*37, 10000*768)
    table = Fraction(88*37, 10000*192)
    assert (1-Fraction(1809, 1000000))**386 > Fraction(496, 1000)
    assert Fraction(504000, 1808) < 280
    print("Chunks, bias debit", chunks, float(expected*bias))
    rows = [
        ("19 scalar path masks", 20, 386, Fraction(19, 1 << 38), 0),
        ("whole tree", 18, 386, Fraction(1, 1 << 34), 0),
    ]
    for name, count, width, draws, upper, loss in (
            ("deterministic", 126, 20, 386, 1073, deterministic),
            ("hybrid", 126, 20, 280, 1073, hybrid),
            ("projected", 25, 22, 386, 716, projected),
            ("table", 22, 20, 386, 694, table)):
        factor = Fraction(upper, 100)
        assert factor**4 >= 105*count
        risk = Fraction(1, 1 << (2*width-2))+factor/((1 << width)-1)**2
        rows.append((name, width, draws, risk, loss))
    for name, width, draws, risk, loss in rows:
        overflow = draws*mean*(risk+bias)
        assert overflow+loss+Fraction(1, 1 << 128) < Fraction(1, 500)
        print(name, width, "overflow and total", float(overflow), float(overflow+loss))


if __name__ == "__main__":
    hash_controls()
    trees()
    vectors()
    budgets()
