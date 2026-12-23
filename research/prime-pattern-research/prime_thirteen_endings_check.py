"""Check all normalized steps via differences of disjoint subsets."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path
from sys import argv

from prime_thirteen_center_windows import LINE, runs


def half(first):
    for signs in product((-1, 0, 1), repeat=6):
        offsets = tuple(enumerate(signs, first))
        yield (signs, sum(signs), *(sum(s*i**j for i, s in offsets) for j in (1, 2, 3)))


def signed():
    """Keep the smaller example when multiple words have identical moments."""
    left, right = list(half(-6)), list(half(1))
    for center in (0, 1):
        examples = {}
        for a, an, ax, ay, az in left:
            for b, bn, bx, by, bz in right:
                n = an + bn + center
                if n % 10:
                    continue
                key = (n, ax+bx, ay+by, az+bz)
                if not any(key):
                    assert not center
                    continue
                if not center and key < (0, 0, 0, 0):
                    continue  # Sign reversal gives the same collision.
                word = a + (center,) + b
                prior = examples.get(key)
                if prior is None or word.count(0) > prior.count(0):
                    examples[key] = word
        for key, word in examples.items():
            yield center, key, word


@lru_cache(maxsize=16384)
def roots(p, mod, a, b, c, d):
    """Root classes (residue, period) of a + bt + ct² + dt³ mod p^h."""
    if mod == 1 or not (a or b or c or d):
        return ((0, 1),)
    if not a and b % p and c % p == d % p == 0:
        return ((0, mod),)
    if a % p == b % p == c % p == d % p == 0:
        return roots(p, mod//p, a//p, b//p, c//p, d//p)
    result = []
    for v in range(p):
        value = a + v*(b + v*(c + v*d))
        if value % p:
            continue
        # Substitute t = v + p*s, divide out p, solve for s.
        q = mod//p
        reduced = (value//p, b+2*c*v+3*d*v*v, p*(c+3*d*v), p*p*d)
        for offset, period in roots(p, q, *(x % q for x in reduced)):
            result.append((v + p*offset, p*period))
    return tuple(result)


def classes(key, k):
    n, x, y, z = key
    # c^(-3) times the cube difference at D/c = 10t, divided by 10.
    poly = (n//10, 3*x, 30*y, 100*z)
    two, five = 2**(k-1), 5**(k-1)
    for a, u in roots(2, two, *(x % two for x in poly)):
        for b, v in roots(5, five, *(x % five for x in poly)):
            t = a + u*((b-a)*pow(u, -1, v) % v)
            assert t % u == a and t % v == b
            yield t, u*v


def rows(word):
    return tuple(tuple(i for i, s in enumerate(word, 1) if s == sign) for sign in (1, -1))


def normalized(line, k):
    step = line[1] - line[0]
    assert step % 10 == 0 and gcd(line[6], 10) == 1
    return (step//10)*pow(line[6], -1, 10**(k-1)) % 10**(k-1)


def direct(line, k):
    # Enumerate the actual cube totals with no normalization.
    totals = [0]
    for p in line:
        totals += [s + p**3 for s in totals]
    endings = [s % (10**k) for s in totals]
    off = {s for i, s in enumerate(endings) if not i & 64}
    on = {s for i, s in enumerate(endings) if i & 64}
    if off & on:
        return 0
    return 2 if len(off) + len(on) == 8128 else 1


def check(k, folder, windows):
    size = 10**(k-1)
    results = bytearray([2])*size
    equal_count, equal_sum = bytearray(size), bytearray(size)
    best, tied = bytearray([14])*size, bytearray([14])*size
    saved = normalized(LINE, k)
    witness = None
    cube_factors = {0: set(), 1: set()}
    patterns = Counter()
    for center, key, word in signed():
        n, x, y, z = key
        if not (n or x or y):
            cube_factors[center].add(abs(z))
        patterns[center] += 1
        for t, period in classes(key, k):
            span = slice(t, size, period)
            count = size//period
            assert size % period == 0 and t < period
            results[span] = bytes([1-center])*count
            if not center or n:
                continue
            equal_count[span] = b'\1'*count
            if not x:
                equal_sum[span] = b'\1'*count
            if k == 5:
                length = word.count(1)
                if saved % period == t and (witness is None or length < witness.count(1)):
                    witness = word
                for i in range(t, size, period):
                    best[i] = min(best[i], length)
                    if not x:
                        tied[i] = min(tied[i], length)
    reference = (folder/f"digits{k}.txt").read_bytes()
    assert all(c in b'012' for c in reference)
    assert results == bytes(c-48 for c in reference)
    assert 240 in cube_factors[1] and 96 in cube_factors[0]
    # Even the sum of the absolute row cubes is below 2**10.
    assert all(240 % gcd(z, 10**10) == 0 for z in cube_factors[1])
    assert all(240 % gcd(z, 10**10) == 0 or 96 % gcd(z, 10**10) == 0 for z in cube_factors[0])
    print(k, "signed profiles", patterns, "pure center cubes", sorted(cube_factors[1]))
    print("All classes", sorted(Counter(results).items()), "equal size failures",
          sum(equal_count), "equal sum failures", sum(equal_sum))
    print("By gcd", sorted(Counter((gcd(i,10),v) for i,v in enumerate(results)).items()))
    print("Saved", saved, results[saved])
    if k == 5:
        for label, lengths in (("size", best), ("sum", tied)):
            print("Minimum equal", label, sorted(Counter(lengths).items()),
                  "hardest", lengths.index(max(lengths)), "saved", lengths[saved])
        pair = rows(witness)
        print("Saved pair", pair, [sum(LINE[i-1]**3 for i in part) % 100000 for part in pair])
    observed = Counter()
    for line in windows:
        state = direct(line, k)
        assert state == results[normalized(line, k)]
        observed[state] += 1
    print("Windows", sorted(observed.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    lines = [line for panel in runs() for line in panel]
    assert len(lines) == 596 and LINE in lines
    for width in (5, 6, 7):
        check(width, Path(argv[1]), lines)
