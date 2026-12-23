"""Even pure-coordinate addresses versus rotated odd-palindrome traces."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import raw_labels, spin


def image(word):
    return word[:0:-1]+(-word[0],)


def branch_state(word):
    steps = list(word)
    steps[0] *= -1
    steps[-1] *= -1
    x, u, v = 1, -1, -1
    for sign in steps:
        x, u, v = x+2*sign*(v-3*u), sign*v, 2*sign*(v-u)-x
    return x, 2*u+v, 2*u-v


def labeled(k, stats):
    words = list(product((-1, 1), repeat=k))
    even = {word: spin(word, False) for word in words}
    odd = {word: spin(word, True) for word in words}
    counts = Counter()
    projected = Counter()
    assert {image(word) for word in words} == set(words)
    for word, (t, a, b) in even.items():
        half = image(word)
        z, r, w = odd[half]
        assert branch_state(word) == (z, r, w)
        assert z == a and gcd(r, w) == gcd(t, b)
        assert 2*t*t+5*b*b == (8 << (2*k))-a*a
        counts[a, gcd(t, b)] += 1
        projected[a % (4 << k)] += 1
        stats["word pairs"] += 1
        stats["wrong flip"] += a != odd[word[::-1]][0]
        stats["no reversal"] += a != odd[word[:-1]+(-word[-1],)][0]
        stats["wrong content"] += gcd(t, b) != gcd(a, b)
        stats["wrong coordinate"] += a != t
        y, rem = divmod(t+b, 4)
        assert rem == 0
        h = 5*b-2*t
        assert h % 4 == 1 and h*h+160*y*y == 7*((8 << (2*k))-a*a)
        j = next((i for i, sign in enumerate(reversed(half)) if sign == 1), k)
        if y:
            assert j == (y & -y).bit_length()-1
            stats["proper runs"] += 1
        else:
            assert j == k
            stats["axes"] += 1
        for i in range(k):
            other = word[:i]+(-word[i],)+word[i+1:]
            difference = a-even[other][1]
            assert (difference % 8 == 0) == (i == k-1)
            stats["one-bit comparisons"] += 1

    # Disjoint free left and right words with two shared central letters.
    if k >= 4:
        for s in range(1, k-2):
            for w in words:
                if w[s-1] == 1 or w[s+2] == 1:
                    continue
                x = w[:s-1]+(1,)+w[s:]
                y = w[:s+2]+(1,)+w[s+3:]
                xy = x[:s+2]+(1,)+x[s+3:]
                det = even[w][1]*even[xy][1]-even[x][1]*even[y][1]
                assert det % 64 == 32
                stats["two-letter gap minors"] += 1

    expected = Counter()
    for z, delta in raw_labels(2*k+1):
        for v in range(1, isqrt(delta//5)+1, 2):
            square = (delta-5*v*v)//2
            root = isqrt(square)
            if root*root == square:
                expected[z, gcd(root, v)] += 1
        stats["raw traces"] += 1
    assert counts == expected
    assert counts == Counter((z, gcd(r, w)) for z, r, w in odd.values())
    stats["occupied low bins"] += len(projected)
    stats["colliding bins"] += sum(v > 1 for v in projected.values())


if __name__ == "__main__":
    for start, end in ((1, 8), (9, 12)):
        totals = Counter()
        for k in range(start, end+1):
            labeled(k, totals)
        print("Heights", start, end, dict(totals))
