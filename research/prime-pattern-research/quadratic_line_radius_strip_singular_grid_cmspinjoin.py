"""Fixed-label spin joins versus integer words, cyclic positions and cone walks."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    closed_walks, graph, matmul, mobius, reversed_product, target,
)
from quadratic_line_radius_strip_singular_grid_cmgram import coordinates


def signed(x):
    assert x % 2
    return x if x % 4 == 1 else -x


def raw_labels(length):
    bound = 4 << length
    for y in range(1, isqrt(bound-1)+1, 2):
        yield signed(y), bound-y*y


def spin(half, odd):
    t, a, b = (-1, 3, 1) if odd else (2, 0, 0)
    for sign in reversed(half):
        numerator = -2*t-3*a-5*b if sign == -1 else -2*t+a-b
        assert numerator % 4 == 0
        c = numerator//4
        if sign == -1:
            t, a, b = -c-2*t, 3*c+2*a, c+2*b
        else:
            t, a, b = -5*c-2*t, -5*c+2*a, c+2*b
    if t % 4 == 3:
        t, a, b = -t, -a, -b
    assert t % 4 == a % 4 == 1 and b % 4 == 3
    assert (a-b) % 8 == 6
    return t, a, b


@cache
def palindromes(length):
    data = {}
    middle = (-1,) if length % 2 else ()
    for half in product((-1, 1), repeat=length//2):
        word = half+middle+half[::-1]
        matrix = reversed_product(word)
        triple = spin(half, length % 2)
        assert triple[0]**2 == sum(matrix[i][i] for i in range(3))+(1 << length)
        assert triple not in data
        data[triple] = word, matrix
    expected = set()
    for t, delta in raw_labels(length):
        for b in range(1, isqrt(2*delta//5)+1, 2):
            rem = 2*delta-5*b*b
            a = isqrt(rem)
            if a*a == rem:
                expected.add((t, signed(a), -signed(b)))
    assert set(data) == expected
    return data


@cache
def ideal_count(g):
    def character(d):
        if d % 5 == 0:
            return 0
        return 1 if d % 20 in (1, 3, 7, 9) else -1

    result = 0
    for d in range(1, isqrt(g)+1, 2):
        if g % d == 0:
            result += character(d)
            if d*d != g:
                result += character(g//d)
    return result


def arithmetic(p, q, stats):
    counts = Counter()
    for t, left in raw_labels(p):
        for s, right in raw_labels(q):
            stats["raw label pairs"] += 1
            product_norm = left*right
            limit = isqrt(product_norm//80)
            stats["cross trials"] += limit+1
            for c in range(limit+1):
                rem = product_norm-80*c*c
                root = isqrt(rem)
                if root*root != rem:
                    continue
                m = -signed(root)
                z = (t*s-m)//2
                assert z % 4 == (3 if q == 1 else 1)
                delta = (4 << (p+q))-z*z
                assert delta == (t*t << q)-z*t*s+(s*s << p)+20*c*c
                g = gcd(left, right, m, 4*c)
                assert delta % g == 0 and g % 5
                count = ideal_count(g)
                if c:
                    assert count % 2 == (isqrt(g)**2 == g)
                    stats["drop gcd errors"] += (count % 2 == 0)
                    stats["zero multiplicities"] += count == 0
                else:
                    assert count % 2 == 0
                    count //= 2
                    stats["double commuting errors"] += count % 2
                if count:
                    counts[t, s, z] = count
    return counts


def compare(p, q, stats):
    left, right = palindromes(p), palindromes(q)
    h = max(2, min(p, q, 5))
    size = 1 << h
    width = 2*size
    modulus = 4*width
    logs = {pow(5, j, modulus): j for j in range(width)}
    labels = {target(u, p+q, modulus): j for u, j in logs.items()}
    rows = mobius(h)
    _, mapped, kernel = coordinates(size, logs)

    @cache
    def position(word):
        state = 0
        for sign in word:
            state = rows[state][sign == 1][0]
        initial = state
        total = 0
        for sign in word:
            state, step = rows[state][sign == 1]
            total += step
        assert state == initial
        return mapped[state], total

    actual = Counter()
    for (t, a, b), (word, first) in left.items():
        for (s, x, y), (other, second) in right.items():
            matrix = matmul(first, second)
            label = sum(matrix[i][i] for i in range(3))+(1 << (p+q))
            z = isqrt(label)
            assert z*z == label
            z = -signed(z) if q == 1 else signed(z)
            assert 4*z == 2*t*s-a*x-5*b*y
            assert (a*y-b*x) % 8 == 0
            assert (a*y == b*x) == (word+other == other+word)
            if a*y == b*x and gcd(p, q) == 1:
                assert 1 not in word+other
            stats["word pairs"] += 1
            stats["reverse sign errors"] += (2*t*s-a*x+5*b*y)**2 != 16*label
            actual[t, s, z] += 1
            if min(p, q) >= h:
                i, u = position(word)
                j, v = position(other)
                assert (u+v+kernel[(i-j) % size]) % width == labels[label % modulus]
                stats["kernel slots"] += 1
    computed = arithmetic(p, q, stats)
    assert computed == actual
    stats["occupied triples"] += len(actual)
    parity = 0
    for (_, _, z), count in computed.items():
        parity ^= (count % 2) << labels[z*z % modulus]
    even_mask = sum(1 << i for i in range(0, width, 2))
    assert parity == (closed_walks(graph(h), p+q)[-1] & even_mask)
    stats["even slots"] += width//2
    stats["one slots"] += parity.bit_count()


if __name__ == "__main__":
    earlier = tuple(product((2, 4, 6), (1, 3, 5)))
    fresh = ((8, 5), (6, 9), (10, 7), (8, 9), (10, 9), (10, 11))
    joint = Counter()
    for pairs in (earlier, fresh):
        stats = Counter()
        for p, q in pairs:
            compare(p, q, stats)
        print("Length pairs", len(pairs), dict(stats))
        joint.update(stats)
    for control in ("drop gcd errors", "reverse sign errors", "double commuting errors"):
        assert joint[control]
