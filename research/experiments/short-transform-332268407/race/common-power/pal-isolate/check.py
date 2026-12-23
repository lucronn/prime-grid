"""Palindrome words, modular square roots and exact four-dimensional reduction."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def state(word):
    a, b, c, d = 1, 1, 1, 1
    for s in word:
        a, b, c, d = a+2*s*d, a-2*s*d, b, c
    return a, b, c, d


def modulus(h, x):
    n = (1 << (2*h+3))-x*x
    t = (-x * pow(1 << (h+1), -1, n)) % n
    assert (t*t-2) % n == 0
    return n, t


def extract(word):
    h = len(word)
    a, b, c, d = state(word)
    C = (a-b)//2
    D = ((a+b)//2-c)//2
    x = 2*C*d+c*c+2*D*D+4*c*D
    n, t = modulus(h, x)
    u, v = (C+t*d) % n, (c+t*D) % n
    g = gcd(n, u, v)
    assert n % (g*g) == 0
    m = n//(g*g)
    root = -(u//g)*pow(v//g, -1, m) % m
    assert (root*root+2+t) % m == 0
    return x, n, g, root


def gram(h, x, n, rows):
    u = 1 << (h+2)
    form = [
        (u, -2*x, 0, 0), (-2*x, 2*u, 0, 0),
        (0, 0, 2*u-2*x, 2*u-4*x), (0, 0, 2*u-4*x, 4*u-4*x),
    ]
    products = [[sum(a*b for a, b in zip(row, f)) for f in form] for row in rows]
    entries = [[sum(a*b for a, b in zip(row, p)) for p in products] for row in rows]
    assert all(v % n == 0 for row in entries for v in row)
    return [[v//n for v in row] for row in entries]


def orthogonalize(G):
    mu = [[Fraction(0)]*4 for _ in range(4)]
    lengths = []
    for i in range(4):
        for j in range(i):
            residual = G[i][j] - sum(mu[i][s]*mu[j][s]*lengths[s] for s in range(j))
            mu[i][j] = Fraction(residual, lengths[j])
        lengths.append(G[i][i] - sum(mu[i][s]**2*lengths[s] for s in range(i)))
    return mu, lengths


def shortest(h, x, g, root):
    n, t = modulus(h, x)
    assert n % (g*g) == 0 and (root*root+2+t) % (n//(g*g)) == 0
    period = n//g
    rows = [[2*period, 0, 0, 0]]
    for d, c, D in ((1, 0, 0), (0, g, 0), (0, -t % g, 1)):
        offset = -(t*d+root*(c+t*D))*pow(2, -1, period) % period
        rows.append([2*offset, d, c, D])

    # Exact size reduction and Lovasz check with delta = 19/20.
    k = 1
    mu, lengths = orthogonalize(gram(h, x, n, rows))
    while k < 4:
        for i in range(k-1, -1, -1):
            q = round(mu[k][i])
            if q:
                rows[k] = [a-q*b for a, b in zip(rows[k], rows[i])]
                mu, lengths = orthogonalize(gram(h, x, n, rows))
        if lengths[k] >= (Fraction(19, 20)-mu[k][k-1]**2)*lengths[k-1]:
            k += 1
        else:
            rows[k], rows[k-1] = rows[k-1], rows[k]
            k = max(1, k-1)
            mu, lengths = orthogonalize(gram(h, x, n, rows))
    assert lengths == [2, 4, 4, 4]
    assert not any(any(row) for row in mu)
    return rows[0]


def invert(h, x, g, root):
    C, d, c, D = shortest(h, x, g, root)
    sign = (-1)**h
    if (d-sign) % 4:
        C, d = -C, -d
    if (c+sign) % 4:
        c, D = -c, -D
    a, b = c+2*D+C, c+2*D-C
    reversed_word = []
    for j in range(h, 0, -1):
        prior_d = (a-b)//4
        desired = 1 if j <= 2 else (-1)**(j-1)
        s = 1 if (prior_d-desired) % 4 == 0 else -1
        reversed_word.append(s)
        a, b, c, d = (a+b)//2, c, d, s*prior_d
    assert (a, b, c, d) == (1, 1, 1, 1)
    return tuple(reversed(reversed_word))


def verify():
    words = primitive = classes = layers = roots = inversions = collisions = 0
    for h in range(2, 7):
        found = defaultdict(dict)
        for word in product((-1, 1), repeat=h):
            words += 1
            x, n, g, root = extract(word)
            first, b, c, d = state(word + word[::-1])
            assert first == x and gcd(b, c, d) == g
            primitive += int(g == 1)
            orbit = found[x, g]
            assert root not in orbit and n//(g*g)-root not in orbit
            orbit[root] = word
            a, b, c, d = state(word)
            ra, rb, rc, rd = state(word[::-1])
            assert a == ra and gcd(b, c, d) == gcd(rb, rc, rd)
        limit = isqrt(1 << (2*h+3))
        for x in range(-limit+(5+limit) % 8, limit+1, 8):
            classes += 1
            n, t = modulus(h, x)
            for g in range(1, isqrt(n)+1, 2):
                if n % (g*g):
                    continue
                layers += 1
                m = n//(g*g)
                direct = {r for r in range(m) if (r*r+2+t) % m == 0}
                roots += len(direct)
                orbit = found[x, g]
                assert direct == set(orbit) | {m-r for r in orbit}
                if h <= 4 or g > 1:
                    for r, word in orbit.items():
                        for value in (r, m-r):
                            assert invert(h, x, g, value) == word
                            inversions += 1
                if len(orbit) > 1:
                    r, s = list(orbit)[:2]
                    assert gcd(m, r-s)*gcd(m, r+s) == m
                    assert 1 < gcd(m, r-s) < m
                    collisions += 1
    print(dict(words=words, primitive=primitive, classes=classes, roots=roots,
               layers=layers, inversions=inversions, collisions=collisions))

    # A larger primitive instance supplied by height, index and root.
    h = 64
    word = tuple(1 if i.bit_count() % 2 else -1 for i in range(h))
    x, n, g, root = extract(word)
    assert g == 1
    assert invert(h, x, g, root) == word
    print(dict(h=h, x=x, n=n, root=root))


if __name__ == "__main__":
    verify()
