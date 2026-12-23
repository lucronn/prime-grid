"""Projective suffix codes and independent local witnesses for one terminal."""

from itertools import combinations, product
from math import isqrt


def pull(word):
    x, y, z = word[-1], 1, 0
    for e in reversed(word[:-1]):
        x, y, z = e*(y-3*z), 2*x, y+z
    return x, y, z


def valuation(value):
    assert value
    return (value & -value).bit_length()-1


def directions(r, forms):
    norm = 2 << (2*(r-1))
    limit = isqrt(norm)
    shell = set()
    for x in range(1, limit+1, 2):
        for z in range(1, isqrt((norm-x*x)//3)+1, 2):
            square = norm-x*x-3*z*z
            y = isqrt(square)
            if y*y == square and y % 4 == 2:
                shell.update((i*x, j*y, z) for i, j in product((-1, 1), repeat=2))
    assert shell == {(x, y, z) if z > 0 else (-x, -y, -z) for x, y, z in forms.values()}
    for p in range(2, r+2):
        modulus = 1 << p
        codes = {(x*pow(z, -1, modulus) % modulus, y*pow(z, -1, modulus) % modulus)
                 for x, y, z in forms.values()}
        assert len(codes) == 1 << min(r, p-1)
    checks = 0
    for a, b in combinations(forms, 2):
        t = next(i for i in range(r) if a[i] != b[i])
        x, y, z = forms[a]
        X, Y, Z = forms[b]
        if t == 0:
            assert valuation(x*Z-X*z) == 1
        else:
            assert valuation(y*Z-Y*z) == t+1
            assert (x*Z-X*z) % (1 << (t+2)) == 0
        checks += 1
    return checks


def prefix_nine(word, m, target):
    # Construct a terminal split with c=0 mod 9, then use the inverse matrices.
    k = m+len(word)
    e = word[-1]
    a = next(j for j in range(9) if bool(j % 3) == bool(k % 2)
             and (j*j+(target-e*j)**2-pow(4, k+1, 9)) % 9 == 0)
    b, c = (target-e*a) % 9, 0
    for h in reversed(word[:-1]):
        a, b, c = h*7*(b-3*c) % 9, 5*a % 9, 7*(b+c) % 9
    assert (a*a+b*b+3*c*c) % 9 == pow(4, m+2, 9)
    assert bool(a % 3) == (m % 2 == 0)
    return a, b, c


def local(r, forms):
    p = r+3+r.bit_length()
    m = p+2
    k = m+r
    mod = 1 << p
    target = (-1)**(k+1)*(1+(9 << (p-4)))
    for word, (x, y, z) in forms.items():
        a, b, c = prefix_nine(word, m, target)
        assert (a*x+b*y+3*c*z-target) % 9 == 0
    # For each X, a unique c residue makes any given suffix hit the target.
    roots = {s*s % (2*mod): s for s in range(3, mod, 8)}
    private = [0]*len(forms)
    witnesses = {}
    for X in range(1, mod//2, 4):
        S = roots[(-3-4*X*X) % (2*mod)]
        answers = {}
        for i, (x, y, z) in enumerate(forms.values()):
            unit = (2*x*X+y*S+3*z) % mod
            answers[unit] = i if unit not in answers else None
        for unit, i in answers.items():
            if i is not None:
                private[i] += 1
                if i not in witnesses:
                    c = target*pow(unit, -1, mod) % mod
                    assert c % 4 == (-1)**m % 4
                    witnesses[i] = (2*X*c, S*c, c)
    assert min(private) >= mod//8-r*(1 << r) > 0
    # The private submatrix must be the identity even before the test at nine.
    for i, (a, b, c) in witnesses.items():
        for j, word in enumerate(forms):
            u, v, h = a, b, c
            for e in word[:-1]:
                u, v, h = 2*v % mod, (3*h+e*u) % mod, (h-e*u) % mod
            assert ((v+word[-1]*u-target) % mod == 0) == (i == j)
    print("r, p, directions per form, min / max private", r, p, mod//8, min(private), max(private))
    return min(private) < mod//8


if __name__ == "__main__":
    checks = overlaps = 0
    for r in range(2, 8):
        forms = {word: pull(word) for word in product((-1, 1), repeat=r)}
        checks += directions(r, forms)
        overlaps += local(r, forms)
    print("Pairs, widths with overlaps", checks, overlaps)
    assert overlaps
