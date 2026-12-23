"""Finite controls for private positions in overlapping dyadic rows."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod


def bounds():
    a = 117_510_945
    assert 10*(2*a-7) > 6*(3*a)
    assert 3*(2*a-7) > 2*(332_197_929+2)
    assert 3*a-3-332_192_807 < 48_000_000-5
    assert max(bits.count(1)*bits.count(0) for bits in product(range(2), repeat=5)) == 6
    mass = 12*sum(F(1, k) for k in range(25, 128))
    assert mass < 20 and 20/(1-F(6, 2**25)) < 21
    omitted = F(20**82, factorial(82))
    assert omitted < F(1, 2**50)
    assert 7+131*81 == 10_618 and 10_618-11_294 == -676
    reserve = F(1, 3**21)-omitted-F(1, 2**676)-F(7, 2**48)
    assert reserve > F(1, 2**35)
    assert 332_192_807-2*(166_085_108-1) == 2*11_296+1
    assert 332_192_807-2*(a-1+9) == 2*48_585_450+1
    supply = 2_063_689+11_294-35
    assert supply == 2_074_948
    assert 4+1+1 < 2**(supply-1-2_074_944)
    print("sieve mass, omitted, surviving fraction lower", float(mass), float(omitted), float(reserve))


def signed(x):
    return x if x % 4 == 1 else -x


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def distances(a):
    D = 2**a
    by_label = defaultdict(list)
    by_norm = defaultdict(list)
    for A in [*range(8, 4096, 16), 8696, 50648]:
        for w in range(1, isqrt(A-1)+1, 2):
            n = A-w*w
            by_label[n].append((A, signed(w)))
            if gcd(w, A) == 1:
                for z in range(1, isqrt(n)+1, 2):
                    if n % (z*z) == 0:
                        by_norm[A, n//(z*z), n % D].append((signed(w), signed(z)))
    overlaps = defaultdict(list)
    for n, entries in by_label.items():
        for (A, w), (B, v) in combinations(entries, 2):
            assert (v+w)*(v-w) == B-A
            overlaps[A, B, n % D].append((v+w, v-w))
    cross_checks = norm_checks = 0
    for (A, B, _), points in overlaps.items():
        for (r, l), (s, k) in combinations(points, 2):
            assert valuation((r-s)*(l-k)) >= valuation(B-A)+2*a-4
            x, y = sorted((abs(r)//2, abs(s)//2))
            multiplicity = x*y//gcd(x, y)**2
            assert multiplicity*y >= 2**(2*a-6)*x
            cross_checks += 1
    for (A, p, _), points in by_norm.items():
        odd = A >> valuation(A)
        for (w, z), (v, u) in combinations(points, 2):
            value = A-w*v-p*z*u
            match = gcd(odd, w*u-v*z)
            assert gcd(match, odd//match) == 1
            assert value > 0 and value % (2**(2*a-3)*match) == 0
            assert 8*odd//match >= 2**(2*a-4)
            norm_checks += 1
    assert cross_checks and norm_checks
    print("depth, overlap pairs, norm pairs, largest groups", a, cross_checks, norm_checks,
          max(map(len, overlaps.values())), max(map(len, by_norm.values())))


def gap_checks(a):
    D = 2**a
    centers = [D**3//8-8*i for i in range(1, 65)]
    lifts = [8*5**(2*e)*31**2 for e in (1, 2)]
    centers.extend(A for A in lifts if A < D**3//8)
    triples = special = even = failures = 0
    for A in centers:
        for first in range(1, D//2, 2):
            if (A-first*first+1) % D:
                continue
            for h in (1, 2, 3, 5):
                step = h*D//2
                for w in range(first, isqrt(A-1)+1-2*step, D//2):
                    centered = []
                    count = 0
                    for position in (w, w+step, w+2*step):
                        k, rem = divmod(A-position*position+1, D)
                        assert rem == 0
                        c, r = divmod(k+D//2, D)
                        t = r-D//2
                        centered.append(t)
                        disc = t*t+4*c
                        if c and isqrt(disc)**2 == disc:
                            assert abs(t) < c <= D//8
                            count += 1
                    difference = (centered[0]-2*centered[1]+centered[2]) % D
                    if h == 2:
                        assert difference == 0
                        even += 1
                    else:
                        assert difference == D//2 and count < 3
                        triples += 1
                        special += A in lifts
                        failures += count
    assert triples and even and special
    print("gap depth, triples, powers of five, even controls, failed entries",
          a, triples, special, even, failures)


def sieve_checks():
    length = 80
    checks = 0
    for A in range(8, 128, 16):
        sets = {}
        for p in (5, 7, 11, 13):
            sets[p] = {t for t in range(p)
                       if any((A-(1+16*(3*t+i))**2) % p == 0 for i in range(3))}
            assert len(sets[p]) <= 6
        law = 0
        for size in range(5):
            for subset in combinations(sets, size):
                count = sum(all(t % p in sets[p] for p in subset) for t in range(length))
                roots = prod(len(sets[p]) for p in subset)
                assert abs(count-F(length*roots, prod(subset))) <= roots
                law += (-1)**size*count
                checks += 1
        actual = sum(all(gcd(A-(1+16*(3*t+i))**2, 5*7*11*13) == 1 for i in range(3))
                     for t in range(length))
        assert law == actual
    print("sieve subset checks", checks)


def toggle_checks():
    # Two different centers deliberately share the labels at w=61 and w=1861.
    cells = defaultdict(set)
    places = defaultdict(list)
    for b in (625, 1075):
        A = 8*b*31**2
        for w in range(1, 2000, 2):
            if gcd(w, 186*b) != 1:
                continue
            n = A-w*w
            key = b, n % 64, w*w % 15 == 1
            cells[key].add(n)
            places[n].append(key)
    shared = 8*625*31**2-61**2
    assert shared == 8*1075*31**2-1861**2 and len(places[shared]) == 2
    private = {key: [n for n in cell if len(places[n]) == 1] for key, cell in cells.items()}
    assert min(map(len, private.values())) >= 2
    for n, affected in places.items():
        changes = [n]+[next(other for other in private[key] if other != n) for key in affected]
        assert len(set(changes)) == len(changes)
        for m in (16, 32, 64):
            edits = set()
            for label in changes:
                for b, residue, wheel in places[label]:
                    edits ^= {(b, residue % m, wheel)}
            assert not edits
    print("toy cells, labels, shared labels, minimum private", len(cells), len(places),
          sum(len(keys) > 1 for keys in places.values()), min(map(len, private.values())))


if __name__ == "__main__":
    bounds()
    for depth in (4, 5, 6, 7):
        distances(depth)
    for depth in (7, 8, 9, 10):
        gap_checks(depth)
    sieve_checks()
    toggle_checks()
