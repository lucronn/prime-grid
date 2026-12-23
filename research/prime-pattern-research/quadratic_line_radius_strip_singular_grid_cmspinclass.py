"""Root counts before binary reduction, with an independent all-class comparison."""
from collections import Counter
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinjoin import palindromes, raw_labels, spin
from quadratic_line_radius_strip_singular_grid_cmspintheta import (
    prime_powers, reduced, roots_minus_five, split_classes, work,
)


def root_counts(delta, c, stats):
    h = delta-20*c*c
    actual = Counter()
    for g in range(1, isqrt(h)+1, 2):
        if h % (g*g):
            continue
        r = h//(g*g)
        assert r % 4 == 3
        images = Counter()
        for y in roots_minus_five(r):
            if gcd(g, c) > 1:
                stats["forbidden roots"] += 1
                continue
            b = 2*c*y % r
            if b % 2 == 0:
                b -= r
            images[b] += 1
        for b, count in images.items():
            last, rem = divmod(b*b+delta, 4*r)
            assert rem == 0 and gcd(r, b, last) == 1
            form = reduced(r, b, last)[0]
            if c == 0:
                assert count % 2 == 0 and form[0] == 1
                count //= 2
                stats["zero correction"] += count
            else:
                stats["extra equal images"] += count-1
            actual[form] += count
    return actual


def words(n, stats):
    expected = Counter()
    ordinary = Counter()
    for q in range(1, n, 2):
        p = n-q
        for (t, a, b), (word, _) in palindromes(p).items():
            for (s, x, y), (other, _) in palindromes(q).items():
                z, u, v = spin(word[p//2:]+other[:q//2], True)
                assert (-4 if q == 1 else 4)*z == 2*t*s-a*x-5*b*y
                c = abs(a*y-b*x)//8
                stats["words"] += 1
                ordinary[q, z, c] += 1
                if gcd(u, v) == 1:
                    expected[q, z, c] += 1
                    stats["primitive"] += 1

    stats["ordinary bit changes"] += sum(
        (value-expected[key]) % 2 for key, value in ordinary.items()
    )

    for z, delta in raw_labels(n):
        targets = split_classes(n, z)
        for c in range(isqrt((delta-1)//20)+1):
            counts = root_counts(delta, c, stats)
            for form, requests in targets.items():
                for q, _ in requests:
                    assert counts[form] == expected.pop((q, z, c), 0)
                    stats["coefficient checks"] += 1
    assert not expected


def all_classes(delta):
    for a in range(1, isqrt(delta//3)+1):
        for b in range(-a+1, a+1):
            c, rem = divmod(b*b+delta, 4*a)
            if rem == 0 and a <= c and (a < c or b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


def compare(delta, stats):
    histogram = Counter()
    for c in range(isqrt((delta-1)//20)+1):
        histogram.update(root_counts(delta, c, stats))
    factors = prime_powers(delta)
    classes = list(all_classes(delta))
    stats["discriminants"] += 1
    stats["nonfundamental"] += any(e > 1 for _, e in factors)
    stats["residue at five"] += delta % 5 in (1, 4)
    assert sum(histogram.values()) == len(classes)*(delta % 5 in (2, 3))
    for form in classes:
        a, b, c = form
        u = next(a+b*j+c*j*j for j in range(delta) if gcd(a+b*j+c*j*j, delta) == 1)
        same = all(pow(-5*u, (p-1)//2, p) == 1 for p, _ in factors)
        number = 1 << (len(factors)-1) if same else 0
        assert histogram.pop(form, 0) == number, (delta, form, number)
        stats["classes"] += 1
        stats["occupied"] += same
        stats["mass"] += number
        stats["ignore local signs"] += not same and delta % 5 in (2, 3)
    assert not histogram


def lattice():
    # Coordinates in a basis with Gram matrix [[2,1,1],[1,2,1],[1,1,4]].
    def pairing(u, v):
        return sum(u)*sum(v)+sum(a*b for a, b in zip(u, v))+2*u[2]*v[2]

    vectors = list(product(range(-2, 3), repeat=3))
    roots = [v for v in vectors if pairing(v, v) == 2]
    fourth = [v for v in vectors if pairing(v, v) == 4]
    bases = [(x, y, z) for x, y, z in product(roots, roots, fourth)
             if pairing(x, y) == pairing(x, z) == pairing(y, z) == 1]
    assert len(roots) == 6 and len(bases) == 12
    checks = 0
    for x, y in product(product(range(2), repeat=3), repeat=2):
        if pairing(x, y) % 2 == 0:
            continue
        if pairing(x, x)*pairing(y, y) % 8:
            continue
        assert sum((pairing(root, x)**2*pairing(y, y)
                    -2*pairing(root, x)*pairing(root, y)*pairing(x, y)
                    +pairing(root, y)**2*pairing(x, x)) % 4 == 2 for root in roots) == 2
        checks += 1
    print("Roots, symmetries and ordered planes mod two", len(roots), len(bases), checks)


if __name__ == "__main__":
    lattice()
    for bounds in ((7, 511), (519, 2047)):
        sample = Counter()
        for delta in range(bounds[0], bounds[1]+1, 8):
            if delta % 5:
                compare(delta, sample)
        print("All classes", bounds, dict(sample))
    for lengths in ((3, 5, 7, 9, 11), (13,)):
        sample = Counter()
        for n in lengths:
            words(n, sample)
        print("Signed splits", lengths, dict(sample))
    print("Local work", dict(work))
