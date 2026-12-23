"""Annihilation by distinct primes and the class-three correction at 2^s."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_ray import (
    form, lift, ray, solve, stock, symbols,
)
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from structure import primes_through


def threshold(s):
    d = (1 << (s-3))-1
    h = 1+d//2
    denominator = 3*d + d-d.bit_count() + d*((2*d+3).bit_length()-1)
    blocks = (h+5)//6 + (h+1)//6
    return (1+denominator)*blocks


def hecke():
    cutoff = 128
    mask = (1 << (cutoff+1))-1
    limit = 101*cutoff
    squares = [v*v for v in range(1, isqrt(limit)+1, 2) if v % 3]
    powers = [1]
    for d in range(1, 33):
        value = 0
        for square in squares:
            value ^= powers[-1] << square
        powers.append(value & ((1 << (limit+1))-1))
    counts = Counter()
    for p in primes_through(101):
        if p <= 3:
            continue
        for d in range(1, 33):
            if d % 3 == 0:
                continue
            image = 0
            for i in range(1, cutoff+1):
                bit = (powers[d] >> (i*p)) & 1
                if i % p == 0:
                    bit ^= (powers[d] >> (i//p)) & 1
                image |= bit << i
            for e in range(1, d):
                if (e & -e) != (d & -d) or e % 3 != p*d % 3:
                    continue
                if (image >> e) & 1:
                    image ^= powers[e] & mask
            counts[p % 3, p <= 47] += 1
            assert image == 0
    print("Lower-power controls (residue, initial)", dict(counts))


def residues(s):
    """Odd embedding of r and a discrete coordinate in the small signed group."""
    m = 1 << (s-1)
    size = m//4
    r = 1
    for exponent in range(2, s):
        step = 1 << (exponent-1)
        if (r*r-r+8) % (2*step):
            r += step
    assert (r*r-r+8) % m == 0
    z = pow(r, pow(3, -1, 2*size), m)
    assert pow(z, 3, m) == r
    signed = {}
    value = 1
    for i in range(size):
        signed[value] = signed[-value % m] = i
        value = 5*value % m
    assert len(signed) == 2*size
    return z, 4*pow(r, -1, m) % m, signed


def rotate(bits, shift, size):
    return ((bits << shift) & ((1 << size)-1)) | (bits >> (size-shift))


def correction(items, s, group):
    """Parity set of 8b-x² for x²+31y²=8b. Keep just three packed rows."""
    z, coefficient, signed = group
    modulus = 1 << (s-1)
    size = modulus//4
    rows = [0, 1 << signed[z], 0]
    b = 1
    for q, u, v in items:
        b = b*q % modulus
        plus = z*(u+coefficient*v) % modulus
        minus = q*pow(plus, -1, modulus) % modulus
        rows = [rotate(rows[i-1], signed[plus], size)
                ^ rotate(rows[(i+1) % 3], signed[minus], size) for i in range(3)]
    result = set()
    bits = rows[0]
    while bits:
        index = (bits & -bits).bit_length()-1
        odd = pow(5, index, modulus)
        x = (odd+2*b*pow(odd, -1, modulus)) % modulus
        label = (8*b-x*x) % (2*modulus)
        result.symmetric_difference_update([label])
        bits &= bits-1
    return result


def reduce_set(values, s, j=0):
    modulus = 1 << s
    scale = pow(31, 2*j, modulus)
    out = set()
    for value in values:
        out.symmetric_difference_update([value*scale % modulus])
    return out


def tiny_products():
    forms = {}
    for u in range(-19, 20, 2):
        for v in range(-9, 10, 2):
            q = form(u, v)
            if q <= 251 and q != 31 and fmpz(q).is_prime():
                forms[q] = (q, u, v)
    for count in (2, 3, 4):
        for primes in combinations(sorted(forms), count):
            b = prod(primes)
            if b % 3 == 1 and b < (500_000 if count == 4 else 50_000):
                yield b, [forms[q] for q in primes]


def correction_checks():
    groups = {s: residues(s) for s in range(4, 11)}
    stats = Counter()
    products = dict(tiny_products())
    for b, items in products.items():
        stats[len(items)] += 1
        actual = []
        for y in range(1, isqrt(8*b//31)+1):
            x2 = 8*b-31*y*y
            if isqrt(x2)**2 == x2:
                actual.append(31*y*y)
        for s, group in groups.items():
            predicted = correction(items, s, group)
            for j in (1, 2):
                lifted = reduce_set(actual, s, j)
                assert reduce_set(predicted, s, j) == lifted
                stats["corrections"] += 1
                stats["missed permutation"] += lifted != predicted
    print("Small norm checks", dict(stats))
    return products


def row_checks(products):
    stats = Counter()
    for j, choices in [(1, [205, 295, 355, 565, 133, 505, 535, 679]), (2, [205, 133])]:
        for b in choices:
            A = 8*b*31**(2*j)
            marks = set()
            for w in range(1, isqrt(A-1)+1, 2):
                if gcd(w, 93) != 1:
                    continue
                label = A-w*w
                if divisor_mark(label):
                    marks.symmetric_difference_update([label % 1024])
                    stats["prime" if fmpz(label).is_prime() else "extra"] += 1
                stats["visits"] += 1
            predicted = correction(products[b], 10, residues(10))
            for s in range(4, 11):
                mismatch = reduce_set(marks, s) != reduce_set(predicted, s, j)
                assert not mismatch or s > 4
                stats[s] += mismatch
    print("Full primitive rows and correction-only misses", dict(stats))


def candidate(items, mask, cap, groups):
    chosen = [row for i, row in enumerate(items) if mask >> i & 1]
    inert = sum(q % 3 == 2 for q, _, _ in chosen)
    b = prod(q for q, _, _ in chosen)
    assert b % 3 == 1 and prod(ray(q, u) for q, u, _ in chosen) == 1
    j = lift(b)
    s = max(s for s in range(4, cap+1) if threshold(s) <= inert)
    answer = correction(chosen, s, groups[s])
    path = []
    for depth in range(4, s+1):
        labels = reduce_set(answer, depth, j)
        path.append((len(labels), int(2**depth-1 in labels)))
    assert path[0] == (1, 1)
    return b, (len(chosen), inert, b.bit_length(), b % 10**12, j, s), path


def wheel_tests():
    groups = {s: residues(s) for s in range(4, 9)}
    for bound in (1024, 4096, 16384):
        wheel = [p for p in primes_through(bound) if p not in (2, 31)]
        dim = len(wheel)+1
        items = stock(dim+66)
        columns, target = symbols(items, wheel)
        original, used = solve(columns, dim, target)
        variations = []
        if bound == 16384:
            for i in range(used, used+6):
                changed, _ = solve(columns, dim, target ^ columns[i])
                variations.append(original ^ changed ^ (1 << i))
        for attempt in range(1 << len(variations)):
            mask = original
            for i, kernel in enumerate(variations):
                if attempt >> i & 1:
                    mask ^= kernel
            b, info, path = candidate(items, mask, 8, groups)
            if not attempt:
                print("Original", bound, info, path)
            if len(path) >= 4 and all(bit for _, bit in path[:4]):
                assert all(pow(8*b, (p-1)//2, p) == p-1 for p in wheel if p != 3)
                print("First success", bound, attempt+1, info, path)
                break
        else:
            print("Completed without full path", bound, attempt+1)


if __name__ == "__main__":
    print("Depth and inert threshold", [(s, threshold(s)) for s in range(4, 15)])
    hecke()
    small = correction_checks()
    row_checks(small)
    wheel_tests()
