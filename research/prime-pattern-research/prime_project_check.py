"""Finite-field, support, affine assignment and input-reconstruction controls."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations
from math import comb, prod
from operator import xor

from prime_cube_compact import Circle, artin_schreier_basis, decode
from prime_project_sieve import loss, padded
from theta_decode import Field


class F32(Field):
    def __init__(self):
        self.degree, self.modulus, self.order = 5, 0b100101, 31
        assert len({self.power(2, j) for j in range(31)}) == 31


def inverse_tag(field, u):
    return field.power(u, pow(3, -1, field.order))


def solve(field, s, z):
    """Recover a full lift in first-address coordinates, or reject it."""
    if not s:
        return (0,) if not z else ()
    w = 1 ^ field.mul(z, field.inverse(field.power(s, 3)))
    h, v = 0, w
    for _ in range((field.degree+1)//2):
        h ^= v
        v = field.power(v, 4)
    if field.mul(h, h) ^ h != w:
        return ()
    a = field.mul(s, h)
    return tuple(sorted((a, a ^ s)))


def spaces(q, d):
    if d == 1:
        for a in range(1, q):
            yield (0, a)
    else:
        for a, b in combinations(range(1, q), 2):
            if a ^ b > b:
                yield (0, a, b, a ^ b)


def polar(field, a, b, power):
    return field.mul(field.power(a, power-1), b) ^ field.mul(field.power(b, power-1), a)


def field_panel(field):
    size = field.order+1
    if size <= 32:
        xs = range(size)
    else:
        xs = (0, 1, 2, 3, 7, 31, 32, 33, size//3, size//2-1, size//2,
              size//2+1, size-3, size-2, size-1)
    u = {x: field.power(x, 3) for x in xs}
    cub = {a: field.power(a, 3) for a in u.values()}
    assert all(inverse_tag(field, a) == x for x, a in u.items())
    lookup = {}
    groups = defaultdict(list)
    for x, y in combinations(xs, 2):
        a, b = u[x], u[y]
        s, z = a ^ b, cub[a] ^ cub[b]
        assert (s, z) not in lookup
        lookup[s, z] = tuple(sorted((a, b)))
        groups[s].append((x, y))
    if size <= 32:
        assert len(groups) == size-1
        for s in range(size):
            for z in range(size):
                expected = lookup.get((s, z), (0,) if not s and not z else ())
                assert solve(field, s, z) == expected
    for (s, z), pair in lookup.items():
        assert solve(field, s, z) == pair
        if size > 32:
            for lift in (z ^ 1, z ^ (size//2), z ^ (size//2) ^ 1):
                roots = solve(field, s, lift)
                if roots:
                    left, right = roots
                    assert left ^ right == s
                    assert field.power(left, 3) ^ field.power(right, 3) == lift
    exceptional = checked = 0
    for pairs in groups.values():
        assert len({x ^ y for x, y in pairs}) == len(pairs)
        for a, b in combinations(pairs, 2):
            four = a+b
            assert reduce(xor, four)
            bad = 0
            for c in pairs:
                if c in (a, b):
                    continue
                six = four+c
                dep = not reduce(xor, six) or any(not reduce(xor, subset)
                                                   for subset in combinations(six, 4))
                checked += 1
                bad += dep
            exceptional = max(exceptional, bad)
            assert bad <= 9
    wrong = 0
    # A nonsingular triangular change of binary basis and a fixed translation.
    basis = [j ^ (j >> 1) for j in (1 << i for i in range(field.degree))]
    offset = size-3
    for power in (3, 9):
        linear = [field.power(a, power) ^ polar(field, offset, a, power) for a in basis]
        cross = {(i, j): polar(field, basis[i], basis[j], power)
                 for i, j in combinations(range(field.degree), 2)}
        for x in xs:
            active = [i for i in range(field.degree) if x >> i & 1]
            arg = offset ^ x ^ (x >> 1)
            raw = field.power(arg, power)
            base = reduce(xor, (linear[i] for i in active), field.power(offset, power))
            assert base ^ reduce(xor, (cross[ij] for ij in combinations(active, 2)), 0) == raw
            wrong += base != raw
    assert wrong
    print("field, full pairs, six-point checks, max exceptional, dropped-cross errors",
          size, len(lookup), checked, exceptional, wrong)


def affine_panel():
    field = Field(3)
    points = range(8)
    cube = [field.power(x, 3) for x in points]
    completions = defaultdict(Counter)
    maps = 0
    for a, b, c in permutations(range(1, 8), 3):
        if not a ^ b ^ c:
            continue
        for t in points:
            g = [t, t ^ a, t ^ b, t ^ a ^ b, t ^ c, t ^ c ^ a, t ^ c ^ b, t ^ c ^ a ^ b]
            assert sorted(g) == list(points)
            maps += 1
            # Images of 0,1,2,4 run once through all independent ordered quadruples.
            completions[tuple(g[:2])][g[2], g[4]] += 1
    assert maps == 1344 and len(completions) == 56
    for (a, b), counts in completions.items():
        assert len(counts) == 24 and set(counts.values()) == {1}
        assert all(a ^ b ^ c ^ d for c, d in counts)
    independent = dependent = false_identity = 0
    for x, y, z, w in combinations(points, 4):
        rect = not (x ^ y ^ z ^ w)
        dependent += rect
        independent += not rect
        if rect:
            assert cube[x] ^ cube[y] ^ cube[z] ^ cube[w]
            false_identity += (x ^ y) == (z ^ w)
    assert (independent, dependent, false_identity) == (56, 14, 14)
    # Actual affine preimage law of a competing pair with the true images fixed.
    inv = [cube.index(x) for x in points]
    for (a, b), counts in completions.items():
        s = cube[a] ^ cube[b]
        for z in points:
            w = inv[s ^ cube[z]]
            if z < w and a not in (z, w):
                assert counts[z, w] == 1
    print("affine maps, independent sets, identity rectangles", maps, independent, false_identity)


def masks():
    field = Field(3)
    points = range(8)
    cube = [field.power(u, 3) for u in points]
    pair_data = {}
    for s in range(1, 8):
        pair_data[s] = {cube[a] ^ cube[b]: (a, b) for a, b in combinations(points, 2)
                        if a ^ b == s}
        assert len(pair_data[s]) == 4
    panels = [(d, kernel) for d in (1, 2) for kernel in spaces(8, d)]
    assert len(panels) == 14
    short = {}
    for d, kernel in panels:
        for s, table in pair_data.items():
            for z in table:
                roots = [solve(field, s, z ^ v) for v in kernel]
                found = {p for p in roots if p}
                assert found == {p for v, p in table.items() if z ^ v in kernel}
                short[kernel, s, z] = found
                assert len(found) in (2**d, 2**(d-1))
    trials = singles = zero_pairs = permutations_checked = 0
    for mask in range(256):
        live = [a for a in points if mask >> a & 1]
        for a in live:
            for _, kernel in panels:
                if not a:
                    assert solve(field, 0, 0) == (0,)
                else:
                    assert (0, a) in short[kernel, a, cube[a]]
                singles += 1
        for a, b in combinations(live, 2):
            if not a:
                zero_pairs += len(panels)
                assert all((0, b) in short[k, b, cube[b]] for _, k in panels)
                continue
            s, z = a ^ b, cube[a] ^ cube[b]
            alternatives = [p for p in pair_data[s].values() if p[0] and p != (a, b)]
            count = sum(u in live and v in live for u, v in alternatives)
            # Count loss in sixths on each line and twelfths on each plane.
            line = plane1 = plane2 = 0
            for d, kernel in panels:
                found = short[kernel, s, z]
                priority = (0, s) in found and s in live
                h = sum(u != 0 and u in live and v in live for u, v in found)-1
                assert h >= 0
                if d == 1:
                    line += 2 if priority else h
                else:
                    plane1 += 12 if priority else 12*h//(h+1)
                    plane2 += (12*max(0, h+1-(2-priority)))//(h+1)
                trials += 1
            assert line == count+2*(s in live)
            assert 2*line <= len(live)+1
            # A plane contains three directions, any two prescribed directions once.
            assert plane1 <= 18*count-3*comb(count, 2)+36*(s in live)
            assert plane2 <= 4*comb(count, 2)+36*(s in live)
            # For the permuted graph use the complete affine orbit verified above.
            good = sum(a ^ b ^ c ^ d != 0 for c, d in permutations(live, 2)
                       if c not in (a, b) and d not in (a, b))
            assert good <= min(24, (len(live)-2)*(len(live)-3))
            assert good >= (len(live)-2)*max(0, len(live)-4)
            # Each fixed nonzero false pair contributes good/24, the singleton
            # contributes (Y-2)/6. There are two ordinary false pairs.
            expected = F(good, 24*7)+F(len(live)-2, 6*7)
            assert expected <= F((len(live)-2)*(len(live)-3), 2*6*7)+F(1, 7)
            permutations_checked += 1
    print("masked nonzero pairs, singles, zero pairs, affine frequencies",
          trials, singles, zero_pairs, permutations_checked)


def geometric():
    field = Circle(3)
    basis = artin_schreier_basis(field)
    tags = [field.power(2, i) for i in range(8)]
    sums = [a ^ b for a, b in combinations(tags, 2)]
    pairs = set(sums)-set(tags)-{field.power(2, 8)}
    assert len(pairs) == 21 and len(set(sums)) == 28
    assert all(len(decode(field, basis, s)) == 2 for s in pairs)
    assert all(len(decode(field, basis, s)) == 1 for s in set(sums)-pairs)
    checks = 0
    for d in (1, 2):
        kernels = list(spaces(64, d))
        for t in (1, 2, 3):
            cap = padded(2**d-1, t, len(pairs)-1, 63)
            for s in pairs:
                freq = Counter(sum((s ^ x) in pairs for x in k[1:]) for k in kernels)
                assert sum(loss(h, t)*count for h, count in freq.items()) <= len(kernels)*cap
                checks += len(kernels)
    print("circle supports by kernel and budget, aliases", checks, len(sums)-len(pairs))


def label_checks():
    primes = (137, 167, 263)
    product = prod(primes)
    counts = Counter()
    for h, d in ((24, 7), (34, 11), (42, 15)):
        t = 2**(h-d-2)
        for wheel in (15, 105, 1155):
            for c in (32, 128):
                y, rem = divmod(16*t, c*wheel)
                for anchor in (0, 1, 17):
                    c0 = next(x for x in range(1, 2*wheel, 2)
                              if (2**d*x-1) % 5 == 2 and (2**d*x-1) % (wheel//5) == 1)
                    kappa = c0+(-3*(rem//16)) % (2*wheel)
                    base = 2*wheel*ceildiv(3*t, 2*wheel)+c0+2*wheel*anchor
                    assert base == 3*t+kappa+2*wheel*anchor
                    for e in range(8):
                        active = [(r, 1+(j == 2)) for j, r in enumerate(primes) if e >> j & 1]
                        first = sum(product//r*b for r, b in active)
                        tail = sum(product//r*(c*y*b % r) for r, b in active)
                        delta = sum(c*y*b//r for r, b in active)
                        label = 2**d*(base+2*wheel*delta)-1
                        packed = product*base+(32*t-2*rem)*first-2*wheel*tail
                        assert product*label == (packed << d)-product
                        for p in (17, 19, 23, 29):
                            assert (label % p == 0) == (((packed << d)-product) % p == 0)
                            counts["residues"] += 1
                            wrong = ((packed+2*wheel*tail) << d)-product
                            counts["missing tail"] += (wrong % p == 0) != (label % p == 0)
                            counts["missing -P"] += (packed % p == 0) != (label % p == 0)
    assert counts["missing tail"] and counts["missing -P"]
    print("proposal checks", dict(counts))


def ceildiv(a, b):
    return (a+b-1)//b


if __name__ == "__main__":
    for field in (Field(3), F32(), Field(23)):
        field_panel(field)
    affine_panel()
    masks()
    geometric()
    label_checks()
