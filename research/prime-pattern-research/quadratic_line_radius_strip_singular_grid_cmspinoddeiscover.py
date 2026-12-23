"""Count live signed-shell prefixes and certify uniform affine coverage."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import (
    coordinates, dot, lattice, real_multiple, round_coset, tangent,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import K


def rotate(w):
    a, b, c, d = w
    return -b, a, -d, c


def witness(r, x, y, mod, odd, residue, center):
    """Nearest-plane witness after imposing an arbitrary odd tuple by CRT."""
    origin, basis = lattice(r, x, y, mod)
    inverse = pow(mod**2, -1, odd)
    offset = []
    for low, high, wanted, anchor in zip(r, origin, residue, center):
        value = low+mod*high
        value += mod**2*((wanted-value)*inverse % odd)
        offset.append(value-anchor)
    for u in basis:
        for v in basis:
            assert dot(rotate(u), v) % mod == 0
    stride = mod*odd
    error, squares = round_coset(r, mod, basis, offset, stride)
    answer = tuple(a+b for a, b in zip(center, error))
    xx, yy, _ = coordinates(answer)
    assert (xx-x) % mod**2 == (yy-y) % mod**2 == 0
    assert all((a-b) % mod == (a-c) % odd == 0 for a, b, c in zip(answer, r, residue))
    assert 4*dot(error, error) <= stride**2*sum(squares)
    return error, squares


def shortest(r, mod):
    """Exhaust the homogeneous module modulo mod, using centered representatives."""
    vectors = set()
    for i, j in product(range(mod), repeat=2):
        vec = tuple((v+mod//2) % mod-mod//2 for v in real_multiple(r, i, j))
        assert tangent(r, vec, mod)
        vectors.add(vec)
    assert len(vectors) == mod**2
    return min(dot(v, v) for v in vectors if any(v))


def kernels():
    for mod in (4, 8, 16):
        groups = defaultdict(Counter)
        lengths = {}
        for r in product(range(mod), repeat=4):
            x, y, _ = coordinates(r)
            if x % 4 != 1 or y % 2:
                continue
            _, basis = lattice(r, x, y, mod)
            key = tuple(tuple(v) for v in basis)
            if key not in lengths:
                lam2 = shortest(r, mod)
                error, squares = witness(r, x+mod, y-mod, mod, 15, (0, 2, 1, 4),
                                         (3*mod, -mod, 2, 1))
                assert squares[-1]*lam2 <= mod**2
                assert dot(error, error)*lam2 <= 4*15**2*mod**4
                lengths[key] = lam2
            groups[x % mod, y % mod][lengths[key]] += 1
        for hist in groups.values():
            assert sum(hist.values()) == 3*mod**2//2
            for length2 in hist:
                count = sum(n for v, n in hist.items() if v <= length2)
                assert count*2 <= 3*(1 << 12)*length2**2
        print("Modulus, targets, kernels, min/max squared lengths", mod, len(groups),
              len(lengths), min(lengths.values()), max(lengths.values()))


def probes():
    rng = Random(32017)
    for l in (8, 16, 24, 64):
        mod = 1 << l
        total = 0
        while total < 12:
            r = tuple(rng.randrange(mod) for _ in range(4))
            x, y, _ = coordinates(r)
            if x % 4 != 1 or y % 2:
                continue
            odd = rng.choice((3, 15, 101, 65535))
            x += mod*rng.randrange(mod)
            y += mod*rng.randrange(mod)
            goal = tuple(rng.randrange(-mod**2, mod**2) for _ in range(4))
            residue = tuple(rng.randrange(odd) for _ in range(4))
            witness(r, x, y, mod, odd, residue, goal)
            total += 1
        print("Arbitrary targets and odd residues", l, total)


def shell(k, d, s, levels):
    height, modulus, stride = 1 << k, 1 << d, 1 << (k-s)
    assert stride >= modulus and 2*max(levels) <= d
    bound = isqrt(4*height//3)
    pairs = defaultdict(list)
    for a, b in product(range(-bound, bound+1), repeat=2):
        n = a*a-a*b+b*b
        if n < height and n % 2:
            pairs[n].append((a, b))
    loose = {l: defaultdict(set) for l in levels}
    final = {l: defaultdict(set) for l in levels}
    tuples = Counter()
    for u in pairs:
        for v in pairs:
            y = u+v
            if y % 3 == 0 or not height//4 <= y < height:
                continue
            for a, b in pairs[u]:
                for c, f in pairs[v]:
                    x = 2*a*c-a*f-b*c+2*b*f+v-u
                    if x % 4 != 1:
                        continue
                    actual = (2*y*y-x*x+1) % (2*modulus) == modulus
                    if actual:
                        tuples[x % stride, y] += 1
                    for l in levels:
                        m = 1 << l
                        r = (a % m, b % m, c % m, f % m)
                        loose[l][x % (m*m), y % (m*m)].add(r)
                        if actual:
                            final[l][x % stride, y].add(r)
    series = factor(height//2-1)
    stats = {l: Counter() for l in levels}
    for y in range(height//4, height, 2):
        if not y % 3:
            continue
        terms = coefficients(series, y)[0]
        for x in range(1, stride, 4):
            if (2*y*y-x*x+1) % (2*modulus) != modulus:
                continue
            hits = sum(n for j, n in terms.items() if (4*j+1-x) % stride == 0)
            assert tuples[x, y] == 12*hits
            for l in levels:
                m = 1 << l
                active = loose[l][x % (m*m), y % (m*m)]
                genuine = final[l][x, y]
                assert genuine <= active
                assert all((coordinates(r)[0]-x) % m == (coordinates(r)[1]-y) % m == 0
                           for r in active)
                row = stats[l]
                row["starts"] += 1
                row["all"] += 3*m*m//2
                row["relaxed"] += len(active)
                row["terminal"] += len(genuine)
                row["tuples"] += 12*hits
                row["empty"] += hits == 0
                row["odd"] += hits % 2
    for l, row in stats.items():
        assert row["starts"] == height**2//(4*modulus*(1 << s))
        print("k, d, s, l", k, d, s, l, dict(row))


def prices():
    for gap, odd_bits in ((128, 16), (131072, 131072)):
        l = K//3-gap
        b = l//2-32
        assert l % 2 == 0 and l-b-1 >= 3
        bad = 12+4*b-2*l
        delta = 2+odd_bits+2*l-b-K//2
        assert bad <= -116 and delta <= -142
        assert 2*l-6 > 75
        print("l, bad exponent, relative radius exponent, orbit lower exponent",
              l, bad, delta, 2*l-6)
    assert 2+2+2*(K//3-128)-((K//3-128)//2-32)-K//2+5 <= -151
    assert 6*2**24*(1 << 3) < 1 << 30
    # For p>=2^12 the maximum of (e+1)*p^(-e/20) is at e=0 or 1.
    assert 3**20 < 2**32
    assert F(2*K+1, 20) + 2*(4*(1 << 12)+(1 << 19)) + 30 < 18_000_000


if __name__ == "__main__":
    kernels()
    probes()
    shell(6, 4, 2, (2,))
    shell(7, 4, 2, (2,))
    shell(8, 6, 2, (2, 3))
    shell(9, 6, 2, (2, 3))
    prices()
