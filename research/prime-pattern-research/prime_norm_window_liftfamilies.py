"""Aggregate all high lifts of a dyadic family on the guarded rank window."""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import comb, isqrt
from random import Random

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

RING = fmpz_mpoly_ctx.get(("u", "i", "d"))
U, I, D = RING.gens()
ONE = RING.constant(1)
ZERO = RING.constant(0)


def shape(degree):
    """Sum the rank triangles at degrees degree, degree-2, ... ."""
    size = comb(degree+3, 3)
    gain = comb(degree+3, 4)
    zero_degree = (degree+2)**2//4
    paired = (size-zero_degree)//2
    band = (gain-paired)//2
    return size, gain, paired, gain, band


def cutoff(r, degree, rank_bits=15):
    size, a, b, j, t = shape(degree)
    # Upper bounds on log2(9) and log2(size) and the LLL length guarantee.
    cost = 4*((r-3)*(a+b) + 4*b + rank_bits*j + 2*t)
    cost += size*(size-1 + 2*(size-1).bit_length())
    return cost//(4*(2*a+b)) + 1


def physical():
    r, k = 166096404, 110730963
    for degree in range(1, 33):
        layers = [(i, d, degree-2*d-i) for d in range(degree//2+1)
                  for i in range(degree-2*d+1)]
        assert shape(degree) == (sum(2*h+1 for _, _, h in layers),
                                 sum(h*h for _, _, h in layers),
                                 sum(h for _, _, h in layers),
                                 sum(i*(2*h+1) for i, _, h in layers),
                                 sum(d*(2*h+1) for _, d, h in layers))
    for degree in (2, 3, 4, 5, 6, 8, 16, 128, 1024):
        s = cutoff(r, degree)
        assert s <= k and 2*s <= 2*r-18
        print("degree, dimension, address, fine bits saved", degree, shape(degree)[0], s, k-s)
    s, degree = min((cutoff(r, d), d) for d in range(1, 65537))
    print("best cutoff, degree, dimension, fine bits saved", s, degree, shape(degree)[0], k-s)


@dataclass(frozen=True)
class Family:
    step: int
    half: int
    ranks: int
    jump: int
    shift: int
    x0: int
    v0: int
    target: int

    @property
    def carry(self):
        diff = self.target - value(self.x0, self.v0)
        assert diff % self.step == 0
        return diff//self.step

    @property
    def linear(self):
        return 4*self.x0+1, 18*self.v0-2

    def at(self, rank, band):
        return self.target + rank*self.jump + band*self.shift


def value(x, v):
    return 2*x*x+x + 9*v*v-2*v


def triangular_rows(case, degree):
    """Pairs in 1,V, scaled by S^(2d), with a triangular leading block."""
    s = case.step
    scale = s**(2*degree)
    l, slope = case.linear
    assert case.jump % s == case.shift % (s*s) == 0
    base = 9*(l*U - case.carry - (case.jump//s)*I)
    rhs = -18*s*U**2 - base + 9*(case.shift//s)*D
    left, right = ONE, ZERO
    yield 0, 0, (scale*ONE, ZERO)
    a, b = 1, 0
    for k in range(1, degree+1):
        # left + V*right represents (Q/S)^(k-1), scaled by S^(2k-2).
        v_left = rhs*right
        v_right = s*left - slope*right
        norm = a*a + 18*b*b
        mult = pow(norm, -1, s**(k-1)) if k > 1 else 1
        factor = s**(2*(degree-k)+1)*mult
        mixed = (factor*(a*v_left + 18*b*s*U*left), factor*(a*v_right + 18*b*s*U*right))
        mixed = (mixed[0], mixed[1] - scale*((mult*norm-1)//s**(k-1))*U**(k-1))

        left, right = s*base*left + slope*v_left, s*base*right + slope*v_right
        a, b = 9*l*a - 18*slope*b, slope*a + 9*l*b
        mult = pow(a, -1, s**k)
        factor = s**(2*(degree-k))*mult
        plain = (factor*left - scale*((mult*a)//s**k)*U**k,
                 factor*right - scale*((mult*b)//s**k)*U**(k-1))
        yield k, 0, plain
        yield k, 1, mixed


def reduction(case, degree):
    size, a, b, j, t = shape(degree)
    s, h, n = case.step, case.half, case.ranks
    scale = s**(2*degree)
    keys = [(i, d, k, flag)
            for d in range(degree//2+1)
            for i in range(degree-2*d+1)
            for k in range(degree-2*d-i+1) for flag in range(min(k, 1)+1)]
    weights = [n**i * 4**d * h**k * 9**flag for i, d, k, flag in keys]
    assert len(keys) == size
    basis = {(k, flag): [poly.to_dict() for poly in pair]
             for k, flag, pair in triangular_rows(case, degree)}
    rows = []
    for i, d, k, flag in keys:
        row = Counter()
        for h1, poly in enumerate(basis[k, flag]):
            for (u, j1, d1), c in poly.items():
                row[i+j1, d+d1, u+h1, h1] += int(c)
        assert set(row).issubset(keys)
        rows.append([row[key]*weight for key, weight in zip(keys, weights)])
    matrix = fmpz_mat(rows)
    expected = s**(2*degree*size-a) * h**(a+b) * 9**b * n**j * 4**t
    assert abs(matrix.det()) == expected
    assert expected**4 * size**(2*size) * 2**(size*(size-1)) < scale**(4*size)
    reduced, transform = matrix.lll(transform=True)
    assert abs(transform.det()) == 1 and reduced == transform*matrix
    small = []
    for row in reduced.tolist():
        if sum(abs(c) for c in row) < scale:
            assert all(c % w == 0 for c, w in zip(row, weights))
            small.append({key: int(c)//w for key, c, w in zip(keys, row, weights) if c})
    assert small
    return small, size


def specialize(poly, index):
    """Select the first nonzero Taylor coefficient at a band or rank."""
    for order in range(1+max(key[0] for key in poly)):
        result = Counter()
        for (power, *key), c in poly.items():
            if power >= order:
                result[tuple(key)] += c*comb(power, order)*index**(power-order)
        result = {key: c for key, c in result.items() if c}
        if result:
            return result, order
    raise AssertionError("zero normal form")


def spatial(poly, rank, band):
    outer = {(d, i, k, flag): c for (i, d, k, flag), c in poly.items()}
    inner, band_order = specialize(outer, band)
    coefficients, rank_order = specialize(inner, rank)
    u = fmpz_poly([0, 1])
    pair = [fmpz_poly([]), fmpz_poly([])]
    for (k, flag), c in coefficients.items():
        pair[flag] += c*u**(k-flag)
    return (*pair, band_order, rank_order)


def recover(case, poly, rank, band, stats):
    a, b, _, _ = spatial(poly, rank, band)
    l, slope = case.linear
    s, h = case.step, case.half
    target = case.at(rank, band)
    rhs = fmpz_poly([9*((target-value(case.x0, case.v0))//s), -9*l, -18*s])
    eliminant = s*a*a - slope*a*b - rhs*b*b
    assert eliminant
    hits = set()
    for root, _ in eliminant.roots():
        u = int(root)
        disc = int(slope*slope + 4*s*rhs(u))
        if disc < 0:
            continue
        delta = isqrt(disc)
        if delta*delta != disc:
            continue
        for signed in {delta, -delta}:
            j, rem = divmod(signed-slope, 18*s)
            if rem or a(u)+9*j*b(u):
                continue
            x, v = case.x0+s*u, case.v0+s*j
            assert value(x, v) == target
            if -h <= u < h and -h <= j < h:
                hits.add((rank, band, x, v))
            else:
                stats["outside clip"] += 1
    return hits


def direct(case):
    bounds = range(-case.half, case.half)
    targets = {case.at(i, d): (i, d) for i, d in product(range(case.ranks), range(4))}
    assert len(targets) == 4*case.ranks
    hits = set()
    for u, j in product(bounds, repeat=2):
        x, v = case.x0 + case.step*u, case.v0 + case.step*j
        pos = targets.get(value(x, v))
        if pos is not None:
            hits.add((*pos, x, v))
    return hits


def plant_polynomial(poly, rank, band):
    values = Counter(poly)
    for pos, root in enumerate((rank, band)):
        for _ in range(2):
            expanded = Counter()
            for key, c in values.items():
                expanded[key] -= root*c
                shifted = list(key)
                shifted[pos] += 1
                expanded[tuple(shifted)] += c
            values = expanded
    return {key: c for key, c in values.items() if c}


def audit(case, degree, expected, stats):
    small, size = reduction(case, degree)
    stats["families"] += 1
    stats["short rows"] += len(small)
    stats["all short"] += len(small) == size
    stats["multi"] += len(expected) > 1
    stats["empty"] += not expected
    poly = small[0]
    actual = set()
    for i, d in product(range(case.ranks), range(4)):
        actual.update(recover(case, poly, i, d, stats))
        stats["specializations"] += 1
    assert actual == expected
    for i, d, x, v in expected:
        u, j = (x-case.x0)//case.step, (v-case.v0)//case.step
        stats["negative x"] += x < 0
        stats["negative v"] += v < 0
        stats["off base"] += value(x, v) != case.at(i, 0)
        for row in small:
            a, b, _, _ = spatial(row, i, d)
            assert a(u)+9*j*b(u) == 0
        repeated = plant_polynomial(poly, i, d)
        a, b, outer, inner = spatial(repeated, i, d)
        assert outer >= 2 and inner >= 2 and a(u)+9*j*b(u) == 0
        stats["missed by zero specialization"] += outer > 0 or inner > 0
        assert (i, d, x, v) in recover(case, repeated, i, d, stats)
        stats["sites"] += 1
    for bit in (0, 1, 2, 4, 8, 15):
        code = 0
        for i, d, _, _ in actual:
            if bit >> d & 1:
                code ^= 4*i+d
        counts = Counter((i, d) for i, d, _, _ in expected)
        control = 0
        for (i, d), count in counts.items():
            if count % 2 and bit >> d & 1:
                control ^= 4*i+d
        assert code == control
        stats["tags"] += 1
    return poly


def replay():
    rng, stats = Random(271), Counter()
    for degree, rank, band, sign in product((2, 3), range(4), range(4), (-1, 1)):
        r = 36
        s, h = 1 << (r-6), 8
        jump, shift = 20*s, (1 << (2*r-8))
        x = sign*(5*s+rng.randrange(s))
        v = sign*(-1)**rank*(3*s+rng.randrange(s))
        target = value(x, v)-rank*jump-band*shift
        assert target > 0
        case = Family(s, h, 4, jump, shift, x % s, v % s, target)
        audit(case, degree, direct(case), stats)
        if rank == band == 0:
            gap = Family(s, h, 4, jump, shift, x % s, v % s, target+s)
            audit(gap, degree, direct(gap), stats)
    for degree in (2, 3):
        s = 1 << 30
        double = Family(s, 8, 4, 4*s*(9*s-1), 16*s*s, 13, 0, value(5*s+13, 0))
        full = audit(double, degree, direct(double), stats)
        # A deliberately smaller clip excludes the exact root u=5.
        outside = Family(s, 5, 4, double.jump, double.shift, 13, 0, double.target)
        assert not recover(outside, full, 0, 0, stats)
        audit(outside, degree, direct(outside), stats)
    for degree, rank, band in ((2, 0, 0), (3, 7, 3), (4, 3, 1)):
        r = 120
        bits = cutoff(r, degree, 3)
        s, h = 1 << bits, 1 << (r-bits-3)
        x, v = (1 << r)//12+17, -(1 << r)//32-3
        shift = 1 << (2*r-18)
        jump = 28*s
        case = Family(s, h, 8, jump, shift, x % s, v % s, value(x, v)-rank*jump-band*shift)
        audit(case, degree, {(rank, band, x, v)}, stats)
    assert all(stats[k] for k in ("empty", "multi", "negative x", "negative v",
                                  "off base", "outside clip"))
    print("family replay", dict(stats))


if __name__ == "__main__":
    physical()
    replay()
