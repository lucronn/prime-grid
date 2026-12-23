"""Recover one signed physical point from a proposed projective slope."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt
from random import Random

from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import completion, dot
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up


def apply_a(point):
    u, v, c, w = point
    return v-u, u+v, 3*(c-w), -3*(c+w)


def apply_b(point):
    u, v, c, w = point
    return u, v, 3*c, 3*w


def output(point):
    return dot(point, apply_a(point))//2, dot(point, apply_b(point))//2


def canonical(point):
    """Coordinates of (U+V sqrt(-3))/sqrt(2) in 1, omega, epsilon, epsilon*omega."""
    u, v, c, w = point
    half = (u+v+c-w)//2
    return v+c-half, c+w, half, c-w


def slope(point, mod):
    x, y = output(point)
    grad = [x*a-2*y*b for a, b in zip(apply_a(point), apply_b(point), strict=True)]
    return tuple(t*pow(grad[3], -1, mod) % mod for t in grad[:3])


def dual(beta, mod):
    """Inverse forms applied to (beta, 1), retaining the bits above each division."""
    a, r, c = beta
    third = pow(3, -1, 4*mod)
    first = r-a, r+a, third*(c-1), -third*(c+1)
    second = a, r, third*c, third
    u4 = dot(first, (*beta, 1))
    v4 = dot(second, (*beta, 1))
    assert u4 % 4 == v4 % 4 == 0
    return u4//4 % mod, v4//4 % mod, first, second


def square_root(value, power, sign):
    """Given the root mod four, return it mod 2^power using its square mod 2^(power+1)."""
    assert value % 8 == 1
    root = sign
    for i in range(2, power):
        root += ((value-root*root) >> (i+1) & 1) << i
    assert (root*root-value) % (2 << power) == 0
    return root


def inverse(beta, x, y, delta, power):
    mod = 1 << power
    u, v, first, second = dual(beta, 2*mod)
    if (x*v+y*u) % mod:
        return None
    norm = x*x-2*y*y
    square = x*norm*pow(u, -1, 2*mod) % (2*mod)
    multiplier = square_root(square, power, 1+2*delta)*pow(norm, -1, mod)
    return tuple(multiplier*((x*a+2*y*b)//2) % mod for a, b in zip(first, second, strict=True))


def complete_beta(base, missing, x, y, power):
    """Complete any two normalized slope coordinates in a compatible chart."""
    beta = list(base)
    beta[missing] %= 8
    for bit in range(2, power):
        u, v, _, _ = dual(beta, 1 << (bit+1))
        residual = x*v+y*u
        assert residual % (1 << bit) == 0
        beta[missing] += (residual >> bit & 1) << (bit+1)
    return tuple(beta)


def graph_point(triple, chart, power):
    # Lift the last physical coordinate until the low norm condition is satisfied.
    u, v, c = triple
    point = [4*u+1, 4*v+2*chart[0], 4*c+1, 2*chart[1]]
    for bit in range(power-2):
        x, y = output(point)
        if (x*x-2*y*y-1) & (1 << (bit+3)):
            point[3] += 4 << bit
    return tuple(point)


def small_fibers():
    counts = Counter()
    for power in range(3, 7):
        mod = 1 << power
        for chart in product(range(2), repeat=2):
            fibers = defaultdict(set)
            for triple in product(range(mod//4), repeat=3):
                lifted = graph_point(triple, chart, power+1)
                point = tuple(z % mod for z in lifted)
                x, y = output(lifted)
                beta = slope(lifted, 2*mod)
                # An arbitrary representative need not have the right graph gradient.
                counts["missing lift"] += slope(point, 2*mod) != beta
                assert (x*x-2*y*y-1) % (4*mod) == 0
                answer = inverse(beta, x, y, chart[1], power)
                assert answer == point
                assert inverse(beta, x+2*mod, y+mod, chart[1], power) == point
                assert tuple(-t % mod for t in answer) != point
                for missing in range(3):
                    assert complete_beta(beta, missing, x, y, power) == beta
                    bad = list(beta)
                    bad[missing] ^= mod
                    u, v, _, _ = dual(bad, 2*mod)
                    assert (x*v+y*u) % mod == mod//2
                    assert inverse(bad, x, y, chart[1], power) is None
                    counts["weakened"] += 1
                fibers[y % mod].add(beta)
                counts["points"] += 1
            assert len(fibers) == mod//4
            assert all(len(values) == (mod//4)**2 for values in fibers.values())
            counts["chart fibers"] += len(fibers)
    print("Projective checks", dict(counts))


def physical(wheel, k, d, s):
    size = wheel << k
    stride = size >> s
    period = 1 << (d-2)
    positive = factor(size//2-1)
    signed = defaultdict(list)
    bound = isqrt(2*size)
    for a in range(-bound//4-1, bound//4+1):
        for r in range(-bound//2-1, bound//2+1):
            u, v = 4*a+1, 2*r
            if u*u+v*v < 2*size:
                signed[(u*u+v*v-1)//4].append((u, v))
    for n, terms in signed.items():
        assert sorted((v*v+2*u*v-u*u+1)//8 for u, v in terms) == sorted(e for e, _ in positive[n])
    stats = Counter()
    groups = Counter()
    for y in range(2*up(175*size, 2048), size, 2):
        if y % 3 == 0:
            continue
        for j, right in signed.items():
            for left_pair in signed.get(y//2-1-3*j, ()):
                for right_pair in right:
                    point = (*left_pair, *right_pair)
                    x, actual_y = output(point)
                    assert actual_y == y
                    residue = (x*x-2*y*y-1)//8 % period
                    if residue not in (0, period//2):
                        continue
                    alias = residue == 0
                    x0 = (x-2*period*alias) % stride
                    if gcd(2*y*y-x0*x0, wheel) > 1:
                        continue
                    assert (x0*x0-2*y*y-1) % (8*period) == 4*period
                    stats["opposite" if alias else "true"] += 1
                    # These tiny graphs have fewer than four bits. Use the actual
                    # point's projective gradient, retaining its own x and y.
                    for power in (2, 3, 4):
                        mod = 1 << power
                        beta = slope(point, 2*mod)
                        chart = (point[1]//2 % 2, point[3]//2 % 2)
                        r = inverse(beta, x, y, chart[1], power)
                        assert r == tuple(t % mod for t in point)
                        assert from_residue(r, x, mod) == tuple(t % mod for t in canonical(point))
                        groups[power, y, x0, chart, beta] += 1
                        stats["inverse"] += 1
    for (power, *_), count in groups.items():
        stats["colliding depth "+str(power)] += count > 1
    return stats


def from_residue(residue, x, mod):
    lift = list(residue)
    diff = x-output(lift)[0]
    assert diff % mod == 0
    lift[0] += diff % (2*mod)
    return tuple(t % mod for t in canonical(lift))


def direct_lift(r, x, y, mod, upper):
    """Independent signed-chart decoder with a directly verified dual basis."""
    x0, y0 = output(r)
    assert (x-x0) % mod == (y-y0) % mod == 0
    left = tuple(a+mod//2 for a in apply_a(r))
    right = tuple(b+mod//2 for b in apply_b(r))
    det = left[0]*right[1]-left[1]*right[0]
    inv = pow(det, -1, mod)

    def solve(a, b):
        return ((right[1]*a-left[1]*b)*inv % mod,
                (left[0]*b-right[0]*a)*inv % mod)

    origin = (*solve((x-x0)//mod, (y-y0)//mod), 0, 0)
    lattice = fmpz_mat([[mod, 0, 0, 0], [0, mod, 0, 0],
                       [*solve(-left[2], -right[2]), 1, 0],
                       [*solve(-left[3], -right[3]), 0, 1]])
    reduced = lattice.lll()
    assert abs(reduced.det()) == mod**2
    basis = [tuple(map(int, row)) for row in reduced.tolist()]
    assert all(dot(vec, row) % mod == 0 for vec in basis for row in (left, right))
    # Adjugate columns are the dual vectors scaled by the positive index.
    dual_basis = [tuple(map(int, row)) for row in (mod**2*reduced.inv()).transpose().tolist()]
    translated = tuple(a+mod*b for a, b in zip(r, origin, strict=True))
    result = list(translated)
    certified = True
    for i, vec in enumerate(dual_basis):
        assert all(dot(vec, row) == mod**2*(i == j) for j, row in enumerate(basis))
        certified &= 8*upper*dot(vec, vec) < mod**6
        step = (dot(vec, translated)+mod**3//2)//mod**3
        result = [a-mod*step*b for a, b in zip(result, basis[i], strict=True)]
    xx, yy = output(result)
    assert (xx-x) % mod**2 == (yy-y) % mod**2 == 0
    return tuple(result), certified


def match(triple, chart, power, upper, wheel):
    """Meet the two halves of a single linearized graph equation."""
    mod = 1 << power
    period = mod*mod
    point = graph_point(triple, chart, power+2)
    x, y = output(point)
    grad = [x*a-2*y*b for a, b in zip(apply_a(point), apply_b(point), strict=True)]
    value = (x*x-2*y*y-1)//8
    assert value % mod == 0
    limit = isqrt(2*upper)
    steps = [range(-((limit+a)//(4*mod)), (limit-a)//(4*mod)+1) for a in point]
    lookup = defaultdict(list)
    for a, b in product(*steps[:2]):
        lookup[(a*grad[0]+b*grad[1]) % mod].append((a, b))
    for c, d in product(*steps[2:]):
        for target in (0, period//2):
            need = ((target-value)//mod-c*grad[2]-d*grad[3]) % mod
            for a, b in lookup.get(need, ()):
                z = tuple(i+4*mod*t for i, t in zip(point, (a, b, c, d), strict=True))
                xx, yy = output(z)
                assert (xx*xx-2*yy*yy-1)//8 % period == target
                if yy % 3 and 175*upper <= 1024*yy < 1024*upper:
                    offset = 2*period if target == 0 else 0
                    if gcd(2*yy*yy-(xx-offset)**2, wheel) == 1:
                        yield z, offset


def larger():
    rng = Random(31974)
    for wheel, k, d, s in ((5, 38, 32, 3), (7, 46, 38, 4)):
        upper = wheel << k
        stride = upper >> s
        power = d//2-1
        mod = 1 << power
        stats = Counter()
        tried = set()
        for _ in range(2000):
            chart = rng.randrange(2), rng.randrange(2)
            triple = tuple(rng.randrange(mod) for _ in range(3))
            stats["proposals"] += 1
            for z, offset in match(triple, chart, power, upper, wheel):
                label = "opposite" if offset else "true"
                if stats[label] >= 16 or z in tried:
                    continue
                tried.add(z)
                x, y = output(z)
                base = (x-offset) % stride
                assert (base*base-2*y*y-1) % (2 << d) == 1 << d
                beta = slope(z, 2*mod)
                r = inverse(beta, base, y, chart[1], power)
                assert r == tuple(t % mod for t in z)
                target, ok = direct_lift(r, base, y, mod, upper)
                assert not ok or target == z
                stats[label] += 1
                stats["direct recovered"] += target == z
                stats["direct certified"] += ok
                raw = from_residue(r, base, mod)
                recovered, cert = completion(raw, base, y, mod, upper)
                assert not cert or recovered == canonical(z)
                stats["basis recovered"] += recovered == canonical(z)
                stats["basis certified"] += cert
                difference = [(a-b)//mod for a, b in zip(z, r, strict=True)]
                stats["omitted carry"] += dot(difference, difference) % 2
                if ok:
                    assert output(target)[1] != y+mod**2
                    stats["wrong height rejected"] += 1
            if stats["true"] == stats["opposite"] == 16:
                break
        assert stats["true"] == stats["opposite"] == 16
        print("Planted", wheel, k, d, s, dict(stats))


if __name__ == "__main__":
    small_fibers()
    all_stats = Counter()
    for shape in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        all_stats.update(physical(*shape))
    assert (all_stats["true"], all_stats["opposite"]) == (17228, 19920)
    print("Signed points", dict(all_stats))
    larger()
