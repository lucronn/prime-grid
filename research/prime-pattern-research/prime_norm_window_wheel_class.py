"""Fixed conic classes, shared reductions, and the charged collision bounds."""

from collections import Counter
from itertools import product
from math import gcd, prod
from random import Random

from prime_norm_half_lottery_common_guard import UNIT, census
from prime_norm_window_blocks import mixed_basis, sphere
from prime_norm_window_progressions import inner, nearest


def f(x):
    return 2*x*x+x


def c(z):
    return 9*z*z-2*z


def axes(x, z):
    return 4*x+1, 18*z-2


def data(x, z, a, modulus, height, n):
    coeff = (*axes(x, z), -a)
    lattice = mixed_basis(coeff, modulus, (height, height, n))
    common, scale, factors, _, basis, gram = lattice
    assert common == 1
    norms = [norm for _, norm in gram]
    assert all(u <= 2*v for u, v in zip(norms, norms[1:]))
    safe = min(norms) > 12*scale**2
    if not safe:
        row = tuple(value//factor for value, factor in zip(basis[0], factors))
        assert row != (0, 0, 0) and inner(row, coeff) % modulus == 0
        assert all(abs(x) <= 7*width for x, width in zip(row, (height, height, n)))
    return lattice, safe


def clip(x, z, t):
    return 32*f(x) < t*t and 32*c(z) < t*t


def solve(lattice, safe, rhs, x0, z0, wheel, height, n, stats):
    def allowed(j, ell, i):
        x, z = x0+wheel*j, z0+wheel*ell
        return (abs(j) <= height and abs(ell) <= height and 0 <= i < n
                and clip(x, z, 2*height*wheel))

    point = nearest(lattice, rhs)
    rounded = {point} if allowed(*point) else set()
    if safe:
        stats["certified"] += 1
        return rounded
    stats["flagged"] += 1
    result = {p for p in sphere(lattice, rhs, stats) if allowed(*p)}
    stats["rounding loss"] += result != rounded
    return result


def class_checks():
    rng = Random(278)
    stats = Counter()
    height, n, a = 8, 4, 16
    for prefix in (101, 65537, 1000003):
        tail = 11
        wheel = prefix*tail
        t = 2*height*wheel
        for index in range(20):
            while True:
                x = rng.randrange(-wheel, wheel)
                z = rng.randrange(-wheel//2, wheel//2)
                i = rng.randrange(n)
                delta = (0, wheel**2, wheel*prefix, wheel)[index % 4]
                target = f(x)+c(z)-a*wheel*i+delta
                if (target > 0 and 32*(target+a*wheel*n) < t*t
                        and gcd(72*target+17, wheel) == 1):
                    break
            r, s = x % prefix, z % prefix
            u, v = axes(r, s)
            base = (target-f(r)-c(s))//prefix
            inv = pow(prefix, -1, tail)
            rx, rz = r*inv % tail, s*inv % tail
            shared = data(r, s, a, prefix, height, n)
            stats["shared setups"] += 1
            tail_points = [(dx, dz) for dx, dz in product(range(tail), repeat=2)
                           if (f(prefix*dx)+c(prefix*dz)-target) % tail == 0]
            assert len(tail_points) == tail-pow(-2, (tail-1)//2, tail)
            for dx, dz in tail_points:
                j0, ell0 = (dx-rx) % tail, (dz-rz) % tail
                x0, z0 = r+prefix*j0, s+prefix*ell0
                assert (target-f(x0)-c(z0)) % wheel == 0
                rhs = (target-f(x0)-c(z0))//wheel
                carry = (base-u*j0-v*ell0)*pow(tail, -1, prefix)
                assert (rhs-carry) % prefix == 0
                broken = (base-u*(dx-rx)-v*(dz-rz))*pow(tail, -1, prefix)
                stats["lost carry"] += (rhs-broken) % prefix != 0
                truth, full, partial = set(), set(), set()
                for j, ell in product(range(-height, height+1), repeat=2):
                    xx, zz = x0+wheel*j, z0+wheel*ell
                    if not clip(xx, zz, t):
                        continue
                    for k in range(n):
                        point = j, ell, k
                        residual = f(xx)+c(zz)-target-a*wheel*k
                        if residual == 0:
                            truth.add(point)
                        if residual % (wheel*prefix) == 0:
                            partial.add(point)
                        if residual % (wheel*wheel) == 0:
                            full.add(point)
                            assert (residual % (height*height//4) == 0) == (residual == 0)
                        stats["wrong rank sign"] += ((residual+2*a*wheel*k) % (wheel**2) == 0) != (
                            residual % (wheel**2) == 0)
                all_data = data(x0, z0, a, wheel, height, n)
                assert partial == solve(*shared, rhs % prefix, x0, z0, wheel, height, n, stats)
                assert full == solve(*all_data, rhs % wheel, x0, z0, wheel, height, n, stats)
                stats["classes"] += 1
                stats["actual sites"] += len(truth)
                stats["extra squared"] += len(full-truth)
                stats["extra prefix"] += len(partial-full)
                stats["several"] += len(partial) > 1
    for key in ("certified", "flagged", "rounding loss", "lost carry", "wrong rank sign",
                "actual sites", "extra squared", "extra prefix", "several"):
        assert stats[key]
    print("decoding", dict(stats))


def collision_checks():
    examples = 0
    for modulus, a in ((5, 8), (7, 4), (35, 2)):
        for d, e in ((0, 1), (2, 1), (0, 5), (7, 0), (5, -5), (-1, 2)):
            g = gcd(d, e, modulus)
            counts = Counter()
            for x, z in product(range(a*modulus), repeat=2):
                u, v = axes(x, z)
                counts[(f(x)+c(z)) % a, (u*d+v*e) % modulus] += 1
            for t, k in product(range(a), range(modulus)):
                assert counts[t, a*k % modulus] == (a*modulus*g if k % g == 0 else 0)
                examples += 1
    for size in (1, 6, 10, 16):
        for m in (35, 385, 5005):
            actual = sum(gcd(d, e, m) for d, e in product(range(-size, size+1), repeat=2)
                         if d or e)
            upper = sum(q*((2*(size//q)+1)**2-1) for q in range(1, size+1))
            assert actual <= upper <= 4*size*size*(2+size.bit_length())
    print("collision counts", examples)


def physical():
    cutoff = 105250000
    bins = [census(r, {cutoff})[cutoff] for r in (1, 5)]
    count, lower, upper, _ = (sum(row) for row in zip(*bins))
    floor = lower//UNIT
    ceiling = (upper+UNIT-1)//UNIT
    assert count == 6046252 and floor == 151816293 and ceiling <= 151846106
    r, a, y = 166096404, 110730963, 221461823
    h = r-floor
    assert 2*floor+a > 2*r and 2*floor > y+1
    assert 28600000+27+a < r and 139400000+27 < floor
    assert (h+3)*694 < (2**24-2)*1000
    assert 7*2**18*2+1 < 2**22 and 8650752 < 2**24
    costs = 2*h+32+22+24+6
    print("wheel bounds, height log, final low bits", floor, ceiling, h, 2*h-4)
    for name, power, dyadic in (("true prefix", 28600000, a), ("all prefix", 139400000, 0),
                                 ("whole wheel", floor, 0)):
        loss = 2*r-y-dyadic+costs-power
        assert loss < -100
        print(name, "risk log upper", loss, "basis count log lower", power-4)
    assert 398108*320*10**9 < 2**57
    assert prod((2**18, 32))+2**17+2*2**16 == 8650752


if __name__ == "__main__":
    class_checks()
    collision_checks()
    physical()
