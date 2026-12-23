"""Exact CRT, lattice, clipping, series and parity checks for the new schedules."""

from collections import Counter
from decimal import Decimal, localcontext
from functools import cache
from itertools import combinations, product
from math import ceil, gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor import price
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime


def sample_center():
    wheel = (5, 7, 11)
    modulus = prod(wheel)
    admissible = []
    for m in range(modulus):
        a = 96*m+79
        residues = [pow(96*a, (p-1)//2, p) == p-1 for p in wheel]
        direct = all(all((a-96*t*t) % p for t in range(p)) for p in wheel)
        assert direct == all(residues)
        if direct:
            admissible.append(m)
    assert len(admissible) == prod((p-1)//2 for p in wheel)
    base = 512**2
    center = 96*(base+min((r-base) % modulus for r in admissible))+79
    assert isqrt(center//96) == 512
    print("Wheel residues", len(admissible), "center", center)
    return center


@cache
def eta(n):
    # Euler's signed pentagonal exponents times Jacobi's signed cubic series.
    bound = isqrt(4*n)
    value = 0
    for r in range(-bound//6, (bound+1)//6+1):
        remainder = 4*n-(6*r-1)**2
        if remainder <= 0 or remainder % 3:
            continue
        v = isqrt(remainder//3)
        if v % 2 and 3*v*v == remainder:
            value += (-1 if (r+(v-1)//2) % 2 else 1)*v
    assert value % 4 == 0 and value//4 % 2 == ordinary(n)
    return value


def series(center):
    stats = Counter()
    for j in (1, 2, 3):
        n = 1 << j
        unit = 512//n
        dilation = unit//2+1
        rows = [(unit+2*a+1, 2*(unit+b), False) for a, b in product(range(2), repeat=2)]
        rows.append((dilation, 4*dilation, True))
        for start, step, pure in rows:
            direct = {i: center-96*(start+step*i)**2 for i in range(-n//2, n//2)}
            assert all(m > 0 and m % 96 == 79 and gcd(m, 385) == 1 for m in direct.values())
            stats["rows"] += 1
            stats["repeated"] += len(set(direct.values())) < n
            tree = {}
            for h in range(j+1):
                period = step << h
                for c in range(1 << h):
                    offset = start+step*c
                    # Full shifted series, keeping both signs at every subdivision.
                    roots = list(range(-512+(offset+512) % period, 513, period))
                    assert sorted(roots) == sorted(start+step*i for i in direct if i % (1 << h) == c)
                    expected = sum(ordinary(m) for i, m in direct.items() if i % (1 << h) == c) % 2
                    actual = sum(eta(center-96*t*t) for t in roots)//4 % 2
                    assert actual == expected
                    wrong = sum(ordinary(center-96*t*t) for t in roots if t > 0) % 2
                    stats["sign errors"] += wrong != actual
                    stats["nodes"] += 1
                    tree[h, c] = actual
                    if h == 0 and pure:
                        assert sorted(map(abs, roots)) == [dilation*u for u in range(1, 2*n, 2)]
                        stats["pure roots"] += 1
            for h in range(j):
                for c in range(1 << h):
                    assert tree[h, c] == tree[h+1, c] ^ tree[h+1, c+(1 << h)]
    assert stats["sign errors"] and stats["repeated"]
    print("Signed cosets", dict(stats), "eta inputs", eta.cache_info().currsize)


def lattice():
    stats = Counter()
    for indices in ((1, 4), (0, 1, 3), (0, 1, 2, 3)):
        k = len(indices)
        determinant = prod(j-i for i, j in combinations(indices, 2))
        images = Counter()
        for coeffs in product(range(determinant), repeat=k):
            y = tuple(sum(a*i**r for r, a in enumerate(coeffs)) % determinant for i in indices)
            images[y] += 1
        assert set(images.values()) == {determinant}
        for point in product(range(determinant), repeat=k):
            # Newton interpolation is integral precisely for this lattice.
            column = list(point)
            for r in range(1, k):
                gaps = [indices[i+r]-indices[i] for i in range(k-r)]
                differences = [b-a for a, b in zip(column, column[1:])]
                if any(v % gap for v, gap in zip(differences, gaps)):
                    break
                column = [v//gap for v, gap in zip(differences, gaps)]
            else:
                assert point in images
                stats["allowed"] += 1
                continue
            assert point not in images
            stats["excluded"] += 1

    # Nonunit gap three. Include diagonal points and a translated lattice.
    for shift in (0, 1, 2):
        grid = range(2, 38)
        observed = sum(prime(u) and prime(v) for u, v in product(grid, repeat=2)
                       if (v-u) % 3 == shift)
        counts = [sum(prime(u) for u in grid if u % 3 == r) for r in range(3)]
        assert observed == sum(counts[r]*counts[(r+shift) % 3] for r in range(3))
        stats["prime tuples"] += observed
    print("Lattice", dict(stats))


def geometry():
    masks = 0
    for j, start, step in product(range(5), range(4), range(8)):
        word = 1 << start
        for h in range(j):
            word ^= word << (step << h)
        check = 0
        for i in range(1 << j):
            check ^= 1 << (start+step*i)
        assert word == check
        masks += 1
    hits = 0
    for word in range(128):
        groups = [(word & 15), (word >> 4) & 3, word >> 6]
        odd = [w.bit_count() % 2 for w in groups]
        assert sum(sum(o*b for o, b in zip(odd, bits)) % 2
                   for bits in product((0, 1), repeat=3)) == 4*any(odd)
        if not any(odd):
            continue
        group = odd.index(1)
        length = 4 >> group
        positions = list(range(length))
        depth = group+1
        while len(positions) > 1:
            left, right = positions[::2], positions[1::2]
            parity = sum((groups[group] >> i) & 1 for i in left) % 2
            positions = left if parity else right
            depth += 1
        assert depth == 3 and groups[group] & (1 << positions[0])
        hits += 1
    print("Geometric masks", masks, "words", 128, "decoded", hits)


def budgets():
    price("1.23026", "1.23027", "0", 2)
    with localcontext() as ctx:
        ctx.prec = 50
        for rate, days in (("1.23027e-7", "86.06894"), ("1.23026e-7", "109.21294")):
            p = Decimal(rate)
            trials = ceil(Decimal(".5").ln()/(1-p).ln())
            work = (trials+1)*Decimal(days)/2+75+Decimal(2)/24
            print("Fresh intercepts", trials, "years", float(work/Decimal("365.25")))
        for budget in (15612801, 17612443):
            print("Seconds", budget/23, "per reply", budget/8126464, "per root slot")


if __name__ == "__main__":
    series(sample_center())
    lattice()
    geometry()
    budgets()
