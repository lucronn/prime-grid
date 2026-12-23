"""Check sparse angular keys and displaced conics on the original reduced wheels."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod

from prime_norm_curved import conic, valuation
from prime_norm_wheel import designs, permitted, progression, projected
from prime_norm_wheel_sampler import norm


def check_pair(first, second, T, m, stats):
    a, x, y = first
    b, X, Y = second
    sign = 1 if (Y - y) % (4*T) == 0 else -1
    u, rx = divmod(sign*X - x, T)
    v, ry = divmod(sign*Y - y, 4*T)
    assert not (rx or ry) and (u or v)
    assert (Y + sign*y) % (4*T) != 0
    linear = x*u + 3*y*v
    total = linear + (T // 2) * (u*u + 12*v*v)
    assert total % m == 0 and 8*T*total == m*(b - a)
    stats["reflection needed"] += sign < 0
    stats["one sign wrong"] += (-sign*X - x) % T != 0
    stats["linear alone wrong"] += linear % m != 0
    stats["same label pairs"] += a == b
    stats["distinct label pairs"] += a != b


def wheel_panel():
    stats, checks = Counter(), Counter()
    for wheel, first, step, guards, base in designs():
        m = 96 * wheel
        count = 2 * (wheel & -wheel) * prod(p + (1 if p % 3 == 2 else -1)
                                             for p in guards + base)
        mask = permitted(first, step, wheel, guards, 2*wheel, checks)
        for i in range(len(guards)):
            low = first + i*step
            points = []
            for block in range(2):
                start = low + block*m*wheel
                counts, groups = projected(start, wheel, wheel, count, checks)
                assert counts == progression(start, m, wheel)
                for (x, y), hits in groups.items():
                    for offset, u, v in hits:
                        a = block*wheel + offset
                        X, Y = abs(x + 12*wheel*u), abs(y + 16*wheel*v)
                        assert norm(X, Y) == low + m*a
                        points.append((a, X, Y))
            assert len(set(points)) == len(points)
            stats["slot panels"] += 1
            stats["labels"] += len(mask)
            stats["points"] += len(points)
            stats["accepted points"] += sum(mask[a] for a, _, _ in points)
            for T in (4, 16, 64):
                bins = defaultdict(list)
                for a, x, y in points:
                    bins[a % (8*T), x * pow(y, -1, T) % T].append((a, x, y))
                for group in bins.values():
                    for p, q in combinations(group, 2):
                        check_pair(p, q, T, m, stats)
                        stats[f"raw pairs T={T}"] += 1
                        stats[f"passing pairs T={T}"] += mask[p[0]] and mask[q[0]]
    assert all(stats[key] for key in ("same label pairs", "distinct label pairs",
                                      "reflection needed", "linear alone wrong", "one sign wrong"))
    assert checks["first guard alone wrong"]
    print("angular keys", dict(stats))


def dyadic():
    stats = Counter()
    for w, target, T in product((5, 7, 9), (31, 127), (4, 16)):
        D = 1 << w
        points = conic(D, target)
        assert len(points) == 2*D
        hist = Counter(x * pow(y, -1, D) % D for x, y in points)
        assert len(hist) == D // 2 and set(hist.values()) == {4}
        for u, v in product(range(-8, 9), repeat=2):
            if not (u or v):
                continue
            offset = T // 2 * (u*u + 12*v*v)
            hits = sum((x*u + 3*y*v + offset) % D == 0 for x, y in points)
            if u and v and valuation(u) == valuation(v):
                assert hits * D == len(points) << (valuation(u) + 1)
                stats["positive incidence"] += 1
            else:
                assert hits == 0
                stats["impossible"] += 1
    print("dyadic", dict(stats))


def odd_pairs():
    stats = Counter()
    for z, target in product((1, 5, 7, 35, 55, 385), (31, 127)):
        points = conic(z, target)
        differences = Counter(((X - x) % z, (Y - y) % z)
                              for (x, y), (X, Y) in product(points, repeat=2))
        assert differences.total() == len(points)**2
        stats["ordered odd pairs"] += differences.total()
        for T in (4, 16):
            for U in (2, 8, 32, 128, 512):
                prefix = 1
                for p in (5, 7, 11):
                    if z % p == 0:
                        if p*prefix > U:
                            break
                        prefix *= p
                partial = conic(prefix, target)
                assert 3 * len(partial) <= 29 * prefix
                visits = Counter(i % z for i in range(1 - U, U, 2))
                total = sum(n*m*differences[T*u % z, 4*T*v % z]
                            for u, n in visits.items() for v, m in visits.items())
                assert total <= len(points) * len(partial) * ((U + prefix - 1) // prefix)**2
                stats["short boxes"] += 1
                stats["proper prefixes"] += prefix < z
                if U <= 8:
                    exact = sum((x*u + 3*y*v + T//2*(u*u + 12*v*v)) % z == 0
                                for u, v in product(range(1 - U, U, 2), repeat=2)
                                for x, y in points)
                    assert total == exact
                    stats["direct incidences"] += U*U*len(points)
    print("odd prefix", dict(stats))


def physical():
    w, k, t, s = 111070072, 166096420, 83048576, 110730948
    radius = k - t
    assert 2*radius - w - 55025889 == -273
    assert radius - 55025891 > 28_000_000
    assert radius < w and 74_183_633 < 2**27
    assert 80 * radius * 2**27 < 2**64
    assert 4 * 124 * 17**2 < 6 * 100 * 16**2
    assert 4 * 124 * 10 < 7 * 803
    assert s - t == 27682372
    assert k + 400 - (t + 3) == 83048241
    assert 2 * 95_662_144 * (2**21 - 1) * 1000 < 803 * 2**49
    print("radius exponent", radius, "remaining bits", k + 400 - t - 3)


if __name__ == "__main__":
    wheel_panel()
    dyadic()
    odd_pairs()
    physical()

